"""CUDA 13 graph with a bounded repair loop and a conditional dense branch."""

import ctypes as ct
from pathlib import Path

import torch


class ConditionalGraph:
    """Capture a FixedReader and optionally an ordered append into one executable.

    The library is built from conditional.cu. Replay on the reader's stream
    after each new Q or ordered append. Keep graph and reader alive until that
    stream completes. Graph construction runs the kernels once to compile them.
    """

    def __init__(self, reader, library, *, before=None):
        self.reader = reader
        self.before = before
        self._graph, self._exec = ct.c_void_p(), ct.c_void_p()
        self.lib = ct.CDLL(str(Path(library).resolve(strict=True)))
        self._bind()
        repair, dense = ct.c_uint64(), ct.c_uint64()
        with torch.cuda.device(reader.q.device):
            if before is not None:
                before()
            reader.launch()
            torch.cuda.current_stream().synchronize()
            self._stream = torch.cuda.Stream()
            self._call("cudaGraphCreate", ct.byref(self._graph), 0)
            try:
                if reader.budget:
                    self._call("cudaGraphConditionalHandleCreate", ct.byref(repair), self._graph, 0, 1)
                if reader.fallback is not None:
                    self._call("cudaGraphConditionalHandleCreate", ct.byref(dense), self._graph, 0, 1)

                def gate():
                    r = self.reader
                    self._call("rekv_gate", self._stream.cuda_stream, repair, dense, r.checks.data_ptr(),
                               r._select_store.data_ptr(), r.compact_pressure.data_ptr(), r.budget,
                               r.fallback is not None)

                initial = (reader._launch_producers, lambda: reader._launch_check(True), gate)
                self._capture(self._graph, *((before,) + initial if before else initial))
                if reader.budget:
                    body = self._branch(repair, loop=True)
                    self._capture(body, reader._launch_restore, lambda: reader._launch_check(False), gate)
                self._capture(self._graph, reader._launch_merge)
                if reader.fallback is not None:
                    body = self._branch(dense, loop=False)
                    self._capture(body, reader.fallback)
                self._call("cudaGraphInstantiateWithFlags", ct.byref(self._exec), self._graph, 0)
            except BaseException:
                self.close()
                raise

    def _bind(self):
        ptr, out, flag, word = ct.c_void_p, ct.POINTER(ct.c_void_p), ct.c_uint, ct.c_uint64
        signatures = {
            "cudaGraphCreate": (out, flag),
            "cudaGraphDestroy": (ptr,),
            "cudaGraphExecDestroy": (ptr,),
            "cudaGraphLaunch": (ptr, ptr),
            "cudaGraphInstantiateWithFlags": (out, ptr, word),
            "cudaGraphConditionalHandleCreate": (ct.POINTER(word), ptr, flag, flag),
            "rekv_capture_begin": (ptr, ptr),
            "rekv_capture_end": (ptr,),
            "rekv_add_branch": (ptr, word, ct.c_bool, out),
            "rekv_gate": (ptr, word, word, ptr, ptr, ptr, ct.c_int, ct.c_bool),
        }
        for name, arguments in signatures.items():
            getattr(self.lib, name).argtypes = arguments
        self.lib.cudaGetErrorString.argtypes = (ct.c_int,)
        self.lib.cudaGetErrorString.restype = ct.c_char_p

    def _call(self, name, *args):
        status = getattr(self.lib, name)(*args)
        if status:
            detail = self.lib.cudaGetErrorString(status).decode()
            raise RuntimeError(f"{name} returned {status} ({detail})")

    def _capture(self, graph, *calls):
        with torch.cuda.stream(self._stream):
            self._call("rekv_capture_begin", graph, self._stream.cuda_stream)
            try:
                for call in calls:
                    call()
            finally:
                self._call("rekv_capture_end", self._stream.cuda_stream)

    def _branch(self, handle, *, loop):
        body = ct.c_void_p()
        self._call("rekv_add_branch", self._graph, handle, loop, ct.byref(body))
        return body

    def replay(self):
        if not self._exec:
            raise RuntimeError("conditional graph is closed")
        self._call("cudaGraphLaunch", self._exec, torch.cuda.current_stream(self.reader.q.device).cuda_stream)
        return self.reader.out

    def close(self):
        if self._exec:
            self._call("cudaGraphExecDestroy", self._exec)
            self._exec = ct.c_void_p()
        if self._graph:
            self._call("cudaGraphDestroy", self._graph)
            self._graph = ct.c_void_p()

    def __del__(self):
        self.close()
