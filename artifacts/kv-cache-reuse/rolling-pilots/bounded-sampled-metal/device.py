import ctypes as ct
import time
import numpy as np
from common import HERE

class Metal:
    def __init__(self, capacity):
        self.lib=ct.CDLL(str(HERE/"driver.dylib"))
        self.lib.init_gpu.argtypes=[ct.c_char_p,ct.c_uint]
        self.lib.init_gpu.restype=ct.c_char_p
        self.lib.allocated.restype=ct.c_size_t
        self.lib.publish_values.argtypes=[ct.c_void_p,ct.c_uint,ct.c_uint]
        self.lib.emit.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_uint,ct.c_uint,ct.c_uint,ct.c_void_p,ct.POINTER(ct.c_double)]
        name=self.lib.init_gpu(str(HERE/"reduce.metal").encode(),capacity)
        if not name:
            raise RuntimeError("Metal init failed")
        self.name=name.decode()
        self.alloc=self.lib.allocated()
        self.published=0

    def append(self,rows):
        assert rows.dtype==np.uint16 and rows.flags.c_contiguous
        assert self.lib.publish_values(rows.ctypes.data,len(rows),self.published)==0
        self.published+=len(rows)

    @staticmethod
    def split(coeff):
        assert coeff.dtype==np.float64
        pairs=np.empty((*coeff.shape,2),dtype="<f4")
        pairs[...,0]=coeff
        pairs[...,1]=coeff-pairs[...,0]
        return pairs

    def emit_split(self,ids,weights):
        assert weights.flags.c_contiguous and weights.shape[2]==2 and weights.dtype==np.float32
        if ids is not None:
            assert ids.dtype==np.uint32 and ids.flags.c_contiguous and len(ids)==len(weights)
        heads=weights.shape[1]
        out=np.empty((heads,128),dtype="<f4")
        gpu=ct.c_double(0.)
        ret=self.lib.emit(ids.ctypes.data if ids is not None else None, weights.ctypes.data,
                          len(weights),heads,int(ids is not None),out.ctypes.data,ct.byref(gpu))
        if ret:
            raise RuntimeError(("admission or device failure",ret))
        return out,gpu.value

class Fused:
    def __init__(self,q_words,k_words,v_words):
        import mlx.core as mx
        self.mx=mx
        def bf(words):
            return mx.array(np.ascontiguousarray(words)).view(mx.bfloat16)
        self.q=bf(q_words)[None,:,None,:]
        self.k,self.v=(bf(x)[None,None,:,:] for x in (k_words,v_words))
        mx.eval(self.q,self.k,self.v)
        self.info=mx.device_info()
        self.allocated=mx.get_active_memory()
        self.dtype=str(self.q.dtype)

    def run(self):
        mx=self.mx
        out=mx.fast.scaled_dot_product_attention(self.q,self.k,self.v,scale=128**-.5,
                                                  force_fused=True).astype(mx.float32)
        mx.eval(out)
        return np.array(out,copy=True).reshape(4,128)

def timing(fn):
    t=time.perf_counter_ns()
    result=fn()
    return result,(time.perf_counter_ns()-t)*.001
