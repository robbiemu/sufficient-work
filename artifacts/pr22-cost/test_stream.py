"""Small, standard-library checks of stream_capture's file and offset handling."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import stream_capture as stream


class StreamFiles(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)

    def shard(self, name, entries, data):
        header = {"__metadata__": {"format": "pt"}}
        for key, shape, offsets in entries:
            header[key] = dict(dtype="BF16", shape=shape, data_offsets=offsets)
        raw = json.dumps(header).encode()
        raw += b" " * (-len(raw) % 8)
        (self.root/name).write_bytes(len(raw).to_bytes(8, "little")+raw+data)

    def test_split_layer(self):
        self.shard("a.safetensors", [("k", [2], [4, 8]), ("q", [2], [0, 4])], b"aaaabbbb")
        self.shard("b.safetensors", [("v", [2, 2], [0, 8])], b"ccccdddd")
        index = self.root/"model.safetensors.index.json"
        names = {"q": "a.safetensors", "k": "a.safetensors", "v": "b.safetensors"}
        manifest = dict(weight_map=names, metadata=dict(total_size=16))
        stream.write_json(index, manifest)
        files = [index.name, *set(names.values())]
        spans = stream.tensor_index(self.root, files)
        for key, expected in (("q", b"aaaa"), ("k", b"bbbb"), ("v", b"ccccdddd")):
            span = spans[key]
            self.assertEqual(span.path.read_bytes()[span.offset:][:len(expected)], expected)
        names["k"] = "b.safetensors"
        stream.write_json(index, manifest, replace=True)
        with self.assertRaises(AssertionError):
            stream.tensor_index(self.root, files)

    def test_invalid_ranges(self):
        for offsets in ([0, 2], [1, 5], [0, 6], [2, 2]):
            self.shard("model.safetensors", [("k", [2], offsets)], b"abcd")
            with self.assertRaises(AssertionError):
                stream.tensor_index(self.root, ["model.safetensors"])

    def test_interrupted_checkpoint(self):
        committed = stream.slot(self.root, 1)
        stream.write_json(committed, {"done": 1})
        stream.write_json(stream.slot(self.root, 2), {"done": 2})
        with self.assertRaises(InterruptedError):
            with stream.durable(stream.slot(self.root, 3), replace=True) as f:
                f.write(b"partial")
                raise InterruptedError
        self.assertEqual(json.loads(committed.read_bytes()), {"done": 1})
        with self.assertRaises(FileExistsError):
            stream.write_json(committed, {"done": 3})
        self.assertEqual(json.loads(committed.read_bytes()), {"done": 1})

    def test_census(self):
        for name, depth, payload in (("qwen", 24, 23199744), ("qwen7", 28, 106430464)):
            n, _, layout = stream.LAYOUT[name]
            self.assertEqual((n, len(layout)), (depth, 7))
            widths = {(group, k) for _, group, _, k in layout.values()}
            self.assertEqual(len(widths), 4)
            self.assertEqual(64 * 2 * n * sum(k for _, k in widths), payload)


if __name__ == "__main__":
    unittest.main()
