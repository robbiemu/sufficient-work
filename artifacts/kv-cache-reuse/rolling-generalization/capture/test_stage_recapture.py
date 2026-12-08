"""Exercise the public staging contract on one tiny, 384-step native-format history."""

from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from stage_recapture import stage


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def word_hash(values):
    return sha256(values.tobytes()).hexdigest()


class StageRecaptureTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        work = Path(temp.name)
        self.capture, self.packet, self.output = work / "capture", work / "packet", work / "verified"
        self.history = Path("toy/pg19-512")
        self.case = "toy-pg19-512"
        self.raw = self.capture / "raw" / self.history
        self.inputs = self.capture / "inputs" / self.history
        self.raw.mkdir(parents=True)
        self.inputs.mkdir(parents=True)
        prefill = np.arange(64, dtype="<u4")
        generated = np.full(384, 3, dtype="<u4")
        tokens = np.concatenate((prefill, generated))
        positions = np.arange(len(prefill), len(tokens), dtype="<i8")
        np.save(self.inputs / "prefill.npy", prefill)
        np.save(self.raw / "token_ids.npy", tokens)
        spec = dict(id=self.case, model_key="toy", workload="pg19", nominal_context=512,
                    prefill_length=len(prefill), requested_generated=len(generated),
                    prefill_npy_sha256=file_hash(self.inputs / "prefill.npy"),
                    prefill_sha256_le_u32=word_hash(prefill), source_utf8_sha256="toy-source")
        pins = dict(layers=1, query_heads=2, kv_heads=1, dim=1, config_max_position_embeddings=512,
                    revision="toy-model", generation_stop_token_ids=[0], checkpoint_sha256={"weights": "toy-weights"})
        write_json(self.inputs / "input.json", spec)
        write_json(self.capture / "inputs/manifest.json", {"cases": [spec]})
        write_json(self.packet / "inputs.json", {"cases": [spec]})
        write_json(self.capture / "models/toy/pinned.json", pins)
        write_json(self.packet / "models/toy.json", pins)
        self.words = {
            "q": np.full((len(generated), 2, 1), 0x3f80, dtype="<u2"),
            "k": np.full((len(tokens), 1, 1), 0x3f81, dtype="<u2"),
            "v": np.full((len(tokens), 1, 1), 0x3f82, dtype="<u2"),
        }
        self.archive = self.raw / "layer_00.npz"
        self.positions = positions
        np.savez(self.archive, **self.words, query_positions=positions)
        self.manifest = dict(
            **spec, **pins, frozen_inputs_sha256=file_hash(self.packet / "inputs.json"),
            length=len(tokens), generated_ids=generated.tolist(), query_positions=positions.tolist(),
            token_file_sha256=file_hash(self.raw / "token_ids.npy"), token_ids_sha256_le_u32=word_hash(tokens),
            stop_token_offsets=[], first_eos_offset=None, pre_eos_call_count=len(generated),
            layer_file_sha256={self.archive.name: file_hash(self.archive)},
            operand_sha256_le_u16={"0": {role: word_hash(words) for role, words in self.words.items()}},
            elapsed_seconds=1.0, mlx_peak_active_bytes=1234,
        )
        self.original = self.packet / "capture-manifests/raw" / self.history / "manifest.json"
        self.regenerated = self.raw / "manifest.json"
        write_json(self.original, self.manifest)
        write_json(self.regenerated, self.manifest)

    def test_only_elapsed_time_changes(self):
        write_json(self.regenerated, dict(self.manifest, elapsed_seconds=1.001))
        stage(self.capture, self.output, [self.case], self.packet)
        raw = self.output / "raw" / self.history
        saved = self.output / "regenerated-manifests" / self.history / "manifest.json"
        self.assertEqual((raw / "manifest.json").read_bytes(), self.original.read_bytes())
        self.assertEqual(saved.read_bytes(), self.regenerated.read_bytes())
        self.assertEqual((self.output / "inputs/manifest.json").read_bytes(), (self.packet / "inputs.json").read_bytes())
        self.archive.write_bytes(b"subsequent write to original run")
        self.assertEqual(file_hash(raw / self.archive.name), self.manifest["layer_file_sha256"][self.archive.name])
        with self.assertRaisesRegex(ValueError, "already exists"):
            stage(self.capture, self.output, packet=self.packet)

    def test_only_peak_memory_changes(self):
        write_json(self.regenerated, dict(self.manifest, mlx_peak_active_bytes=5678))
        stage(self.capture, self.output, packet=self.packet)
        saved = self.output / "regenerated-manifests" / self.history / "manifest.json"
        self.assertEqual(json.loads(saved.read_bytes())["mlx_peak_active_bytes"], 5678)

    def test_one_operand_word_with_and_without_reminted_hashes(self):
        self.words["q"][0, 0, 0] ^= 1
        np.savez(self.archive, **self.words, query_positions=self.positions)
        with self.assertRaisesRegex(ValueError, r"layer_00\.npz differs from its published SHA-256"):
            stage(self.capture, self.output, packet=self.packet)
        self.assertFalse(self.output.exists())
        self.manifest["layer_file_sha256"][self.archive.name] = file_hash(self.archive)
        self.manifest["operand_sha256_le_u16"]["0"]["q"] = word_hash(self.words["q"])
        write_json(self.regenerated, self.manifest)
        with self.assertRaisesRegex(ValueError, "layer_file_sha256, operand_sha256_le_u16"):
            stage(self.capture, self.output, packet=self.packet)
        self.assertFalse(self.output.exists())

    def test_reads_operand_words_even_when_the_archive_hash_matches(self):
        # An internally inconsistent *reference fixture* separates the word check from
        # the archive check. Both manifest files and the actual archive SHA agree.
        self.manifest["operand_sha256_le_u16"]["0"]["v"] = "0" * 64
        write_json(self.original, self.manifest)
        write_json(self.regenerated, self.manifest)
        with self.assertRaisesRegex(ValueError, "layer checks"):
            stage(self.capture, self.output, packet=self.packet)
        self.assertFalse(self.output.exists())

    def test_undeclared_manifest_changes(self):
        for changes in (dict(revision="different"), dict(new_field=1), dict(query_heads=2.0)):
            with self.subTest(changes=changes):
                write_json(self.regenerated, dict(self.manifest, **changes))
                with self.assertRaisesRegex(ValueError, next(iter(changes))):
                    stage(self.capture, self.output, packet=self.packet)
                self.assertFalse(self.output.exists())

    def test_missing_layer_and_changed_prefill(self):
        missing = self.archive.with_suffix(".missing")
        self.archive.rename(missing)
        with self.assertRaisesRegex(ValueError, "layer inventory"):
            stage(self.capture, self.output, packet=self.packet)
        missing.rename(self.archive)
        np.save(self.inputs / "prefill.npy", np.ones(64, dtype="<u4"))
        with self.assertRaisesRegex(ValueError, r"prefill\.npy differs from its published SHA-256"):
            stage(self.capture, self.output, packet=self.packet)
        self.assertFalse(self.output.exists())


if __name__ == "__main__":
    unittest.main()
