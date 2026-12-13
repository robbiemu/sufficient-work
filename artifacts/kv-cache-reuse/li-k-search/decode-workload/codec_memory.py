"""Sample allocator-traced temporary work of the real seven-way codec and one inverse."""
import argparse
import gc
from pathlib import Path
import tracemalloc

from archives import choose, layouts
from protocol import LAYERS, LEAF, POSITIONS, file_sha, save, validate


def traced(function, *args):
    gc.collect()
    tracemalloc.start()
    try:
        result = function(*args)
        alive, high = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return result, {"live_at_return_B": alive, "peak_B": high}


def profile(capture, manifest):
    results = []
    for layer in LAYERS:
        arrays, source = validate(capture, manifest, layer)
        words = arrays["key_words"]
        cases = [("first_block", 0, LEAF), ("last_frozen_pool_block", 126*LEAF, 127*LEAF),
                 ("additional_complete_block", 127*LEAF, 128*LEAF),
                 ("final_whole_prefix", 0, POSITIONS[-1]+1)]
        for name, start, end in cases:
            selected, encode = traced(choose, words[start:end])
            frame, stats = selected
            restored, decode = traced(layouts.restore, frame)
            assert restored == words[start:end].tobytes()
            results.append({"layer": layer, "capture_layer_sha256": source, "sample": name,
                            "start": start, "end": end, "winner": stats["winner"],
                            "choose_all_seven_with_inverse": encode, "decode_one_selected_frame": decode,
                            "raw_K_and_preexisting_inputs_excluded": True})
    return {"manifest_sha256": manifest, "source_sha256": file_sha(__file__), "samples": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path, required=True)
    parser.add_argument("--manifest-sha256", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    save(args.output, profile(args.capture, args.manifest_sha256))
