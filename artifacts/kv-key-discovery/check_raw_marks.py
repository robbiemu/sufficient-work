
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from page_marks import PageMarks

manifest = json.loads(Path(sys.argv[1]).read_text())
with gzip.open(sys.argv[2], "rt") as receipt:
    identities = {(r["prompt"], r["layer"], r["group"], r["position"]): r
                  for r in json.load(receipt)["rows"]}
calls, finals = 0, 0
for number, prompt in enumerate(manifest["prompts"]):
    for file in prompt["layer_file_sha256"]:
        layer = int(Path(file).stem.rsplit("_", 1)[-1])
        for group in range(2):
            for offset in manifest["primary_offsets"]:
                position = prompt["query_positions"][offset]
                row = identities[prompt["id"], layer, group, position]
                seed = [7, number, layer, group, position]
                pages = row["pool"] // 128
                base = np.random.PCG64(np.random.SeedSequence(seed))
                raw = base.random_raw(128 * pages)
                unit = (raw >> np.uint64(11)).astype("f8") * (2.0 ** -53)
                marks = (1.0 - unit).view("u8").reshape(pages, 128)
                tested = PageMarks(seed)
                saved_state = tested.base.state
                for page in [pages - 1, 0, pages // 2, 1, pages - 1, pages // 2]:
                    assert np.array_equal(tested.draw(page).view("u8"), marks[page])
                    assert tested.base.state == saved_state
                calls += 1
                finals += 1 if "paid_key_bytes" in row else 0
assert calls == 256 and finals == 16
print(f"Raw PCG64-to-Float64 bit mapping matched repeated and out-of-order draws on all {calls} calls.")

