#!/usr/bin/env bash
set -euo pipefail
review=$(rtk proxy dirname "$0")
: "${K_REPO:?}" "${K_PLANES:?}" "${K_CENTERED:?}" "${K_PYTHON:?}" "${K_REVIEW_OUT:?}"
: "${K_DEV_CAPTURES:?}" "${K_DEV_STORES:?}" "${K_FOURTH_CAPTURES:?}" "${K_FOURTH_STORES:?}"
: "${K_FIFTH_CAPTURES:?}" "${K_FIFTH_STORES:?}" "${K_FOURTH_STORE_RECEIPT:?}" "${K_FIFTH_STORE_RECEIPT:?}"
rtk proxy mkdir -p "$K_REVIEW_OUT"
run() {
  rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$K_PYTHON" -B "$@"
}
run - <<'PY'
import hashlib,os
from pathlib import Path
p=Path(os.environ["K_PLANES"]);c=Path(os.environ["K_CENTERED"])
pins={
  p/"key_planes.py":"2cddf312b06161786b0cfdd439645b73a339c9b99fe88ac943dbb66c1439d4fe",
  p/"fourth.py":"123fd8dd736f7e057a982ac856729cb40ffbb15b6c8c356e8546f10cb7f990b0",
  p/"fifth.py":"4fc6141519d25aedd32af7a8c66dfb7425afe3c4027d5460657497388b6e9653",
  p/"freeze-fourth.md":"92a99b7ce6e2cb0ba992ccd43ce1bfeeeb56722ad97d990c8822cdec48cf1018",
  p/"development.json.gz":"fe503a23d2a6b214240a5a0686c31e7a36a4ebfaa7ba11ec9313c5fab54e3e43",
  c/"freeze-fifth.md":"4533bca9e94091b1a30f87c0b4f49b44f416ab4d9c26927af5fec83ab75d172b",
  c/"frozen_reprice_planes.py":"9c49f88d34f3d4fb8fc56a9e54879611fe6bec92536bea09f32f24687c7f847c",
  c/"reprice_planes.py":"0d84f1bc577e3507375083a31c7ae4694bfa2e3a31c685beaf4abdcda0de3cf4",
  c/"replay_joint.py":"81ea97b8c9b48c9ad12bd1f21636ec89fc35909b505f1f1c24dc37ad7b9d713d",
  c/"certificate.py":"cc688634640279bb3cb6e0fe7c75b72653beab231710674a733bbc7610d991bc"}
for path,expected in pins.items():
    assert hashlib.sha256(path.read_bytes()).hexdigest()==expected, path
PY
run "$review/audit_wire.py"
run "$review/completion.py"
run "$review/ledger.py" dev
run "$K_PLANES/fourth.py" "$K_REPO" "$K_FOURTH_CAPTURES" "$K_FOURTH_STORES" "$K_FOURTH_STORE_RECEIPT" \
  "$K_REVIEW_OUT/fourth.json.gz" --mass-out "$K_REVIEW_OUT/fourth-masses"
run "$K_PLANES/fifth.py" "$K_REPO" "$K_FIFTH_CAPTURES" "$K_FIFTH_STORES" "$K_FIFTH_STORE_RECEIPT" \
  "$K_REVIEW_OUT/fifth.json.gz" "$K_REVIEW_OUT/fifth-masses"
run "$K_PLANES/fourth.py" "$K_REPO" "$K_DEV_CAPTURES" "$K_DEV_STORES" "$K_FOURTH_STORE_RECEIPT" \
  "$K_REVIEW_OUT/forced.json.gz" --development-fixture --force-retry --prompt ruler-niah_multikey_1-seed-40-16384 --offset 0
for panel in fourth fifth; do
  if [[ "$panel" == "fourth" ]]; then
    cap=$K_FOURTH_CAPTURES
    stores=$K_FOURTH_STORES
  else
    cap=$K_FIFTH_CAPTURES
    stores=$K_FIFTH_STORES
  fi
  key="$K_REVIEW_OUT/$panel.json.gz"
  run "$review/ledger.py" "$panel"
  run "$K_CENTERED/reprice_planes.py" "$K_REPO" "$K_REPO/artifacts/rekv-solve/directional/resident/$panel/pins/manifest.json" \
    "$cap" "$stores" "$key" "$K_REVIEW_OUT/$panel-masses" "$K_REVIEW_OUT/planes-centered-$panel.json.gz"
  run "$review/composed_ledger.py" "$panel"
done
run "$review/audit_native.py"
run "$review/audit_native.py" fifth pg19-test-15562-32768 9
run "$review/receipt.py"
if [[ -f "$review/audit-findings.json" ]]; then
  rtk proxy cmp "$review/audit-findings.json" "$K_REVIEW_OUT/audit-findings.json"
fi
run - <<'PY'
import gzip,hashlib,json,os
from pathlib import Path
p=Path(os.environ["K_REVIEW_OUT"])
for name,expected in {
 "fourth.json.gz":"d769bf23c5a302e1f818cfa7ef19bb039e6b732cb840e490169d4e6009466fed",
 "planes-centered-fourth.json.gz":"5d5598893d80953afa56e0216883431073f80048b4d3e5ed4a6ed513ccd09d38",
 "fifth.json.gz":"bd94d33cd6b107c9f7d8c62775a7585f5e6a9a1a56ed8c45a2769f7b153b2f12",
 "planes-centered-fifth.json.gz":"0f82f67107afdd61fb91ffea87fbb56e28a1c40ca0c97c13404d7eac30e1f7e8",
 "forced.json.gz":"4a94e5c2587d87641811671f74d362bf98b088b23a00fb52cac8dfb0dba92200"}.items():
     assert hashlib.sha256((p/name).read_bytes()).hexdigest()==expected,name
force=json.loads(gzip.decompress((p/"forced.json.gz").read_bytes()))["histories"][0]["calls"][0]
f=force["staged"]["groups"][1]
assert (f["initial_pages"],f["paid_pages"],f["all_pages"])==(488,900,900)
assert f["components"]["retry_keys"]==(900-488)*128
assert f["components"]["retry_values"]==78848 and force["staged"]["retry_bytes"]==131584
assert f["output_sha256"]==force["full"]["groups"][1]["output_sha256"]
PY
