#!/bin/bash
# Offline build from the draft and the follow-up. Run from the repository root.
set -euo pipefail
export LEAN_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d "${TMPDIR:-/tmp}/tc-replay.XXXXXXXX")
echo "Local logs retained at $tmp"
x=artifacts/tc-followup
d=artifacts/tc-decision-sprint
n=artifacts/tc-overnight
lean --version | grep -F 'version 4.36.0,'
shasum -a 256 -c "$d/SHA256SUMS" > "$tmp/sprint.inputs"
(cd "$n" && shasum -a 256 -c SHA256SUMS) > "$tmp/draft.inputs"
mkdir "$tmp/base"
cp -R lean/DecisionCertificates lean/DecisionCertificates.lean lean/ManuscriptAudit.lean \
  lean/CheckDecisionCertificatesAxioms.lean lean/decision-certificates.toml \
  lean/lean-toolchain "$tmp/base/"
(
    cd "$tmp/base"
    lake -f decision-certificates.toml --no-cache --wfail build DecisionCertificates ManuscriptAudit > build.log
    lake -f decision-certificates.toml env lean -j1 -DwarningAsError=true \
        CheckDecisionCertificatesAxioms.lean > audit.log
)
sed -n '/^Audited /,$p' "$d/lean-audit.log" > "$tmp/expected.log"
cmp "$tmp/base/audit.log" "$tmp/expected.log"
head -1 "$tmp/base/audit.log"
for part in t/cutorder t/pilot shared/cyclic shared/positive shared/lean shared/word
do
    name=${part##*/}
    (
        cd "$n/$part"
        shasum -a 256 -c SHA256SUMS > "$tmp/$name.inputs"
        python3.11 -B verify.py > "$tmp/$name.log"
        # Build triples differ across platforms. Check the pinned version independently.
        grep -F 'version 4.36.0,' "$tmp/$name.log" > /dev/null
        tail -n +2 "$tmp/$name.log" > "$tmp/$name.body"
        tail -n +2 verification.txt > "$tmp/$name.expected"
        cmp "$tmp/$name.body" "$tmp/$name.expected"
    )
    printf 'Verified %s\n' "$part"
done
if [[ -d /private/tmp && -w /private/tmp ]]; then
    python3.11 -B "$x/reviews/angle-lean/check.py" | cmp - "$x/reviews/angle-lean/check.txt"
    echo "Verified AngleGate and independent malformed-input controls"
else
    bash "$x/cutoff/lean/verify.sh"
    echo "Verified AngleGate. The separate /private/tmp-specific audit was skipped."
fi
