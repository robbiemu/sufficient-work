#!/bin/sh
set -eu
umask 077
ulimit -t 40
r=artifacts/tc-followup/reviews/statistic
d=artifacts/tc-followup/pilot/statistic
shasum -a 256 -c "$r/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$d/inputs.sha256"
shasum -a 256 -c artifacts/tc-overnight/reviews/pilot57/inputs.sha256
TMPDIR=$(mktemp -d /private/tmp/statistic-review.XXXXXXXX)
export TMPDIR CLANG_MODULE_CACHE_PATH="$TMPDIR/cache"
python3.11 --version
clang++ --version | head -1
for name in seven extension example
do
    python3.11 -B "$d/$name.py" > "$TMPDIR/$name.txt"
    cmp "$d/$name.txt" "$TMPDIR/$name.txt"
    echo "$name matched"
done
clang++ -std=c++17 -O2 -Wall -Wextra -fsanitize=undefined \
    -fno-sanitize-recover=all "$d/six.cpp" -o "$TMPDIR/six"
"$TMPDIR/six" > "$TMPDIR/six.txt"
cmp "$d/six.txt" "$TMPDIR/six.txt"
echo "six matched"
awk '
    /^Wide optimize/ {print "#include \"audit.hpp\""}
    {print}
    /assert\(upper\(\) == value\)/ {print "    prices = price;"}
    /if \(unit\*bound > target\*denom\)/ {print "    audit(bins, samples, t, bound);"}
    /if \(!still_needed/ {print "        screen(bins);"}
    /initialize\(\{48/ {print "    audit_finish();"}
' "$d/six.cpp" > "$TMPDIR/check.cpp"
clang++ -std=c++17 -O2 -Wall -Wextra -fsanitize=undefined \
    -fno-sanitize-recover=all -I "$r" "$TMPDIR/check.cpp" -o "$TMPDIR/check"
"$TMPDIR/check" > "$TMPDIR/check6.txt"
tail -n +2 "$TMPDIR/check6.txt" | cmp - "$d/six.txt"
python3.11 -B "$r/check.py" > "$TMPDIR/check.txt"
cat "$TMPDIR/check6.txt" "$TMPDIR/check.txt" | cmp - "$r/check.txt"
echo "independent checks matched"
