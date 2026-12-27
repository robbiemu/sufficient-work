#!/bin/sh
set -eu
R=artifacts/tc-followup/reviews/risk51
shasum -a 256 -c "$R/inputs.sha256"
cd "$R"
tmpdir=$(mktemp -d /private/tmp/risk51.XXXXXXXX)
clang++ --version | head -1
python3.11 --version
for name in verify grid
do
    src="$name.cpp"
    if [ "$name" = verify ]
    then
        src=../../pilot/stronger/verify.cpp
    fi
    clang++ -std=c++17 -O3 -Wall -Wextra "$src" -o "$tmpdir/$name"
    "$tmpdir/$name" > "$tmpdir/$name.txt"
    cmp "$name.txt" "$tmpdir/$name.txt"
    clang++ -std=c++17 -O2 -Wall -Wextra -fsanitize=undefined \
        -fno-sanitize-recover=undefined "$src" -o "$tmpdir/$name-ubsan"
    "$tmpdir/$name-ubsan" > "$tmpdir/$name-ubsan.txt"
    cmp "$name.txt" "$tmpdir/$name-ubsan.txt"
    grep '^Final grid' "$tmpdir/$name.txt" > "$tmpdir/$name.line"
    echo "$name normal and sanitized replays agree"
done
cmp "$tmpdir/verify.line" "$tmpdir/grid.line"
cmp verify.txt ../../pilot/stronger/verify.txt
python3.11 -B ../../pilot/stronger/example.py > "$tmpdir/example.txt"
cmp example.txt "$tmpdir/example.txt"
cmp example.txt ../../pilot/stronger/example.txt
python3.11 -B check.py > "$tmpdir/check.txt"
cmp check.txt "$tmpdir/check.txt"
echo "Final grids and Python replays agree"
