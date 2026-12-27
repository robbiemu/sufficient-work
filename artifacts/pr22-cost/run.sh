#!/bin/bash
# Called only in a fresh private working directory. Keep operator logs private.
set -euo pipefail
umask 077
name=$1
limit=$2
shift 2
[[ $name =~ ^[a-z0-9_]+$ && $limit =~ ^[1-9][0-9]*$ ]] || exit 74
log="logs/$name"
mkdir "$log"
date +%s.%N > "$log/start"
set +e
bash scripts/one_cpu16.sh "$limit" "$@" > "$log/out" 2> "$log/err"
status=$?
set -e
date +%s.%N > "$log/end"
echo "$status" > "$log/code"
printf '%s status=%d start=%s end=%s\n' "$name" "$status" "$(cat "$log/start")" "$(cat "$log/end")"
tail -n 4 "$log/out"
if [[ $status -ne 0 ]]; then
    # Do not copy full process listings, service names, URLs or remote tracebacks.
    grep -E '^(  File "scripts/|[[:alnum:]]+(Error|Exception):|AssertionError$|MemoryError$)' "$log/err" |
        grep -v -E 'https?://|/home/' | tail -n 3 || true
fi
exit "$status"
