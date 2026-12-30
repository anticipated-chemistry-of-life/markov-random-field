#!/usr/bin/env bash
#
# Compare two output directories of the byte-identity check, file by file.
#
# Usage:  compare.sh <base-dir> <this-dir> [--allow-extra <file>]...
#
# Every file that both sides wrote must be identical. A file that one side alone wrote is a
# divergence too. --allow-extra accepts a file that <this-dir> alone holds, for a change that adds
# an output. Only `*.log` is left out, because it holds wall-clock timings.
#
# Every check runs before the script fails, so one run shows every divergence.

set -euo pipefail

usage="usage: compare.sh <base-dir> <this-dir> [--allow-extra <file>]..."
BASE_DIR="${1:?$usage}"
THIS_DIR="${2:?$usage}"
shift 2

allowed=()
while (($# > 0)); do
    if [[ "$1" != --allow-extra || -z "${2:-}" ]]; then
        echo "$usage" >&2
        exit 2
    fi
    allowed+=("$2")
    shift 2
done

# `|| true` keeps `pipefail` from aborting on an empty grep.
list_outputs() { (cd "$1" && ls -1 | grep -Ev '\.log$' | LC_ALL=C sort) || true; }

is_allowed() {
    local file
    for file in ${allowed[@]+"${allowed[@]}"}; do
        [[ "$file" == "$1" ]] && return 0
    done
    return 1
}

failed=0
n_files=0
n_extra=0

while IFS= read -r file; do
    [[ -n "$file" ]] || continue
    if [[ ! -e "$THIS_DIR/$file" ]]; then
        echo "FAIL: only the base wrote $file" >&2
        failed=1
        continue
    fi
    n_files=$((n_files + 1))
    if ! cmp -s "$BASE_DIR/$file" "$THIS_DIR/$file"; then
        echo "FAIL: $file differs" >&2
        diff "$BASE_DIR/$file" "$THIS_DIR/$file" | head -20 >&2 || true
        failed=1
    fi
done <<<"$(list_outputs "$BASE_DIR")"

while IFS= read -r file; do
    [[ -n "$file" && ! -e "$BASE_DIR/$file" ]] || continue
    if is_allowed "$file"; then
        echo "allowed: only this tree wrote $file"
        n_extra=$((n_extra + 1))
    else
        echo "FAIL: only this tree wrote $file. If the change adds it, pass --allow-extra $file" >&2
        failed=1
    fi
done <<<"$(list_outputs "$THIS_DIR")"

if ((n_files == 0)); then
    echo "FAIL: there is no file that both sides wrote" >&2
    exit 1
fi
if ((failed)); then
    echo "compared the $n_files files that both sides wrote" >&2
    exit 1
fi
echo "byte-identical: $n_files files, $n_extra allowed extra"
