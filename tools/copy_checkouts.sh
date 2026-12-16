#!/usr/bin/env bash
#
# Copy the gitignored coretools/ and stattools/ checkouts from one source tree to another.
#
# Usage:  tools/copy_checkouts.sh <from> <to>
#
# A checkout that already exists in <to> stays as it is. A missing one in <from> is skipped, and
# the configure of <to> then fetches it. The copy is a copy-on-write clone where the filesystem
# supports it (APFS, btrfs, XFS), so it costs almost no disk.

set -euo pipefail

FROM="${1:?usage: copy_checkouts.sh <from> <to>}"
TO="${2:?usage: copy_checkouts.sh <from> <to>}"

for dir in coretools stattools; do
    [[ -d "$TO/$dir" ]] && continue
    [[ -d "$FROM/$dir" ]] || continue
    # BSD cp (macOS) clones with -c. GNU cp clones with --reflink=auto and has no -c.
    cp -cR "$FROM/$dir" "$TO/$dir" 2>/dev/null || cp -R --reflink=auto "$FROM/$dir" "$TO/$dir"
done
