#!/usr/bin/env bash
#
# Add a git worktree that builds without network access.
#
# coretools/ and stattools/ are FetchContent checkouts inside the source tree (CMakeLists.txt) and
# are gitignored, so a new worktree has neither. Without them its first configure clones both from
# Bitbucket. This script adds the worktree and copies both checkouts into it from this tree.
#
# Usage:  pixi run worktree <path> [<branch>] [<base>]
#
#   <branch>  given: create this branch at <base> and check it out.
#             empty or omitted: check out <base> detached.
#   <base>    the commit to start from (default HEAD).
#
# The new tree has no pixi environment yet. The first `pixi run ...` inside it installs one.

set -euo pipefail

TARGET="${1:?usage: worktree.sh <path> [<branch>] [<base>]}"
BRANCH="${2:-}"
BASE="${3:-HEAD}"
ROOT="$(git rev-parse --show-toplevel)"

if [[ -n "$BRANCH" ]]; then
    git -C "$ROOT" worktree add -b "$BRANCH" "$TARGET" "$BASE"
else
    git -C "$ROOT" worktree add --detach "$TARGET" "$BASE"
fi
"$ROOT/tools/copy_checkouts.sh" "$ROOT" "$TARGET"
