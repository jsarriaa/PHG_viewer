#!/usr/bin/env bash
# Publishes the viewer: runs the tests, removes old data from the git history and pushes main to GitHub.
#
# Old data = file versions that are no longer in the current commit and are larger than MIN_KB (200 KB by
# default): previous data tiles, deleted chromosomes or graphs. They are stripped from every commit with
# git filter-repo, so the repository only keeps the data the website serves. Code history is kept (code
# files are smaller than MIN_KB).
#
# This rewrites history when there is old data to remove: commit ids change and main is force-pushed
# (only if GitHub still has the main this clone last fetched). Other clones then need
#   git fetch && git reset --hard origin/main      (or a fresh clone)
#
# Usage: ./publish.sh [--dry-run]        (make publish / make publish-dry)
# Needs git filter-repo:  python3 -m pip install --user git-filter-repo
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$PATH"

DRY=0
[[ "${1:-}" == "--dry-run" ]] && DRY=1
MIN_KB=${MIN_KB:-200}
REMOTE=origin
BRANCH=main
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
say() { echo "[publish] $*"; }

git filter-repo --version > /dev/null 2>&1 || { say "git filter-repo missing: python3 -m pip install --user git-filter-repo"; exit 1; }
URL=$(git remote get-url $REMOTE)
[[ $(git rev-parse --abbrev-ref HEAD) == "$BRANCH" ]] || { say "not on $BRANCH"; exit 1; }
[[ -z $(git status --porcelain) ]] || { say "uncommitted changes: commit them first"; git status --short | head; exit 1; }

git fetch -q $REMOTE
REMOTE_SHA=$(git rev-parse $REMOTE/$BRANCH)
if ! git merge-base --is-ancestor "$REMOTE_SHA" HEAD; then
    say "GitHub has commits that are not here ($REMOTE/$BRANCH = ${REMOTE_SHA:0:7}): pull or check them first"
    exit 1
fi
AHEAD=$(git rev-list --count "$REMOTE_SHA"..HEAD)

say "tests"
python3 tests/test_build.py > "$TMP/tests.log" 2>&1 || { cat "$TMP/tests.log"; say "tests failed"; exit 1; }

# old data: blobs anywhere in the history, not in the current commit, larger than MIN_KB
git ls-tree -r HEAD --format='%(objectname)' | sort -u > "$TMP/head"
git rev-list --objects --all \
    | git cat-file --batch-check='%(objecttype) %(objectname) %(objectsize) %(rest)' \
    | awk -v min=$((MIN_KB * 1024)) '$1 == "blob" && $3 > min {print $2 "\t" $3 "\t" $4}' \
    | sort -u -k1,1 > "$TMP/big"
awk -F'\t' 'NR == FNR {head[$1]; next} !($1 in head)' "$TMP/head" "$TMP/big" > "$TMP/old"
N_OLD=$(wc -l < "$TMP/old")
MB_OLD=$(awk -F'\t' '{s += $2} END {printf "%.0f", s / 1e6}' "$TMP/old")
say "$AHEAD new commit(s) to push; old data in history: $N_OLD files, $MB_OLD MB (uncompressed)"
[[ $N_OLD -gt 0 ]] && cut -f3 "$TMP/old" | sed 's#/[^/]*$#/…#' | sort | uniq -c | sort -rn | head -10 | sed 's/^/    /'

if [[ $AHEAD -eq 0 && $N_OLD -eq 0 ]]; then
    say "nothing to publish"
    exit 0
fi
if [[ $DRY -eq 1 ]]; then
    say "dry run: nothing changed"
    exit 0
fi

if [[ $N_OLD -gt 0 ]]; then
    say "removing old data from the history (git filter-repo)"
    cut -f1 "$TMP/old" > "$TMP/old_ids"
    git filter-repo --force --quiet --strip-blobs-with-ids "$TMP/old_ids"
    git remote get-url $REMOTE > /dev/null 2>&1 || git remote add $REMOTE "$URL"   # filter-repo removes it
    git reflog expire --expire=now --all
    git gc -q --prune=now
fi

say "pushing $BRANCH to $URL"
git push --force-with-lease=$BRANCH:"$REMOTE_SHA" $REMOTE $BRANCH
git branch -q --set-upstream-to=$REMOTE/$BRANCH
say "done: $(git log --oneline -1); repository $(du -sh .git | cut -f1)"
