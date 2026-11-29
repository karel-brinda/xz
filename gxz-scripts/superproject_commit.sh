#!/bin/sh
# Path-limited superproject commit for a shared xz-bact checkout.
#
# Several agents share one working tree and index; a plain `git commit`
# would also record their staged entries. This builds the commit from HEAD
# in a temporary index, touching only this agent's submodule gitlink, its
# log, and its own .gitmodules section, then advances main with a CAS
# update-ref and pushes.
#
# Usage: superproject_commit.sh <xz-bact root> <message>
set -eu
ROOT=$1
MSG=$2
AGENT=claude-opus-5.5-extra
SUB=xz-stage1-$AGENT
LOG=logs/stage1-$AGENT.md
cd "$ROOT"

OLD=$(git rev-parse HEAD)
TMPI=$(mktemp "${TMPDIR:-/tmp}/gxzidx.XXXXXX")
TMPM=$(mktemp "${TMPDIR:-/tmp}/gxzmod.XXXXXX")
trap 'rm -f "$TMPI" "$TMPM"' EXIT

SHA=$(git -C "$SUB" rev-parse HEAD)
LOGBLOB=$(git hash-object -w "$LOG")
git show "$OLD:.gitmodules" > "$TMPM"
if ! grep -q "submodule \"$SUB\"" "$TMPM"; then
	printf '[submodule "%s"]\n\tpath = %s\n\turl = ssh://git@github.com/karel-brinda/xz\n\tbranch = stage1-%s\n' \
		"$SUB" "$SUB" "$AGENT" >> "$TMPM"
fi
MODBLOB=$(git hash-object -w "$TMPM")

GIT_INDEX_FILE=$TMPI git read-tree "$OLD"
GIT_INDEX_FILE=$TMPI git update-index --add --cacheinfo "160000,$SHA,$SUB"
GIT_INDEX_FILE=$TMPI git update-index --add --cacheinfo "100644,$LOGBLOB,$LOG"
GIT_INDEX_FILE=$TMPI git update-index --add --cacheinfo "100644,$MODBLOB,.gitmodules"
TREE=$(GIT_INDEX_FILE=$TMPI git write-tree)
if [ "$TREE" = "$(git rev-parse "$OLD^{tree}")" ]; then
	echo "nothing to commit"
	exit 0
fi
NEW=$(printf '%s\n' "$MSG" | git commit-tree "$TREE" -p "$OLD")
git update-ref refs/heads/main "$NEW" "$OLD"

# Keep the shared index consistent for this agent's own paths only.
git update-index --add --cacheinfo "160000,$SHA,$SUB"
git update-index --add --cacheinfo "100644,$LOGBLOB,$LOG"

echo "committed $(git rev-parse --short "$NEW")"
git push -q origin main
