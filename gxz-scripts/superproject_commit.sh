#!/bin/sh
# Superproject sync for a shared xz-bact checkout (AGENTS.md Section 3.4):
# stage and commit only this agent's own paths, with a pathspec so entries
# staged by other agents stay out of the commit; retry on index.lock.
#
# Usage: superproject_commit.sh <xz-bact root> <milestone-number>
set -u
ROOT=$1
N=$2
A=stage1-claude-opus-5.5-extra
SUB=xz-$A
LOG=logs/$A.md
P=paper/records/agents/$A.md
cd "$ROOT" || exit 1
SHA=$(git -C "$SUB" rev-parse --short=8 HEAD)
MSG="$A: milestone $N ($SHA)"
try=0
until git add "$SUB" "$LOG" "$P" && git commit -q -m "$MSG" -- "$SUB" "$LOG" "$P"; do
	try=$((try + 1))
	if [ $try -ge 30 ]; then
		echo "superproject commit failed" >&2
		exit 1
	fi
	sleep 10
done
git log -1 --format='%h %s' -- "$SUB" "$LOG" "$P"
try=0
until git push -q origin HEAD:main; do
	try=$((try + 1))
	[ $try -ge 5 ] && { echo "push failed" >&2; exit 1; }
	git pull -q --no-rebase --no-edit origin main || exit 1
done
