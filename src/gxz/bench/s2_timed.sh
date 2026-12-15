#!/bin/sh
# Stage 2 timing wrapper with the lock protocol and row format of
# scripts/timed_run.sh (AGENTS.md Section 6.2), for hosts or sessions where
# that script cannot be used unchanged:
#   - galitime runs with -g (GNU time) when gtime exists, because BSD
#     "time -l" needs a sysctl that a sandboxed session may not have, which
#     leaves max_ram_kb empty;
#   - a lock held by somebody else is never removed (the owner cannot be
#     probed with ps from a sandbox); the wrapper waits, and gives up after
#     S2_LOCK_WAIT seconds (default 7200).
# Usage (from the xz-bact root): s2_timed.sh <tag> <experiment> <command> [arg ...]
# Rows are appended to benchmarking-files/<tag>/timings.tsv.
set -u
[ $# -ge 3 ] || { echo "usage: $0 <tag> <experiment> <command> [arg ...]" >&2; exit 2; }
tag=$1; experiment=$2; shift 2
root=$(pwd)
out=$root/benchmarking-files/$tag
lock=$root/benchmarking-files/.timing.lock
tsv=$out/timings.tsv
mkdir -p "$out" || exit 1
waited=0
until mkdir "$lock" 2>/dev/null; do
	if [ "$waited" -ge "${S2_LOCK_WAIT:-7200}" ]; then
		echo "[s2_timed] gave up waiting for the lock held by: $(cat "$lock/owner" 2>/dev/null)" >&2
		exit 75
	fi
	[ $((waited % 300)) -ne 0 ] || echo "[s2_timed] waiting for lock held by: $(cat "$lock/owner" 2>/dev/null)" >&2
	sleep 5
	waited=$((waited + 5))
done
echo $$ > "$lock/pid"
echo "$tag $experiment (pid $$)" > "$lock/owner"
tmp=$(mktemp "${TMPDIR:-/tmp}/s2_timed.XXXXXX")
trap 'rm -rf "$lock" "$tmp"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM HUP
start=$(date '+%Y-%m-%d %H:%M:%S')
load1=$(LC_ALL=C uptime | sed -e 's/.*load average[s]*: *//' -e 's/[, ].*//')
g=
command -v gtime > /dev/null 2>&1 && g=-g
python3 "$root/scripts/galitime" $g -n "$experiment" -l "$tmp" -- "$@"
rc=$?
if [ -s "$tmp" ]; then
	[ -s "$tsv" ] || printf 'datetime\tload1\t%s\n' "$(head -n 1 "$tmp")" > "$tsv"
	tail -n +2 "$tmp" | while IFS= read -r row; do
		[ -n "$row" ] && printf '%s\t%s\t%s\n' "$start" "$load1" "$row"
	done | tee -a "$tsv" >&2
fi
exit $rc
