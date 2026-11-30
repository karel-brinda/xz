#!/bin/sh
# Wait until no timed run of this agent holds the host-wide timing lock, so
# that untimed development runs never overlap this agent's reported timings
# (AGENTS.md 4.3). Usage: devguard.sh && <dev command>
ROOT=${XZ_BACT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
L=$ROOT/benchmarking-files/.timing.lock/owner
while grep -q '^stage1-claude-opus-5.5-extra ' "$L" 2>/dev/null; do
	sleep 2
done
