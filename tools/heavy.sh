#!/bin/sh
# Run a heavy command inside the memory-capped user slice heavy.slice (see ~/.config/systemd/user/heavy.slice and
# CLAUDE.md), with a per-job memory limit and /usr/bin/time -v.  If the job exceeds its limit, or all the jobs together
# exceed the limit of the slice, the kernel kills a job inside the slice (exit code 137); the rest of the system
# (terminals, Claude Code) is not affected.
#
#   tools/heavy.sh [-m MEM] [-s SWAP] [-l LOG] [-b] -- command args...
#     -m MEM   memory limit of this job (default 4G)
#     -s SWAP  swap limit of this job (default 1G)
#     -l LOG   file for the /usr/bin/time -v report (default: heavy-<time>.time in the current directory)
#     -b       run in the background, detached from the terminal (output to LOG.out)
#     -c CPUS  restrict the job and its children to these CPUs (taskset list, e.g. 1,3)
# At the end the Maximum resident set size and the exit status are printed (foreground) or left in LOG.
MEM=4G; SWAP=1G; LOG=""; BG=0; CPUS=""
while [ $# -gt 0 ]; do
  case "$1" in
    -m) MEM=$2; shift 2 ;;
    -s) SWAP=$2; shift 2 ;;
    -l) LOG=$2; shift 2 ;;
    -b) BG=1; shift ;;
    -c) CPUS=$2; shift 2 ;;
    --) shift; break ;;
    *) break ;;
  esac
done
[ $# -gt 0 ] || { echo "usage: tools/heavy.sh [-m MEM] [-s SWAP] [-l LOG] [-b] -- command ..." >&2; exit 2; }
[ -n "$LOG" ] || LOG="heavy-$(date +%Y%m%d-%H%M%S).time"
systemctl --user start heavy.slice 2>/dev/null
[ -n "$CPUS" ] && set -- taskset -c "$CPUS" "$@"
run() {
  systemd-run --user --scope --quiet --slice=heavy.slice -p MemoryMax="$MEM" -p MemorySwapMax="$SWAP" -p OOMPolicy=continue -- \
    /usr/bin/time -v -o "$LOG" "$@"
}
if [ $BG -eq 1 ]; then
  # sh -c: $0 = MEM, $1 = SWAP, $2 = LOG, then the command
  setsid nohup sh -c 'm=$0; s=$1; l=$2; shift 2
    systemd-run --user --scope --quiet --slice=heavy.slice -p MemoryMax="$m" -p MemorySwapMax="$s" -p OOMPolicy=continue -- /usr/bin/time -v -o "$l" "$@"
    echo "exit status $?" >> "$l"' \
    "$MEM" "$SWAP" "$LOG" "$@" > "$LOG.out" 2>&1 < /dev/null &
  echo "started in heavy.slice (MemoryMax=$MEM, MemorySwapMax=$SWAP); report: $LOG, output: $LOG.out"
  exit 0
fi
run "$@"
st=$?
grep -E "Maximum resident set size|Elapsed \(wall" "$LOG" 2>/dev/null
if [ $st -eq 137 ] || grep -q "terminated by signal 9" "$LOG" 2>/dev/null; then
  echo "killed by the memory limit ($MEM) or by the limit of heavy.slice (OOM, exit status 137)" >&2
  st=137
fi
exit $st
