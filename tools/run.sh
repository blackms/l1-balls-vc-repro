#!/bin/sh
# Run one command of the package and keep its output.
#   usage: run.sh [-a] LOG command [args...]
#          run.sh -n LOG [LOG ...]
# stdout goes to LOG, stderr to LOG.err, the wall-clock time (seconds), the exit status and the command line to
# LOG.time.  With -a everything is appended (several runs written to the same log).  The exit status is the command's.
# With -n nothing is run: the three files of each LOG are created empty (start of a log that is then appended to).
if [ $# -lt 2 ] || { [ "$1" = "-a" ] && [ $# -lt 3 ]; }; then
  echo "usage: run.sh [-a] LOG command [args...]   |   run.sh -n LOG [LOG ...]" >&2; exit 2
fi
if [ "$1" = "-n" ]; then
  shift
  for log in "$@"; do mkdir -p "$(dirname "$log")"; : > "$log"; : > "$log.err"; : > "$log.time"; done
  exit 0
fi
append=0
if [ "$1" = "-a" ]; then append=1; shift; fi
log=$1; shift
mkdir -p "$(dirname "$log")"
if [ $append -eq 0 ]; then : > "$log"; : > "$log.err"; : > "$log.time"; fi
t0=$(date +%s.%N)
"$@" >> "$log" 2>> "$log.err"
rc=$?
t1=$(date +%s.%N)
printf '%s s\trc=%s\t%s\n' "$(echo "$t1 $t0" | awk '{printf "%.2f", $1 - $2}')" "$rc" "$*" >> "$log.time"
if [ $rc -ne 0 ]; then echo "FAILED (rc=$rc): $*  -- see $log.err" >&2; fi
exit $rc
