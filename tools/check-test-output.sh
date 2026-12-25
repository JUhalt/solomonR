#!/usr/bin/env bash
# Stops when the tests of R CMD check failed, whatever the check reported.
#
# Usage: bash tools/check-test-output.sh <folder of the check>
#
# testthat 3.3.2 takes a test to have stopped with an error only when the error
# is the last thing the test recorded. A warning after it, as from the test's
# own cleanup, hides it: the summary counts the failure, but test_check() ends
# normally and R CMD check says OK. This reads the summary instead.
set -u
files=$(find "$1" -name 'testthat.Rout*' -type f)
if [ -z "$files" ]; then
  echo "No output of the tests in $1."
  exit 1
fi
status=0
while IFS= read -r f; do
  summary=$(grep -aoE '\[ FAIL [0-9]+ \|[^]]*\]' "$f" | tail -n 1)
  echo "$f: ${summary:-no summary}"
  case "$summary" in
    "[ FAIL 0 |"*) ;;
    *) status=1 ;;
  esac
done <<< "$files"
exit $status
