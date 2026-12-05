#!/bin/sh
# Select the allocation profile at process startup. The R package stays unchanged.
set -eu
if [ "$#" -lt 2 ]; then
    echo "Usage: sh run-glibc.sh 2|12 COMMAND [ARG ...]" >&2
    exit 2
fi
case "$1" in 2|12) MALLOC_ARENA_MAX=$1 ;; *) echo "Choose one of the two tested arena limits (2 or 12)." >&2; exit 2 ;; esac
shift
export MALLOC_ARENA_MAX
exec "$@"
