#!/bin/sh
# Byte comparison of a produced file with a stored one; one line of result on stdout.
#   usage: same.sh PRODUCED STORED
if [ $# -ne 2 ]; then echo "usage: same.sh PRODUCED STORED" >&2; exit 2; fi
if cmp -s "$1" "$2"; then echo "   $(basename "$1") identical to stored"; else echo "   $(basename "$1") DIFFERS from stored ($2)"; exit 1; fi
