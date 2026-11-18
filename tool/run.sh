#!/usr/bin/env bash
set -euo pipefail
tool_dir=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ $# != 3 ]]; then
    echo "Usage: run.sh <manifest.tsv> <out.fa> <threads>" >&2
    exit 2
fi
if [[ ! "$3" =~ ^[1-9][0-9]*$ ]]; then
    echo "Thread count must be a positive integer" >&2
    exit 2
fi
export OMP_WAIT_POLICY=PASSIVE
scratch=$(mktemp -d -- "$PWD/rillweaver.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
program="$tool_dir/rillweaver"
if [[ ! -x "$program" ]]; then
    program="$scratch/rillweaver"
    TMPDIR="$scratch" "$tool_dir/build.sh" "$program"
fi
"$program" "$1" "$scratch/contigs.fa" "$3" "$scratch"
mkdir -p -- "$(dirname -- "$2")"
mv -f -- "$scratch/contigs.fa" "$2"
