#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 3 ]]; then
    echo "usage: $0 <manifest.tsv> <out.fa> <threads>" >&2
    exit 2
fi
here=$(cd "$(dirname "$0")" && pwd)
if [[ ! -x "$here/helixforge" ]]; then
    echo "HelixForge is not built; run build.sh first" >&2
    exit 2
fi
exec "$here/helixforge" "$1" "$2" "$3"
