#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORKERS="${N8_WORKERS:-4}"
BIN="${TMPDIR:-/tmp}/ising_n8_dyadic_$$"
trap 'rm -f "$BIN"' EXIT
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic "$DIR/dyadic.cpp" -o "$BIN"
python3 -B "$DIR/verify.py" --dyadic "$BIN" --workers "$WORKERS" "$@"
