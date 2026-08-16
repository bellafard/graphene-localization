#!/bin/bash
# ---------------------------------------------------------------------------
# Sweep the disorder strength W and record the localization length xi(W).
# Builds the transfer-matrix program, runs it across a range of W, and writes
# localization_vs_disorder.dat (columns: W  xi).
# ---------------------------------------------------------------------------
set -e

BIN="$(mktemp /tmp/htm_XXXX)"
g++ -O2 ../src/honeycomb_transfer_matrix.cc -o "$BIN"

M=16          # ribbon half-width
N=2000        # blocks
S=10          # slices per block

printf "# W\txi\t(m=%d, n=%d, s=%d)\n" "$M" "$N" "$S" > localization_vs_disorder.dat
for W in 0.5 0.75 1.0 1.25 1.5 2.0 2.5 3.0 3.5 4.0 4.5 5.0 5.5 6.0; do
    xi=$("$BIN" "$M" "$N" "$S" "$W" | head -1 | sed -E 's/.*xi = ([0-9.]+).*/\1/')
    printf "%s\t%s\n" "$W" "$xi" >> localization_vs_disorder.dat
    echo "W = $W  ->  xi = $xi"
done

rm -f "$BIN" lyapunov_m*.dat
echo "wrote localization_vs_disorder.dat"
