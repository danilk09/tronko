#!/usr/bin/env bash
# Build and assign with both tronko versions, then score.
# Usage: bash run.sh            (run inside tmux; safe to re-run, finished steps are skipped)
set -euo pipefail

# ---- settings ----
SP=${SP:-$HOME/sp_test}         # contains tronko_main/, tronko_new/, deps/gsl/
PREP=${PREP:-$SP/prep}          # output folder of prepare.py
RUNS=${RUNS:-$SP/runs}          # where builds and results are written
CPUS=0-7                        # cores you may use
NTHREADS=8                      # number of cores in CPUS
MEM_GB=32                       # memory limit per command
SP_ARGS="-s"                    # sum-of-pairs options, e.g. "-s -u 0.05"
CUTOFFS="0 1 2 3 5 8 10 15 20"  # tronko-assign LCA cut-offs (one point each on the curve)
VERSIONS="main new"
# ------------------

HERE=$(cd "$(dirname "$0")" && pwd)
export LD_LIBRARY_PATH=$SP/deps/gsl/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}

# low priority, limited cores, limited memory
safe() { ( ulimit -v $((MEM_GB * 1024 * 1024)); nice -n 19 taskset -c "$CPUS" "$@" ); }
find_bin() { find "$SP/tronko_$1/$2" -type f -name "$2" -perm -u+x | head -1; }

for t in famsa raxmlHPC-PTHREADS nw_reroot fasta2phyml.pl; do
    command -v "$t" >/dev/null || { echo "ERROR: $t is not on PATH"; exit 1; }
done
N=$(ls "$PREP"/ref_input/*_MSA.fasta | wc -l)
echo "clusters: $N"

for v in $VERSIONS; do
    B=$(find_bin "$v" tronko-build)
    A=$(find_bin "$v" tronko-assign)
    [ -n "$B" ] && [ -n "$A" ] || { echo "ERROR: binaries for tronko_$v not found"; exit 1; }
    OUT=$RUNS/$v
    mkdir -p "$OUT/build" "$OUT/results"

    if [ ! -s "$OUT/build/reference_tree.txt" ]; then
        echo "[$v] tronko-build ($B)"
        start=$SECONDS
        safe "$B" -y -e "$PREP/ref_input" -n "$N" -d "$OUT/build" $SP_ARGS -c "$NTHREADS" \
            > "$OUT/build.log" 2>&1
        echo "build_seconds $((SECONDS - start))" > "$OUT/build_time.txt"
    fi

    for c in $CUTOFFS; do
        [ -s "$OUT/results/c$c.txt" ] && continue
        echo "[$v] tronko-assign -c $c"
        safe "$A" -r -f "$OUT/build/reference_tree.txt" -a "$PREP/ref.fasta" \
            -s -g "$PREP/reads.fasta" -w -C "$NTHREADS" -c "$c" \
            -o "$OUT/results/c$c.txt" > "$OUT/results/c$c.log" 2>&1
    done
done

python3 "$HERE/score.py" --truth "$PREP/query_truth.txt" --runs "$RUNS" --out "$RUNS/score"
