#!/usr/bin/env bash

set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
r="${RSCRIPT:-Rscript}";py="${PYTHON:-python}"
for dataset in GSE159677 GSE141031; do
 root="$here/results/$dataset"
 "$r" "$here/step04_run_native_bn.R" "$root" prepare
 # Independently seeded observed fits can use disjoint worker ranges as well.
 workers="${ID3_BN_WORKERS:-1}"
 [[ "$workers" =~ ^[1-9][0-9]*$ ]] && (( workers <= 32 )) || exit 2
 chunk=$(( (100 + workers - 1) / workers ))
 pids=()
 for (( first=1; first<=100; first+=chunk )); do
  last=$(( first + chunk - 1 )); (( last > 100 )) && last=100
  "$r" "$here/step04_run_native_bn.R" "$root" worker observed "$first" "$last" > "$root/logs/observed_worker_${first}_${last}.log" 2>&1 &
  pids+=("$!")
 done
 failed=0
 for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
 (( failed == 0 )) || { echo "An observed worker failed; inspect logs." >&2; exit 1; }
 # Each fit has its own fixed seed; disjoint ranges preserve the native RNG.
 workers="${ID3_BN_WORKERS:-1}"
 [[ "$workers" =~ ^[1-9][0-9]*$ ]] && (( workers <= 32 )) || exit 2
 chunk=$(( (10000 + workers - 1) / workers ))
 pids=()
 for (( first=1; first<=10000; first+=chunk )); do
  last=$(( first + chunk - 1 )); (( last > 10000 )) && last=10000
  "$r" "$here/step04_run_native_bn.R" "$root" worker permutation "$first" "$last" > "$root/logs/permutation_worker_${first}_${last}.log" 2>&1 &
  pids+=("$!")
 done
 failed=0
 for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
 (( failed == 0 )) || { echo "A null worker failed; inspect logs." >&2; exit 1; }
 "$r" "$here/step04_run_native_bn.R" "$root" aggregate
 "$r" "$here/step05_build_consensus.R" "$root"
 "$py" "$here/step06_filter_strength080_direction080.py" "$root/tables/consensus_edges.csv" "$root/tables/filtered_edges.csv"
done
"$py" "$here/step07_merge_species_networks.py"
