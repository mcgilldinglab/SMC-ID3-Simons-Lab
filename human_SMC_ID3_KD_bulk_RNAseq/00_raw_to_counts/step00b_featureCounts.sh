#!/usr/bin/env bash


set -euo pipefail
# Subread 2.0.3 with flags -p -B -C.
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
bams="$(realpath "${1:?Sample BAM directory}")"
gtf="$(realpath "${2:?Homo_sapiens.GRCh37.87.gtf}")"
out="$here/results/featureCounts";mkdir -p "$out"
for sample in EC-C2_7 SMC-C2_8 SMC-C3_9 SMC-ID3_1_10 SMC-ID3_2_11 SMC-ID3_2_12; do
 test -f "$bams/$sample.bam"
 "${FEATURECOUNTS:-featureCounts}" -T 8 -p -B -C -a "$gtf" -o "$out/${sample}_counts.txt" "$bams/$sample.bam"
done
