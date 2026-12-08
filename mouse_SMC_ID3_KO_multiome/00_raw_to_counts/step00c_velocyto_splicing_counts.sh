#!/usr/bin/env bash

set -euo pipefail
# The run10x-compatible BAM name is created as a symlink in staging; the original BAM is never renamed.
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
sample="${1:?Use B6, ID3, ApoE or ID3ApoE}"
source="$(realpath "${2:?Standard ARC outs directory}")"
gtf="$(realpath "${3:?Original GENCODE M23 GTF}")"
case "$sample" in B6|ID3|ApoE|ID3ApoE) ;; *) exit 2 ;; esac
out="$here/results/velocyto/$sample"
mkdir -p "$out/outs/filtered_feature_bc_matrix"
test -f "$source/gex_possorted_bam.bam"
ln -s "$source/gex_possorted_bam.bam" "$out/outs/possorted_genome_bam.bam"
if [[ -f "$source/gex_possorted_bam.bam.bai" ]]; then
 ln -s "$source/gex_possorted_bam.bam.bai" "$out/outs/possorted_genome_bam.bam.bai"
fi
ln -s "$source/filtered_feature_bc_matrix/barcodes.tsv.gz" "$out/outs/filtered_feature_bc_matrix/barcodes.tsv.gz"
velocyto run10x "$out" "$gtf"
