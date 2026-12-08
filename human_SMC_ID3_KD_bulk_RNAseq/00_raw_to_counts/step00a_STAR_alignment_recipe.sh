#!/usr/bin/env bash


set -euo pipefail
# Reconstructed from BAM @PG: STAR 2.4.1a, Homo_sapiens_assembly19/v1.

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
sample="${1:?Sample and lane key}"
r1="$(realpath "${2:?Uncompressed R1 FASTQ}")"
r2="$(realpath "${3:?Uncompressed R2 FASTQ}")"
index="$(realpath "${4:?Original provider STAR index}")"
gtf="$(realpath "${5:?Original provider assembly19 GTF}")"
out="$here/results/STAR/$sample";mkdir -p "$out"
"${STAR:-STAR}" --genomeDir "$index" --runThreadN 1 --readFilesIn "$r1" "$r2" --twopassMode Basic --outSAMstrandField intronMotif --alignIntronMax 1000000 --alignMatesGapMax 1000000 --sjdbScore 2 --outSAMtype BAM Unsorted --outSAMattributes NH HI NM MD AS XS --outFilterType BySJout --outSAMunmapped Within --genomeLoad NoSharedMemory --outFilterScoreMinOverLread 0 --outFilterMatchNminOverLread 0 --outFilterMismatchNmax 999 --outFilterMultimapNmax 20 --outFileNamePrefix "$out/" --sjdbGTFfile "$gtf"
