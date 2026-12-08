#!/usr/bin/env bash


set -euo pipefail
# Original software: Cell Ranger 7.0.1. Abdominal samples 104/106 are outside this scope.
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
sample="${1:?Use 103 or 105}"
fastqs="$(realpath "${2:?FASTQ directory}")"
reference="$(realpath "${3:?refdata-gex-mm10-2020-A}")"
case "$sample" in 103) time=0M ;; 105) time=4M ;; *) exit 2 ;; esac
mkdir -p "$here/results";cd "$here/results"
"${CELLRANGER:-cellranger}" count --id="Yale_${sample}_Ascending_${time}_HFD" --transcriptome="$reference" --fastqs="$fastqs" --sample="Yale${sample}" --chemistry=auto --include-introns=true --localcores=16 --localmem=64 --nosecondary --disable-ui
