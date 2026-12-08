#!/usr/bin/env bash


set -euo pipefail
# Original: Cell Ranger ARC 2.0.2; standard mm10-2020-A-2.0.0.
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
sample="${1:?Use B6, ID3, ApoE or ID3ApoE}"
fastqs="$(realpath "${2:?FASTQ directory}")"
standard="$(realpath "${3:?Standard ARC reference}")"
reporter="$(realpath "${4:?Reporter ARC reference}")"
case "$sample" in
 B6) gex=B6_MAM; atac=B6_ATAC_MAM ;;
 ID3) gex=ID3B66M_MAM; atac=ID3B66M_ATAC_MAM ;;
 ApoE) gex=APOE4MHFD_MAM; atac=APOE4MHFD_ATAC_MAM ;;
 ID3ApoE) gex=ID3ApoE4M_MAM; atac=ID3ApoE4M_ATAC_MAH ;;
 *) echo "Unknown sample key" >&2; exit 2 ;;
esac
out="$here/results/raw_counts/$sample"
mkdir -p "$out"
printf 'fastqs,sample,library_type\n%s,%s,Gene Expression\n%s,%s,Chromatin Accessibility\n' "$fastqs" "$gex" "$fastqs" "$atac" > "$out/libraries.csv"
cd "$out"
arc="${CELLRANGER_ARC:-cellranger-arc}"
"$arc" --version > software_version.txt
"$arc" count --id="${sample}_arc" --reference="$standard" --libraries="$out/libraries.csv" --localcores=16 --localmem=64
"$arc" count --id="${sample}_arc_mod" --reference="$reporter" --libraries="$out/libraries.csv" --localcores=16 --localmem=64
