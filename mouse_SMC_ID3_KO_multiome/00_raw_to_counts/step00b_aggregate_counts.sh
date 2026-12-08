#!/usr/bin/env bash


set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
reference="$(realpath "${1:?Standard ARC reference}")"
out="$here/results";mkdir -p "$out"
csv="$out/aggregation.csv"
printf 'library_id,atac_fragments,per_barcode_metrics,gex_molecule_info\n' > "$csv"
for sample in B6 ID3 ApoE ID3ApoE; do
 d="$out/raw_counts/$sample/${sample}_arc/outs"
 printf '%s,%s,%s,%s\n' "$sample" "$d/atac_fragments.tsv.gz" "$d/per_barcode_metrics.csv" "$d/gex_molecule_info.h5" >> "$csv"
done
cd "$out"
"${CELLRANGER_ARC:-cellranger-arc}" aggr --id=ID3_06M_arc_aggr --csv="$csv" --normalize=none --reference="$reference"
