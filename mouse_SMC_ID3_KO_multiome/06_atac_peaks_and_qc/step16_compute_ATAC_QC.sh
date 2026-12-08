#!/usr/bin/env bash

set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../.." && pwd)"
input="$root/input_data/mouse_SMC_ID3_KO_multiome"
mkdir -p "$here/results/qc"
pycistopic qc --fragments "$input/source_inputs/ATAC/atac_fragments.tsv.gz" --regions "$here/results/consensus_peak_calling/consensus_regions.bed" --tss "$input/reference/tss.bed" --output "$here/results/qc/ID3"
