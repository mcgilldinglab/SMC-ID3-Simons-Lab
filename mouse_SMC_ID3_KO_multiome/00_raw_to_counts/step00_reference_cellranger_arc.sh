#!/usr/bin/env bash

set -euo pipefail
ID3_HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
ID3_ROOT="$(cd -- "$ID3_HERE/../.." && pwd -P)"
ID3_REF="$ID3_ROOT/input_data/mouse_SMC_ID3_KO_multiome/reference/cellranger_arc_reporter"
ID3_OUT="$ID3_HERE/results/references"
mkdir -p "$ID3_OUT"
python3 - "$ID3_REF" "$ID3_OUT/mmmouse.config" <<'PY'
from pathlib import Path
import sys,json
ref=Path(sys.argv[1]);out=Path(sys.argv[2])
out.write_text("{\n    organism: \"mmouse\"\n    genome: [\"mmmodi_full\"]\n    input_fasta: ["+
               json.dumps(str(ref/"genome_arc.fa"))+"]\n    input_gtf: ["+
               json.dumps(str(ref/"genes_arc.gtf"))+"]\n}\n")
PY
cd "$ID3_OUT"
cellranger-arc mkref --config="$ID3_OUT/mmmouse.config"
