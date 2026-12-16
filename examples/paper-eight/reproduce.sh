#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 5 ]]; then
  echo "Usage: bash reproduce.sh INTEGRATED_RDS LINCS_METADATA_DIR GSE70138_GCTX GSE92742_GCTX NEW_OUT_DIR [C1 ... C8]" >&2
  exit 2
fi
src=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$src/../.." && pwd)
expr=$(realpath "$1")
meta=$(realpath "$2")
phase2=$(realpath "$3")
phase1=$(realpath "$4")
mkdir "$5"
run=$(cd "$5" && pwd)
shift 5
cd "$run"
mkdir output
Rscript "$src/limma.R" "$expr" "$src/assignments.csv.gz"
Rscript "$src/paper-reference.R" "$meta" "$phase2" "$phase1"
for i in {1..8}; do Rscript "$src/paper-tests.R" "$i" "$repo/data/FDA_drug.rda"; done
Rscript "$src/release-ks.R" "$repo/data/FDA_drug.rda"
# The selector reads the tests for these exact cell assignments and this reference.
Rscript -e 'k <- paste0("C",1:8); hits <- setNames(lapply(k,function(i) read.csv(sprintf("release/FDA-%s.csv",i))),k); saveRDS(hits,"output/drug_hits.rds")'
cd "$repo"
Rscript examples/score_breast_clusters.R "$run/output/degs.rds" "$run/output/metadata.rds" "$phase2" "$phase1" "$run/output" "$@"
