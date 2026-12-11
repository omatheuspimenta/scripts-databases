#!/usr/bin/env bash
# Step 0: download every public input the worked example needs into inputs/.
# Run from the worked_example folder. Safe to re-run: existing files are kept.
#
# Required environment variables (set them in config.sh):
#   SR_RELEASE_URL   base URL of the Sweet Recycler static release, holding
#                    <RUN>.tar.xz per-run archives
#   SR_METADATA_URL  URL of the released metadata table (Zenodo record)
#   SR_SUPP_URL      base URL holding the supplementary tables
# The R570 v2.1 annotation cannot be downloaded without a Phytozome account;
# see README.md, "Reference annotation".
set -euo pipefail

: "${SR_RELEASE_URL:?set SR_RELEASE_URL in config.sh}"
: "${SR_METADATA_URL:?set SR_METADATA_URL in config.sh}"
: "${SR_SUPP_URL:?set SR_SUPP_URL in config.sh}"


mkdir -p inputs/archives
fetch() {  # fetch URL DEST
  if [[ -s "$2" ]]; then echo "have $2"; return; fi
  echo "get  $2"; curl -fL --retry 3 -o "$2.part" "$1" && mv "$2.part" "$2"
}

fetch "$SR_METADATA_URL" inputs/metadata.csv
fetch "$SR_SUPP_URL/SupplementaryTable5_run_level_qc.tsv"  inputs/SupplementaryTable5_run_level_qc.tsv
fetch "$SR_SUPP_URL/SupplementaryTable26_lost_gene_ids.tsv" inputs/SupplementaryTable26_lost_gene_ids.tsv
# GO term table for release 2026-07-26 is shipped in data/ (that release is not in the GO archive).

# Per-run archives: the 80 runs of the final selection, listed with their MD5
# checksums in expected/archives.md5 (one "<md5>  <RUN>.tar.xz" line per run).
while read -r md5 name; do
  fetch "$SR_RELEASE_URL/$name" "inputs/archives/$name"
done < expected/archives.md5
( cd inputs/archives && md5sum -c ../../expected/archives.md5 )
echo "all inputs present and verified"
