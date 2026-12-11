# Configuration for the worked example. Every path is relative to this folder.
# Edit only the URLs, or point a variable at a local copy you already have.

# Public sources
export SR_RELEASE_URL="${SR_RELEASE_URL:-https://genomics.esalq.usp.br/databases/releases/v2026.01/runs}"
export SR_METADATA_URL="${SR_METADATA_URL:-https://zenodo.org/records/23672228/files/metadata.csv}"
export SR_SUPP_URL="${SR_SUPP_URL:-https://raw.githubusercontent.com/omatheuspimenta/scripts-databases/main/raw/supplementary_content}"

# Local inputs (defaults are filled by scripts/00_download_inputs.sh)
export SR_ROOT="${SR_ROOT:-.}"
export SR_METADATA="${SR_METADATA:-inputs/metadata.csv}"
export SR_QC_TSV="${SR_QC_TSV:-inputs/SupplementaryTable5_run_level_qc.tsv}"
export SR_TABLE26="${SR_TABLE26:-inputs/SupplementaryTable26_lost_gene_ids.tsv}"
export SR_ARCHIVE_DIR="${SR_ARCHIVE_DIR:-inputs/archives}"
export SR_ANNOT_DIR="${SR_ANNOT_DIR:-inputs/phytozome}"   # downloaded manually, see README
