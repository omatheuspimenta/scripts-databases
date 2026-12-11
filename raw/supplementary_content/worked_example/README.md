# Worked example: leaf responses to water deficit across BioProjects

This folder reproduces Figure 6 and Supplementary Table 36 of the Sweet Recycler
manuscript from public data. One command runs every step:

```bash
bash run_all.sh
```

After the downloads (about 1 GB), the run takes about 5 minutes and less than 1 GB of memory.

## Requirements

- Linux or macOS with `bash`, `curl`, `md5sum` and `tar` (with xz support)
- Python 3.8 or later (standard library only)
- R 4.4 with limma, edgeR, data.table, ggplot2 and patchwork. The exact environment is in
  `environment.yml`:
  ```bash
  conda env create -f environment.yml -n sr_example && conda activate sr_example
  ```

## Reference annotation (manual step)

Phytozome requires a free account, so these files cannot be downloaded by the
script. Log in at https://phytozome-next.jgi.doe.gov, open genome 771
(*Saccharum officinarum* x *spontaneum* R570 v2.1), and place these files in
`inputs/phytozome/`:

- `SofficinarumxspontaneumR570_771_v2.1.annotation_info.txt`
- `SofficinarumxspontaneumR570_771_v2.1.defline.txt`
- `go_table_locus_name.txt`

## Inputs

`scripts/00_download_inputs.sh` downloads everything else into `inputs/`. The URLs
are set in `config.sh`.

| File | Content | Source |
|---|---|---|
| `metadata.csv` | Curated metadata, one row per run | Zenodo, doi:10.5281/zenodo.23672228 |
| `SupplementaryTable5_run_level_qc.tsv` | Run-level quality control (qc_pass, qc_flags) | Supplementary material |
| `SupplementaryTable26_lost_gene_ids.tsv` | Genes affected by reference divergence | Supplementary material |
| `archives/<RUN>.tar.xz` | Per-run expression archives for the 80 selected runs | Sweet Recycler static release |

Every archive is checked against `expected/archives.md5`. To use local copies, point
the variables in `config.sh` at them.

## Gene Ontology terms

`data/go_terms_2026-07-26.tsv` holds the GO term names and namespaces used in the
manuscript (GO release 2026-07-26; GO is distributed under CC BY 4.0). That release
is not in the GO release archive, so the table is shipped here. To use another
release, pass `--obo go-basic.obo` to step 1; enrichment results may then differ
slightly.

## Steps

| Step | Script | Output |
|---|---|---|
| 0 | `00_download_inputs.sh` | `inputs/` |
| 1 | `01_build_go_assets.py` | `out/gene2go.tsv`, `out/go_terms.tsv` |
| 2 | `02_select_samples.py` | `out/samples_final.tsv`, `out/design_audit.tsv` (basis of Supplementary Table 36) |
| 2b | `02b_selection_table.py` | `out/SupplementaryTable36A_selection_stages.tsv`, `out/SupplementaryTable36B_bioproject_decisions.tsv` |
| 3 | `03_build_matrix.sh` | `out/counts_lengthscaled.tsv.gz` (80 runs, length-scaled gene counts) |
| 4 | `04_within_study_de.R` | `out/de/` (limma-voom results per BioProject) |
| 5 | `05_core_sets.R` | `out/core_sets.tsv`, `out/go/` (core sets and GO enrichment) |
| 6 | `06_figure.R` | `out/Figure_worked_example.{pdf,png,svg}` (Figure 6) |

`run_all.sh` ends by checking the key outputs against `expected/outputs.md5`.

## Diagnostics (optional)

`scripts/diagnostics/` holds the checks behind the explanation of PRJNA811175 in the text. That PRJNA628529 runs are lane splits of five libraries is shown in Supplementary Table 36 (column lane_split_runs). To run
them, set `SR_RUN_DIAGNOSTICS=1`:

- `04b_811175_diagnostic.R`, `04c_pooling_dilution.R`, `04e_811175_why_zero.R`: why PRJNA811175 gives no differentially expressed genes under the pooled contrast
