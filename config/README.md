# Configuration and curated inputs

This directory contains small, human-maintained inputs rather than generated results.

- [`curation/manuscript_repressor_curation.tsv`](curation/manuscript_repressor_curation.tsv): TFs defined by the manuscript.
- [`curation/repressor_tf_curation.tsv`](curation/repressor_tf_curation.tsv): broader literature-curated inflammation-restraining TF set.

Generated tables should go to `deliverables/`, not here.

## `microglia_comparisons.tsv`

One row per ATAC contrast (treatment vs its own control, always within one study). Read through
`scripts/microglia_config.py::load_comparisons`, which refuses rows without an age.

| column | meaning |
|---|---|
| `comparison_id`, `species`, `genome`, `study`, `batch_dir`, `bindetect_dir` | identity and pipeline paths |
| `category` | inflammation / stroke / disease / genetic / accelerated_aging. GSE278447 Sgsh KO is `genetic`, not `disease`, since 2026-12-03 (PI: not a disease model until the literature supports that label) |
| `control`, `treatment` | sample-sheet conditions; `A+B` pools conditions |
| `n_control`, `n_treatment`, `design`, `cre_level`, `share_group`, `note` | replicates and grouping |
| `age`, `age_note`, `age_source` | age at injection / sampling and where it was found |
| `control_group` | what the control is (added 2026-12-03) |
| `exposure` | dose, route, schedule and time to harvest, or the genetic model; single injections harvested 2-18 h later are **acute**, never "chronic" (added 2026-12-03) |
| `cell_population` | tissue/region, sorting gate, sex where known (added 2026-12-03) |
| `dataset_folder` | output folder under `deliverables/microglia_repressor_loss_CREs/` |

QC status and matched RNA-seq are joined from `qc/qc_comparisons_<species>.tsv` and
`microglia_rnaseq_comparisons.tsv` into `summary_<species>/study_table_<species>.tsv` by
`scripts/global_cre_differential.py`.
