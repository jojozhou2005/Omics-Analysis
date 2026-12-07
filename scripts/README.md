# Project analysis scripts

These are downstream project utilities, separate from the production pipeline in
[`../pipeline/`](../pipeline/).

Key entry points:

- `run_revised_plots.sh`: regenerate inflammation-repressor figures and tables.
- `analyze_shared_inflammatory_tf_cre.py`: cross-cell-type inflammatory TF-CRE analysis.
- `binarize_sig_tf_cre_matrices.py`: produce significant TF-CRE binary matrices.

Run launchers from any directory; `run_revised_plots.sh` resolves the project root from
its own location. Generated outputs belong under `../deliverables/`.
