# Inflammation-restraining TF footprinting: first-pass scope

## Scope

The first pass covers macrophage, microglia, and endothelial-cell BINDetect comparisons. It writes vector PDF volcano plots under `deliverables/figures_repressor_highlight_first_pass/plots` and TSV results under `deliverables/figures_repressor_highlight_first_pass/tables`; original pipeline plots are not changed. Direct IFN, TNF/TNF-alpha, IL-6, and IL-1beta/TGF-beta experiments are separated into `plots/inflammation_focused`; all differentiation, genetic, metabolic, and drug-only contexts are placed in `plots/other_contexts`.

Plot filenames use `<cell-type>_<accession>__EXPERIMENT-<experimental-group>__vs__CONTROL_OR_REFERENCE-<control-or-reference>`. The experimental group is the first BINDetect mean-score column and the control/reference is the second; therefore, this order also matches the sign of the differential binding score on the x-axis.

Each PDF includes a compact abbreviation key below the plotting area. The key is tailored to labels present in that comparison (for example, IFN-beta, TNF, HIT1/HIT2, EGM-2, iBET, PBS, DMSO, KO, WT, iMG, and hiPSC) rather than repeating an exhaustive glossary. In the endothelial cytokine-memory study, HIT1 means the first/single cytokine exposure and HIT2 means the second/repeated exposure; EGM-2 is Endothelial Cell Growth Medium-2.

Purple points and labels denote putative inflammatory repressors explicitly discussed or analyzed in the reference manuscript (`paper/Cepinet_manuscript.pdf`): EHF, VEZF1, ZBED2, ZBED4, ZBTB14, PATZ1, KLF15, ZBTB7B, ZBTB7C, NFKB2, and ZBTB33. Gold points and labels denote the broader literature-curated set of direct inflammatory repressors and inflammation-restraining, homeostatic, or pro-resolution TFs.

A TF is called differential using the manuscript's Methods definition. The script uses the `*_highlighted` flag written by TOBIAS BINDetect, which represents the union of TFs in the top 5% of −log10(p-value) or the top 5% differential binding-score tails. The old fixed `p < 0.05` and `|change| > 0.1` rule is used only as a fallback when the BINDetect flag is absent.

`UP` and `DOWN` refer to the sign of the BINDetect change shown on each plot's x-axis (first displayed condition versus second displayed condition), not necessarily the left-to-right condition order encoded in the output-directory name.

## Interpretation

Differential footprinting estimates altered occupancy of a motif model. It does **not** by itself establish TF expression, distinguish every member of a motif-sharing family, or prove that the TF acts repressively in that comparison. Treat highlighted TFs as prioritized mechanistic candidates and validate them with RNA/protein measurements, locus-level footprints, perturbation, and target-gene direction.

Compound motif names (for example `NR4A2::RXRA`) are highlighted when a curated component is represented. Multiple JASPAR models for one TF are all retained as points, but only the most significant model receives a text label.

The aggregate motif table preserves every significant motif model. The comparison and recurrence summary tables collapse redundant motif models to the most significant model for each curated TF in each comparison.

## Literature curation

The manuscript-defined set and broader literature curation are recorded in
`../config/curation/manuscript_repressor_curation.tsv` and
`../config/curation/repressor_tf_curation.tsv`, respectively. Key broader evidence includes:

- ATF3 negative feedback across macrophage TLR responses: https://pmc.ncbi.nlm.nih.gov/articles/PMC6043823/
- BCL6/corepressor repression of macrophage inflammatory genes: https://pmc.ncbi.nlm.nih.gov/articles/PMC3367511/
- HES1 suppression of macrophage inflammatory transcription: https://pmc.ncbi.nlm.nih.gov/articles/PMC4955730/
- NURR1/NR4A2-CoREST transrepression in microglia: https://pmc.ncbi.nlm.nih.gov/articles/PMC2754279/
- MEF2C restraint of microglial inflammatory responses: https://pmc.ncbi.nlm.nih.gov/articles/PMC5620041/
- KLF2 control of endothelial pro-inflammatory activation: https://pmc.ncbi.nlm.nih.gov/articles/PMC2211816/
- SOX13 repression of endothelial chemokine expression: https://pmc.ncbi.nlm.nih.gov/articles/PMC9561411/
- PPAR-gamma in active resolution of inflammation: https://pmc.ncbi.nlm.nih.gov/articles/PMC4680113/

## Reproduction

Run `bash projects/inflammation/scripts/run_revised_plots.sh`. Set `INSTALL_DEPS=1` only if the plotting virtual environment needs to be created or repaired.
