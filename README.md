# Inflammation ATAC-seq / TOBIAS project

> **This Git repository** holds the code, configuration and docs only: `scripts/` (downstream analyses:
> QC, DESeq2, all-CRE differential, motif/footprint/RNA integration, figures, deliverable READMEs),
> `config/` (comparison tables, QC exclusion list, GEO screens), `rnaseq/` (nf-core/rnaseq launch scripts,
> SCC config, samplesheets), `pipeline/` (older SGE ATAC pipeline snapshot), `tobias_postprocess/` (TF-by-CRE matrix code) and `docs/`.
> Data (`batch/`, `deliverables/`, references, FASTQ/BAM) stay on BU SCC and are not tracked (see `.gitignore`).
> The current ATAC pipeline is the separate myelin pipeline repo (`github.com/Thresh514/myelin-pipeline-script`).
> SGE job e-mail: scripts send mail to the submitting user, or to `$NOTIFY_EMAIL` if exported.

Canonical project root: `/projectnb/cepinet/users/joeisgod/projects/inflammation`  
Compatibility symlink used by older jobs: `/projectnb/cepinet/users/joeisgod/ATAC_pipeline`

## Start here

| Goal | Location |
|---|---|
| Browse final outputs | [`deliverables/`](deliverables/) |
| Open readable cross-study 500-bp matrices | [`deliverables_readable_500bp_matrices/`](deliverables_readable_500bp_matrices/) |
| Inspect or resume a pipeline run | [`batch/`](batch/) |
| Run the ATAC/TOBIAS workflow | [`pipeline/`](pipeline/) |
| Run downstream analyses and plotting | [`scripts/`](scripts/) |
| Read analysis notes | [`docs/`](docs/) |
| Inspect curated TF lists | [`config/curation/`](config/curation/) |

The direct shortcut [`Microglia_GSE206479_IFN_beta`](Microglia_GSE206479_IFN_beta)
points to its deliverable without duplicating the 1.4-GB study folder.

## Directory map

| Directory | Contents | Editing guidance |
|---|---|---|
| `batch/` | Large per-study workspaces: FASTQ, BAM, peaks, TOBIAS and job logs | Working data; do not rename while jobs are active |
| `deliverables/` | Curated inflammation-specific result packages only | Preferred source for analysis/sharing |
| `archive/deliverables_legacy_2026-09-27/` | Intermediate TOBIAS exports and superseded figures | Preserved for regeneration and audit |
| `deliverables_readable_500bp_matrices/` | Clean merged matrices intended for downstream reading | Derived outputs |
| `Summary/` | Project-level QC dashboards and metadata summaries | Derived summaries |
| `pipeline/` | Current SGE pipeline snapshot | Executable code |
| `fixed_pipeline/` | hg38 references and fixed pipeline resources | Treat references as immutable |
| `tobias_postprocess/` | TOBIAS TF-by-CRE postprocessing implementation | Executable code; some legacy paths remain |
| `scripts/` | Project-specific analyses and launchers | Executable code |
| `config/` | Curated, human-maintained inputs | Version carefully |
| `docs/` | Scientific scope and analysis documentation | Documentation |
| `logs/` | Project-level logs not tied to one batch | Diagnostic output |
| `preserved_batch_inputs/` | Archived input metadata | Preserve unchanged |
| `paper/` | Manuscript/reference material | Reference only |

## Current microglia focus

- **GSE206479 IFN-beta:** completed BINDetect TF-level deliverable; no 500-bp matrix yet.
- **GSE309354 IFN-gamma:** FootprintScores repair job `7671331`, followed by dependent
  BINDetect job `7671333`, submitted 2026-09-21.
- HIV, xenotransplantation, APOE, differentiation and MEF2C studies are indexed in
  [`archive/deliverables_legacy_2026-09-27/intermediate_tobias/microglia_tobias_matrices/README.md`](archive/deliverables_legacy_2026-09-27/intermediate_tobias/microglia_tobias_matrices/README.md).

## Conventions

- `samples.tsv` maps runs to biological conditions and replicates.
- `study_pairs.tsv` defines control/case comparisons.
- `bindetect_results.txt` and `.xlsx` are the main TF-level results.
- `500bp_matrices/` contains TF-by-CRE matrices when postprocessing completed.
- Job-specific logs belong inside each batch under `logs/`; only cross-project logs belong in top-level `logs/`.

Large datasets were deliberately left in place during the 2026-09-21 cleanup so existing
absolute paths, compatibility links and active scheduler jobs remain valid.

## BAM/FASTQ storage cleanup and one-action recovery (2026-10-21)

The cleanup deliberately excludes the entire `batch/Microglia/human/` tree.
Immediately before deletion, that protected tree contained 322 BAM/BAI files
(794.984 GiB) and 72 FASTQ files (605.540 GiB); these files must remain intact.

The deletion scope is:

- BAM and BAI files under `batch/Microglia/mus_musculus/`;
- BAM, BAI and FASTQ files under all non-Microglia cell types;
- no human microglia files, peaks, TOBIAS outputs, metadata, run lists, scripts,
  job logs or QC files.

The pre-deletion inventory selected 653 files totaling approximately 1.05 TiB
(1,073.3 GiB):

| Scope | BAM/BAI | FASTQ | Approximate size |
|---|---:|---:|---:|
| Mouse microglia | 322 | 0 | 343.2 GiB |
| Other cell types | 242 | 89 | 730.1 GiB |

Only five non-Microglia workspaces still contained matching data at cleanup
time: Cd4_T GSE173607, GSE229928 and GSE333876; NPC GSE111353; and Neuron
GSE196854. Other non-Microglia BAM/FASTQ had already been removed earlier.

Use the recovery launcher to check or restore the exact affected studies:

```bash
cd /projectnb/cepinet/users/joeisgod/projects/inflammation

# Read-only report of missing BAM/BAI/FASTQ:
bash scripts/restore_deleted_bam_fastq.sh --check

# One action: submit download -> alignment/BAM -> merged-BAM dependencies:
bash scripts/restore_deleted_bam_fastq.sh --submit
```

The submit command covers eight mouse microglia studies and the five affected
non-Microglia studies. It uses the preserved `srr.list`, `samples.tsv`,
`logs/stage3_dag/conditions.list`, hg38/mm10 indexes and current pipeline
scripts. It also recreates the two special pooled-genotype GSE278447 merged
BAMs. Recovery follows the pre-deletion state per study: mouse and BAM-only Cd4
FASTQ is temporary, GSE229928 is download-only, and NPC GSE111353 plus Neuron
GSE196854 retain both raw/clean FASTQ and rebuilt BAM. Each invocation writes a
timestamped job manifest under `logs/restore_bam_fastq_*.tsv`.

Before restoration, ensure at least 1.1 TiB of free project space is available.
