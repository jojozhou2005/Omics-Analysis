# ATAC-seq pipeline (`pipeline/`)

This directory contains the **Sun Grid Engine (SGE/UGE) orchestrated ATAC-seq workflow**: download FASTQs, per-sample QC and alignment (steps 1–4), then condition-level merging, peak calling, and TOBIAS footprinting / differential binding (steps 5–10).

---

## Entry point

```bash
./pipeline/submit_pipeline.sh <BATCH_DIR> [SRR_LIST]
```

- **`BATCH_DIR`**: Working directory for a run (e.g. `batch/batch_20260405_124534`). Must exist and contain **`samples.tsv`** and **`study_pairs.tsv`**.
- **`SRR_LIST`**: Optional; one SRR accession per line (no header). Defaults to [`srr.list`](srr.list) next to the script if omitted.

Run this from the **repository root** (or any directory; relative `BATCH_DIR` is resolved to an absolute path).

---

## High-level architecture

The orchestrator submits **multiple jobs** linked with **`-hold_jid`**: each downstream job (or job array) starts only after the preceding job (or **all tasks of a preceding array**) completes successfully. Stage 3 further splits steps 5–10 so independent units (conditions, study×condition pairs, etc.) run as **parallel array tasks** where possible.

```mermaid
flowchart TB
    subgraph S1 [Stage 1 - Download]
        D1[Array task 1..N_SRR]
        D1 --> DF[download_fastq.sh per SRR]
    end
    subgraph S2 [Stage 2 - Per sample]
        A1[Array task 1..N_samples]
        A1 --> S14[run_pipeline_steps1_4_array.sh]
        S14 --> Q[FastQC raw]
        Q --> FP[fastp]
        FP --> QC[FastQC clean]
        QC --> BT[bowtie2 to sorted BAM]
    end
    subgraph S3 [Stage 3 - DAG steps 5 to 10]
        P5[Step 5 array: merge BAMs per condition]
        P6[Step 6 array: MACS2 per condition]
        P7[Step 7 single: union peaks plus 7b study peaks]
        P8[Step 8 array: TOBIAS ATACorrect]
        P9[Step 9 array: FootprintScores]
        P10[Step 10 array: BINDetect paired studies]
        P5 --> P6 --> P7 --> P8 --> P9 --> P10
    end
    D1 -.->|hold after Stage 1| A1
    BT --> P5
```

**Dependency chain in plain terms:**

| Order | Name | Scheduler shape | What it does |
|------|------|-----------------|--------------|
| 1 | Stage 1 | Array `1..N_download` | Prefetch / dump FASTQs for each SRR |
| 2 | Stage 2 | Array `1..N_sample` (holds on Stage 1) | Steps 1–4 per sample row in `samples.tsv` |
| 3 | Step 5 | Array `1..N_condition` (holds on Stage 2) | `samtools merge` replicates per **condition** |
| 4 | Step 6 | Array `1..N_condition` (holds on Step 5) | `macs2 callpeak` per **condition** |
| 5 | Step 7 | **Single** job (holds on Step 6) | Union peaks + per-study merged peaks (7b) |
| 6 | Step 8 | Array `1..N_study_cond` (holds on Step 7) | `TOBIAS ATACorrect` per **(study, condition)** |
| 7 | Step 9 | Array `1..N_study_cond` (holds on Step 8) | `TOBIAS FootprintScores` per **(study, condition)** |
| 8 | Step 10 | Array `1..N_paired_studies` (holds on Step 9), **optional** | `TOBIAS BINDetect` for rows with two conditions |

If no row in `study_pairs.tsv` has a second condition, **Step 10 is not submitted** (nothing to compare).

---

## Stage 3 detail (parallelism and metadata)

Stage 3 is not one monolithic job. **`submit_pipeline.sh`** writes **task tables** under:

`<BATCH_DIR>/logs/stage3_dag/`

| File | Purpose |
|------|---------|
| `conditions.list` | Unique **condition** names (column 2 of `samples.tsv`), sorted; one line per Step 5/6 array task index |
| `study_cond_tasks.tsv` | Two columns: `study_id`, `condition`; expanded from **`study_pairs.tsv`** (each non-empty condition_1 / condition_2 becomes a row) — indexes Step 8 and Step 9 |
| `bindetect_studies.tsv` | Rows with **three** columns where **condition_2** is set; indexes Step 10 |

Array scripts map **`SGE_TASK_ID`** (1-based) to a line in the appropriate file. **Concurrency** within an array is capped with **`-tc`** (e.g. Step 5–6 share `STEP56_TC`; Step 8–9 share `STEP89_TC`) to limit simultaneous tasks on the cluster and shared storage.

Shared step logic lives in [`stage3_steps_lib.sh`](stage3_steps_lib.sh). The full single-job driver [`run_pipeline.sh`](run_pipeline.sh) **sources** the same library so manual runs stay consistent with the array jobs.

```mermaid
flowchart LR
    subgraph meta [logs/stage3_dag]
        CL[conditions.list]
        SCT[study_cond_tasks.tsv]
        BD[bindetect_studies.tsv]
    end
    subgraph jobs [SGE jobs]
        J5[Step 5 array]
        J6[Step 6 array]
        J7[Step 7 single]
        J8[Step 8 array]
        J9[Step 9 array]
        J10[Step 10 array]
    end
    CL --> J5
    CL --> J6
    J5 --> J6 --> J7
    SCT --> J8
    SCT --> J9
    BD --> J10
    J7 --> J8 --> J9 --> J10
```

---

## Input files (under `BATCH_DIR`)

### `samples.tsv`

Tab-separated; header row expected. Columns used by the pipeline include **sample id**, **condition**, **replicate** (see existing batches for examples). Stage 2 uses one **data row** per array task; Step 5 groups samples by **condition** to merge BAMs.

### `study_pairs.tsv`

Tab-separated; typically includes a header such as `study_id`, `condition_1`, `condition_2`. Defines how studies map to one or two conditions for peak merging (7b), TOBIAS (8–9), and BINDetect (10). Required at **submit** time so Stage 3 task tables can be generated.

---

## Outputs (typical layout under `BATCH_DIR`)

- **`samples/<id>/fastq/`** — downloaded or linked FASTQs (Stage 1).
- **`clean_fastq/`, `qc/`** — fastp and FastQC outputs (Stage 2).
- **`bam/`** — per-sample sorted BAMs; **`bam/merged/<condition>.merged.bam`** after Step 5.
- **`peaks/by_condition/<condition>/`** — MACS2 (Step 6); **`peaks/union/`**, **`peaks/by_study/<study>/`** after Step 7.
- **`tobias/by_study/<study>/`** — `ATACorrect/`, `FootprintScores/`, `BINDetect/` (Steps 8–10).

Logs and generated wrappers are under **`logs/`** (e.g. `stage1_download/`, `stage2_steps1_4/`, `stage3_step*_.../`).

---

## Batch working directories (`batch/`)

Each pipeline run uses a **dedicated folder** as `BATCH_DIR` (for example `batch/batch_20260405_124534`). That directory holds **`samples.tsv`** and **`study_pairs.tsv`** before submit, and accumulates FASTQs, QC, BAMs, peaks, and TOBIAS outputs as jobs finish.

- **Convention and required inputs** for any batch: see [`batch/README.md`](../batch/README.md).
- **Example run (oxLDL, 6 SRRs, two conditions, BINDetect)**: [`batch/batch_20260405_124534/README.md`](../batch/batch_20260405_124534/README.md).

---

## Scripts reference

| Script | Role |
|--------|------|
| [`submit_pipeline.sh`](submit_pipeline.sh) | Main orchestrator: validates inputs, writes DAG metadata, submits Stage 1 → 2 → Stage 3 steps with `-hold_jid` |
| [`download_fastq.sh`](download_fastq.sh) | Stage 1: prefetch / fasterq-dump / compression per SRR |
| [`run_pipeline_steps1_4_array.sh`](run_pipeline_steps1_4_array.sh) | Stage 2: steps 1–4 for one sample (array task) |
| [`run_pipeline_step5_merge_array.sh`](run_pipeline_step5_merge_array.sh) | Step 5: merge for one condition |
| [`run_pipeline_step6_macs_array.sh`](run_pipeline_step6_macs_array.sh) | Step 6: MACS2 for one condition |
| [`run_pipeline_step7_peaks.sh`](run_pipeline_step7_peaks.sh) | Step 7: union + study-level peaks |
| [`run_pipeline_step8_atacorrect_array.sh`](run_pipeline_step8_atacorrect_array.sh) | Step 8: ATACorrect for one (study, condition) |
| [`run_pipeline_step9_footprint_array.sh`](run_pipeline_step9_footprint_array.sh) | Step 9: FootprintScores for one (study, condition) |
| [`run_pipeline_step10_bindetect_array.sh`](run_pipeline_step10_bindetect_array.sh) | Step 10: BINDetect for one paired study |
| [`run_pipeline.sh`](run_pipeline.sh) | Monolithic driver for steps 1–10 (or from `START_STEP`); uses `stage3_steps_lib.sh` for steps 5–10 |
| [`stage3_steps_lib.sh`](stage3_steps_lib.sh) | Shared bash functions for steps 5–10 |

---

## Manual / debugging runs

You can still **`qsub`** or run locally:

- **Per-sample steps 1–4**: [`run_pipeline_steps1_4_array.sh`](run_pipeline_steps1_4_array.sh) with `-t 1-N` and `BATCH_DIR` set.
- **Full or partial pipeline**: [`run_pipeline.sh`](run_pipeline.sh) with `BATCH_DIR` and optional `START_STEP` (e.g. start at step 5 after BAMs exist).

The orchestrated path is recommended for production: **better Stage 3 parallelism** and resource usage than a single long job running all of steps 5–10 sequentially.

---

## Environment and scheduler notes

- Jobs assume **SGE/UGE**-style **`qsub`**, **`#\$` directives**, **`-hold_jid`**, array **`-t`**, and **`-tc`** where used.
- **Conda** (TOBIAS) and **environment modules** (`samtools`, `bowtie2`, `macs2`, `bedtools`, etc.) are loaded inside the job scripts as configured for your cluster.
- Reference paths for hg38 FASTA, blacklist, and motifs default under **`../fixed_pipeline/refs/hg38/`** relative to this `pipeline/` directory unless overridden by environment variables (`GENOME_FA`, `BLACKLIST`, `MOTIF`) in the submission environment.
- **`hold_jid` on an array job id**: on many sites, the held job starts only after **all** array tasks finish; verify on your grid if behavior differs.

---

## Monitoring

After submission, use your scheduler’s user commands (e.g. `qstat`) and **`tail -f`** on the log files under `BATCH_DIR/logs/`. The script prints job ids and suggested log paths at submit time.
