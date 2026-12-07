# RNA-seq (nf-core/rnaseq) for the microglia project

Bulk RNA-seq companions of the ATAC datasets, processed with nf-core/rnaseq 3.27.0 on the SCC (SGE + Singularity).
Gene counts feed `scripts/run_rnaseq_deseq2.sh` → `deliverables/microglia_repressor_loss_CREs/<dataset>/rna_expression/`,
and `scripts/compare_rna_atac.py` pairs them with the ATAC (`<dataset>/rna_vs_atac/`).

## Series (status 2026-11-08)

| RNA series | Paired ATAC | Samples used | Layout | Status |
|---|---|---|---|---|
| GSE220042 | GSE220041 HDAC3 × stroke | 12 | PE, unstranded | done |
| GSE227606 | GSE227605 Ercc1 | 16 | PE (pre-trimmed) | done |
| GSE122766 | GSE122768 LPS, host microglia (CD45.2) | 8 | SE | done |
| GSE278449 | GSE278447 Sgsh KO 4 mo | 4 | SE | done |
| GSE231403 | GSE231401 IRF8 KO 3 mo; GSE266421 5xFAD (9 mo) | 14 | PE | done |
| GSE266422 | GSE266421 IRF8 KO P9/P14 | 12 | PE | done |
| GSE201813 | GSE201815 LPS (CON, MIA offspring) | 20 (40 runs) | PE | running (resumed) |
| GSE208386 | GSE208346 LPS 3/14/24 mo | 23 | PE (21 runs re-paired) | running (resumed) |
| GSE175578 | none (repressor RNA check) | 24 (60 runs) | SE; two experiments, never model together | done |
| GSE271535 | GSE270935 repeated LPS (ATAC not processed) | 29 | PE (pre-trimmed) | done |

Only the GSMs a comparison needs were downloaded (`scripts/fetch_geo_rnaseq_metadata.py <GSE> '<title regex>'`).
Raw FASTQs of finished series were deleted on 2026-11-08 to stay under the group quota; re-download with the scripts below.

## Layout

```
conf/scc_sge.config            SGE profile (-P cepinet, omp, mem_per_core 4/8/16/32G, avx2, TMPDIR fix)
scripts/
  fetch_geo_rnaseq_metadata.py GEO titles (filtered by regex) + SRA runinfo -> runinfo/
  build_rnaseq_samplesheet.py  runs <GSE> -> runinfo/runs_<GSE>.tsv ; sheet <GSE> -> samplesheets/<GSE>_samplesheet.csv
  download_rnaseq_fastq.qsub   prefetch + fasterq-dump --split-3, one SRR per array task
  split_unlinked_pairs.qsub    re-pair runs loaded as unlinked reads (all R1 then all R2 in one file)
  run_nfcore_rnaseq.qsub       Nextflow head for one series (qsub -v GSE=...[,RESUME=1]); reuses refs/ indices
refs/                          GENCODE vM25 GTF + STAR/Salmon indices built on the ATAC mm10.fa
runinfo/ samplesheets/         metadata and the exact nf-core inputs
runs/<GSE>/results/            nf-core outputs; star_salmon/salmon.merged.gene_counts.tsv is the DESeq2 input
logs/                          download/, nfcore_heads/, split_pairs/, launchers/
```

## Gotchas

- Nextflow >= 25.10.4 needed (`module load nextflow/26.04.6`); parameters go through `runs/<GSE>/params.json`
  because Nextflow 26 passes bare boolean flags as strings.
- SRA layout labels can be wrong. Check `spots_with_mates` in runinfo: GSE271535 is labelled SINGLE but paired;
  GSE208386 is labelled PAIRED but 21 runs had `spots_with_mates = 0` (one file = all R1 then all R2, verified by
  alignment) and were split with `split_unlinked_pairs.qsub`.
- `--split-files` desynchronises mates in pre-trimmed uploads; always `--split-3`.
- Delete `runs/<GSE>/work` after a successful run (hundreds of GB for 20+ samples).
- qdel of a head job can leave nf-* tasks; match them by `qstat -j <id>` cwd `runs/<GSE>` and qdel.
