# H. pylori pan-GWAS reproducibility files

This repository contains non-identifying derived files and scripts used for the
H. pylori pan-genome and pan-GWAS analyses comparing corpus-derived isolates
with non-corpus gastric isolates.

Raw sequencing reads are not included in this repository. The SRA run and
sample accession files are provided under `data/sra/` so the reads can be
retrieved from public archives.

## Contents

- `data/metadata_supplement*.tsv`: isolate metadata and anatomical site labels.
- `data/phenotypes.tsv`: binary corpus phenotype used by Pyseer.
- `data/sra/`: SRA/SRX accession lists, sample FASTQ mapping, and isolate
  rename map.
- `data/pangenome/gene_presence_absence.csv`: Roary gene presence/absence table.
- `data/pangenome/pan_genome_category_counts.tsv`: pan-genome category counts
  recalculated from the Roary table.
- `data/gwas/pyseer_results.tsv`: Pyseer result table.
- `data/gwas/pyseer_LMM_lrt_BH_all_valid.tsv`: BH correction across all valid
  LMM `lrt-pvalue` tests.
- `data/gwas/pyseer_LMM_lrt_BH_unflagged_primary.tsv`: BH correction after
  excluding Pyseer rows with diagnostic warnings.
- `data/gwas/Table2_top15_LMM_lrt_unflagged.tsv`: top 15 unflagged LMM hits.
- `data/qc/`: final fastp/MultiQC summary outputs for the 41 newly sequenced
  Iraqi isolates.
- `figures/figure4_lmm_unflagged.png`: corrected Figure 4 using LMM p-values
  and an unflagged LMM QQ diagnostic.
- `scripts/`: small scripts to recalculate the FDR counts, QQ inflation value,
  pan-genome category counts, QC summary, and Figure 4.

## Key reproducibility checks

From `data/gwas/pyseer_results.tsv`:

- Total tested gene-cluster rows: 3,259.
- Pyseer diagnostic-note classes: 2,654 `bad-chisq`, 48
  `matrix-inversion-error`, and 557 unflagged rows.
- BH correction on all valid LMM `lrt-pvalue` rows gives 151 FDR-significant
  rows at q <= 0.05.
- BH correction after excluding flagged rows gives 70 unflagged
  FDR-significant rows at q <= 0.05.
- LambdaGC for the unflagged LMM `lrt-pvalue` QQ diagnostic is approximately
  1.70.

## Re-run examples

```bash
python3 scripts/recalculate_gwas_fdr.py
python3 scripts/audit_pan_counts.py
python3 scripts/summarize_fastp_qc.py
python3 scripts/make_figure4_lmm_unflagged.py
```

The scripts assume they are run from the repository root.

## Files intentionally excluded

The repository excludes raw FASTQ files, large ZIP archives, operating-system
artifacts, empty intermediate files, and older conflicting q-value tables. In
particular, the stale `Table2_top15_clusters_with_q.tsv`,
`gwas_significant_fdr05.tsv`, and `supplementary/pyseer_results_with_q.tsv`
outputs are not used for the final LMM interpretation.
