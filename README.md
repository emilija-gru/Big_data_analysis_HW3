# HW3 — Multi-Omics Analysis of ESCC (hg19)

Integration of RNA-seq expression, WGBS DNA methylation, and ENCODE
histone ChIP-seq (H3K27ac, H3K27me3) for esophageal squamous cell
carcinoma (ESCC) vs normal esophageal tissue.

## Data description
Input data (not included in this repo, see `.gitignore`):
- RNA-seq: VST counts + DEG table (DESeq2)
- DMRs (filtered: L>=5, width>=100bp, |value|>0.1)
- CpG methylation for 4 samples (2 normal, 2 tumor)
- H3K27ac signal/peaks (ENCODE ENCSR645SYH, normal esophagus)
- H3K27me3 signal/peaks (ENCODE, normal esophagus)
- CGI coordinates (UCSC)

## Software / packages
- R: GenomicRanges, rtracklayer, EnrichedHeatmap, circlize,
  TxDb.Hsapiens.UCSC.hg19.knownGene, org.Hs.eg.db, data.table
- IGV Desktop (hg19)
- bash / awk / samtools

## Repository structure
- `code/` — analysis scripts (data inspection, IGV locus selection, EnrichedHeatmap)
- `plots/` — output figures
- `inspection_output.txt` — data inspection log

## How to reproduce
1. Place input files in `data/` (see Data description).
2. Run `code/HW3_process.sh` for data preprocessing.
3. Run `code/HW3_R_data_inspection.R` for inspection + QC plots.
4. Run `code/HW3_R_IGV_and_EnrichedHeatmap.R` for locus selection and the EnrichedHeatmap figure.
