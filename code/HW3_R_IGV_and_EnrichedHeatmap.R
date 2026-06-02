
setwd("~/HW3")
library(data.table)
library(GenomicRanges)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(org.Hs.eg.db)


#########################
########## IGV ##########
#########################

dmr <- fread("data/dmr.bed", header = TRUE)
setnames(dmr, c("chr", "start", "end", "L", "value"))

dmr_filt <- dmr[L >= 5 & (end - start) >= 100 & abs(value) > 0.1]

dmr_bed <- data.frame(
  chrom = dmr_filt$chr,
  start = dmr_filt$start,
  end = dmr_filt$end,
  name = ifelse(dmr_filt$value > 0, "hyper", "hypo"),
  score = round(abs(dmr_filt$value) * 1000),
  strand = ".",
  thickStart = dmr_filt$start,
  thickEnd = dmr_filt$end,
  itemRgb = ifelse(dmr_filt$value > 0, "255,0,0", "0,0,255")
)

out_file <- "data/dmr_colored.bed"
writeLines('track name="DMRs" itemRgb="On"', out_file)
fwrite(dmr_bed, out_file, sep = "\t", col.names = FALSE, append = TRUE)

cat("Saved", nrow(dmr_bed), "DMRs\n")
cat("Hyper (red):", sum(dmr_filt$value > 0), "\n")
cat("Hypo (blue):", sum(dmr_filt$value < 0), "\n")


# === 1. Įkrauti hyper DMRs ===

hyper <- dmr_filt[value > 0.1]  # hyper tumor
cat("Hyper DMRs:", nrow(hyper), "\n")

hyper_gr <- GRanges(hyper$chr, IRanges(hyper$start, hyper$end), value = hyper$value)


# === 2. Įkrauti H3K27ac peaks ===
ac <- fread("data/ENCFF646OKL_ac_peaks.bed.gz", header = FALSE)
# BED6+4: chr, start, end, name, score, strand, signalValue, pValue, qValue, peak
ac_gr <- GRanges(ac$V1, IRanges(ac$V2, ac$V3), signal = ac$V7)
cat("H3K27ac peaks:", length(ac_gr), "\n")


# === 3. Rasti hyper DMR, kurie persidengia su H3K27ac peak ===
ov <- findOverlaps(hyper_gr, ac_gr)
hyper_at_ac <- hyper_gr[unique(queryHits(ov))]
cat("Hyper DMRs overlapping H3K27ac peaks:", length(hyper_at_ac), "\n")

# Parodyti pirmus kelis
head(as.data.frame(hyper_at_ac))


txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene


# === 4. DEG įkrovimas ===
deg <- fread("data/DEG_All_Genes.csv")  # ENTREZID,baseMean,log2FoldChange,...,Regulation
deg[, ENTREZID := as.character(ENTREZID)]


# === 5. Genų TSS (promotoriai) su ENTREZID ===
genes_gr <- genes(txdb)                       # vardai = ENTREZID
tss_gr <- promoters(genes_gr, upstream = 0, downstream = 1)  # tik TSS taškas


# === 6. Kiekvienam hyper∩ac regionui — artimiausias TSS ===
nr <- distanceToNearest(hyper_at_ac, tss_gr)
res <- as.data.frame(hyper_at_ac[queryHits(nr)])
res$ENTREZID <- names(tss_gr)[subjectHits(nr)]
res$dist_to_tss <- mcols(nr)$distance


# === 7. Sujungti su DEG ===
res <- merge(res, deg, by = "ENTREZID")


# === 8. LOKUSAS 1: hyper DMR + ac peak + downregulated, arti TSS ===
locus1 <- subset(res, Regulation == "Down" & padj < 0.01 & dist_to_tss < 5000)
locus1 <- locus1[order(locus1$padj), ]
cat("Lokusas 1 kandidatai (hyper + DOWN):", nrow(locus1), "\n")
head(locus1[, c("ENTREZID","seqnames","start","end","value",
                "dist_to_tss","log2FoldChange","padj","Regulation")], 10)

# randu geno simbolį
mapIds(org.Hs.eg.db, "7021", "SYMBOL", "ENTREZID")


# === 9. LOKUSAS 2: hyper DMR + ac peak + UPREGULATED, arti TSS ===
#         (netikėtas pattern: metilintas promotorius, bet genas vis tiek aktyvus)
locus2 <- subset(res, Regulation == "Up" & padj < 0.01 & dist_to_tss < 5000)
locus2 <- locus2[order(locus2$padj), ]
cat("Lokusas 2 kandidatai (hyper + UP):", nrow(locus2), "\n")
head(locus2[, c("ENTREZID","seqnames","start","end","value",
                "dist_to_tss","log2FoldChange","padj","Regulation")], 10)


# randu geno simbolį
mapIds(org.Hs.eg.db, "6678", "SYMBOL", "ENTREZID")

g2 <- genes(txdb)["6678"]
g2   # SPARC koordinatės ir grandinė

# visi genai, persidengiantys su regionu
# IGV apačioje matosi dar CLMAT3. Greičiausiai tai gretimas genas, patenkantis į regiono kraštą.
# Pažiūrėkim, kas tiksliai yra šalia ir kuriam genui DMR realiai priklauso:
nb <- subsetByOverlaps(genes(txdb),
        GRanges("chr5", IRanges(151058000, 151072000)))
mapIds(org.Hs.eg.db, names(nb), "SYMBOL", "ENTREZID")
# CLMAT3 yra „neoficialus užrašas" — IGV Refseq jį rodo, bet tavo anotacijos (TxDb knownGene) jo kaip atskiro single-strand geno neturi, tad jis iškrito.


######################################
########## Enriched heatmap ##########
######################################

library(EnrichedHeatmap)
library(rtracklayer)
library(circlize)
library(data.table)
library(GenomicRanges)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(org.Hs.eg.db)
txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene

# ===== 0. ĮVADINIAI DUOMENYS =====
deg <- fread("data/DEG_All_Genes.csv")
deg[, ENTREZID := as.character(ENTREZID)]
ac    <- fread("data/ENCFF646OKL_ac_peaks.bed.gz", header = FALSE)
ac_gr <- GRanges(ac$V1, IRanges(ac$V2, ac$V3), signal = ac$V7)

# ===== 1. DEG FILTRAS: |log2FC| >= log2(3) IR padj < 0.01 =====
deg_sig <- deg[abs(log2FoldChange) >= log2(3) & padj < 0.01]
deg_sig[, ENTREZID := as.character(ENTREZID)]
cat("DEGs:", nrow(deg_sig), "| UP:", deg_sig[log2FoldChange>0,.N],
    "DOWN:", deg_sig[log2FoldChange<0,.N], "\n")

# ===== 2. DEG GENŲ KOORDINATĖS (centras = geno body) =====
genes_gr <- genes(txdb)              # "403 dropped" warning — normalu
common   <- intersect(deg_sig$ENTREZID, names(genes_gr))
cat("DEGs su koordinatėmis:", length(common), "\n")
deg_genes <- genes_gr[common]        # PILNAS geno ruožas (start->end)
m <- match(common, deg_sig$ENTREZID)
deg_genes$log2FC <- deg_sig$log2FoldChange[m]
deg_genes$reg    <- deg_sig$Regulation[m]

# ===== 3. SIGNALO ŠALTINIAI =====
ac_bw <- import("data/ENCFF075TZQ.bigWig")
me_bw <- import("data/ENCFF937OKW_foldchange.bigWig")
me_pk    <- fread("data/ENCFF179UDS.bed_me_peaks.gz", header = FALSE)
me_pk_gr <- GRanges(me_pk$V1, IRanges(me_pk$V2, me_pk$V3))

read_meth <- function(path) {
  d <- fread(path)
  setnames(d, c("chr","start","end","meth"))
  GRanges(d$chr, IRanges(d$start, d$end), meth = d$meth)
}
meth_N <- read_meth("data/GSM4505857_N2_CpG_methylation.bed.gz")
meth_T <- read_meth("data/GSM4505867_T2_CpG_methylation.bed.gz")

# ===== 4. MATRICOS: geno BODY (start->end) + 3kb iš abiejų pusių =====
ext <- 3000; w <- 50; tr <- 0.4
normBody <- function(sig, valcol, mode) {
  normalizeToMatrix(sig, deg_genes, value_column = valcol,
    extend = ext, w = w, mean_mode = mode,
    target_ratio = tr, background = 0,
    smooth = TRUE)
}
mat_ac       <- normBody(ac_bw,    "score", "w0")
mat_me       <- normBody(me_bw,    "score", "w0")
mat_ac_peaks <- normBody(ac_gr,     NULL,   "coverage")
mat_me_peaks <- normBody(me_pk_gr,  NULL,   "coverage")
mat_methN <- normalizeToMatrix(meth_N, deg_genes, value_column="meth",
               extend=ext, w=w, mean_mode="absolute",
               target_ratio=tr, background=0, smooth=TRUE)
mat_methT <- normalizeToMatrix(meth_T, deg_genes, value_column="meth",
               extend=ext, w=w, mean_mode="absolute",
               target_ratio=tr, background=0, smooth=TRUE)
cat("Dimensijos ac:", dim(mat_ac), "| methN:", dim(mat_methN), "\n")

# ===== 5. PROMOTER MEAN METHYLATION (row annotation, Panel 7/8) =====
prom <- promoters(deg_genes, upstream = 1000, downstream = 1000)
prom_meth <- function(meth_gr) {
  ov   <- findOverlaps(prom, meth_gr)
  vals <- tapply(meth_gr$meth[subjectHits(ov)], queryHits(ov), mean, na.rm=TRUE)
  out  <- rep(NA_real_, length(prom))
  out[as.integer(names(vals))] <- vals
  out
}
promN <- prom_meth(meth_N)
promT <- prom_meth(meth_T)

# ===== 6. SPALVOS =====
col_ac   <- colorRamp2(c(0, quantile(mat_ac, 0.99, na.rm=TRUE)), c("white","darkgreen"))
col_acpk <- colorRamp2(c(0, 1), c("white","grey20"))
col_me   <- colorRamp2(c(0, quantile(mat_me, 0.99, na.rm=TRUE)), c("white","darkblue"))
col_mepk <- colorRamp2(c(0, 1), c("white","grey20"))
col_meth <- colorRamp2(c(0, 50, 100), c("blue","white","red"))
maxfc    <- max(abs(deg_genes$log2FC), na.rm=TRUE)
col_lfc  <- colorRamp2(c(-maxfc, 0, maxfc), c("blue","white","red"))


split_grp <- factor(deg_genes$reg, levels = c("Up","Down"))
ta <- function(ylim=NULL) HeatmapAnnotation(
  enriched = anno_enriched(gp = gpar(col = c("Up"="red","Down"="blue")),
                           ylim = ylim))

# ===== 7. 9 PANELIAI =====
ht <-
  EnrichedHeatmap(mat_ac, col=col_ac, name="H3K27ac",
      column_title="H3K27ac signal", top_annotation=ta(),
      split=split_grp, use_raster=TRUE,
      row_title_gp=gpar(fontsize=12, fontface="bold")) +
  EnrichedHeatmap(mat_ac_peaks, col=col_acpk, name="ac peaks",
      column_title="H3K27ac peaks", top_annotation=ta(), use_raster=TRUE) +
  EnrichedHeatmap(mat_me, col=col_me, name="H3K27me3",
      column_title="H3K27me3 signal", top_annotation=ta(), use_raster=TRUE) +
  EnrichedHeatmap(mat_me_peaks, col=col_mepk, name="me3 peaks",
      column_title="H3K27me3 peaks", top_annotation=ta(), use_raster=TRUE) +
  EnrichedHeatmap(mat_methN, col=col_meth, name="meth N",
      column_title="Methylation\n(healthy)", top_annotation=ta(c(0,100)), use_raster=TRUE) +
  EnrichedHeatmap(mat_methT, col=col_meth, name="meth T",
      column_title="Methylation\n(cancer)", top_annotation=ta(c(0,100)), use_raster=TRUE) +
  Heatmap(promN, col=col_meth, name="prom meth N", width=unit(5,"mm"),
      column_title="prom N", column_title_rot=90, show_row_names=FALSE) +
  Heatmap(promT, col=col_meth, name="prom meth T", width=unit(5,"mm"),
      column_title="prom T", column_title_rot=90, show_row_names=FALSE) +
  Heatmap(deg_genes$log2FC, col=col_lfc, name="log2FC", width=unit(5,"mm"),
      column_title="log2FC", column_title_rot=90, show_row_names=FALSE)

# ===== 8. PIEŠIMAS =====

png("plots/enriched_heatmap_DEGs.png", width=1700, height=950, res=110)
draw(ht, main_heatmap="H3K27ac",
     column_title="DEG-centered epigenetic landscape (gene body \u00B13kb, UP vs DOWN)",
     column_title_gp=gpar(fontsize=16, fontface="bold"))
dev.off()




# SAVIKONTROLĖ
# Vidutinis metilinimas trijose zonose, tiesiai iš CpG
tss_pt  <- promoters(deg_genes, upstream=0, downstream=1)
prom_z  <- promoters(deg_genes, upstream=1000, downstream=1000)
body_z  <- deg_genes
flank_z <- flank(deg_genes, width=3000, both=FALSE, start=FALSE)  # downstream flank

zmean <- function(z, meth) {
  ov <- findOverlaps(z, meth)
  mean(meth$meth[subjectHits(ov)], na.rm=TRUE)
}
cat("HEALTHY metilinimas (%):\n")
cat("  promotorius (TSS ±1kb):", round(zmean(prom_z, meth_N),1), "\n")
cat("  gene body:            ", round(zmean(body_z, meth_N),1), "\n")
cat("  downstream flankas:   ", round(zmean(flank_z, meth_N),1), "\n")