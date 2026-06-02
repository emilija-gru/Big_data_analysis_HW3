# HW3 — data inspection and preprocessing

# Data inspection — count elements in each file
cd ~/HW3/data

{
# Genes (expression matrix)
echo "Genes: $(($(wc -l < VST_data.csv) - 1))"

# CpGs (one methylation sample)
echo "CpGs: $(zcat GSM4505857_N2_CpG_methylation.bed.gz | tail -n +2 | wc -l)"

# DMRs
echo "DMR candidate regions (raw): $(($(wc -l < dmr.bed) - 1))"
echo "DMRs filtered (L>=5, width>=100bp): $(awk 'NR>1 && $4>=5 && ($3-$2)>=100' dmr.bed | wc -l)"
echo "  Hyper (value>0.1): $(awk 'NR>1 && $4>=5 && ($3-$2)>=100 && $5>0.1' dmr.bed | wc -l)"
echo "  Hypo (value<-0.1): $(awk 'NR>1 && $4>=5 && ($3-$2)>=100 && $5<-0.1' dmr.bed | wc -l)"

# ChIP-seq peaks
echo "H3K27ac peaks: $(zcat ENCFF646OKL_as_peaks.bed.gz | wc -l)"
echo "H3K27me3 peaks: $(zcat ENCFF179UDS_me_peaks.bed.gz | wc -l)"
} | tee ~/HW3/inspection_output.txt



# patikrinimas, ar turim "tumor − normal" ar "normal - tumor"
head -5 dmr.bed

echo "=== NORMAL (N2) chr1:247578322-247594754 ==="
zcat GSM4505857_N2_CpG_methylation.bed.gz | \
  awk '$1=="chr1" && $2>=247578322 && $2<=247594754 {sum+=$4; n++} END {print "Mean methylation:", sum/n, "(" n "CpGs)"}'

echo "=== TUMOR (T2) chr1:247578322-247594754 ==="
zcat GSM4505867_T2_CpG_methylation.bed.gz | \
  awk '$1=="chr1" && $2>=247578322 && $2<=247594754 {sum+=$4; n++} END {print "Mean methylation:", sum/n, "(" n "CpGs)"}'




# Iškerpu tik chr6 Lokuso 1 regioną (50.78–50.79 Mb) iš viso genomo metilinimo failo, kad IGV neužlūžtų kraudamas visus milijonus CpG

for f in GSM4505857_N2 GSM4505867_T2; do
  zcat ${f}_CpG_methylation.bed.gz \
    | awk '$1=="chr6" && $2>=50780000 && $3<=50795000 {print $1"\t"$2"\t"$3"\t"$4}' \
    | sort -k1,1 -k2,2n > ${f}_locus1.bedgraph
  echo "$f -> $(wc -l < ${f}_locus1.bedgraph) eilučių"
done

# Iškerpu tik chr5 Lokuso 2 regioną (151.06–151.07 Mb) iš viso genomo metilinimo failo, kad IGV neužlūžtų kraudamas visus milijonus CpG

for f in GSM4505857_N2 GSM4505867_T2; do
  zcat ${f}_CpG_methylation.bed.gz \
    | awk '$1=="chr5" && $2>=151058000 && $3<=151072000 {print $1"\t"$2"\t"$3"\t"$4}' \
    | sort -k1,1 -k2,2n > ${f}_locus2.bedgraph
  echo "$f -> $(wc -l < ${f}_locus2.bedgraph) eilučių"
done