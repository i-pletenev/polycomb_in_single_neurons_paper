#!/bin/bash

# The main ChromHMM model for neurons (12 states) and its enrichments
# used in Figure 5J-L, Supplementary Table S6 and Supplementary Table S7 (first row).
#
# Run this script from the directory where results should be stored.
# BrainTF tracks should be in BrainTF/ (see 1_binarize_bigwigs.py),
# neuronal UMRs from MethylSeekR in Cortex-Neuron_minLen1.bed.

set -euo pipefail

CODE_DIR=$(dirname "$(realpath "$0")")
ANCHORS=$CODE_DIR/../../data/polycomb_dot_anchors.hand_made.bed
UMR_BED=Cortex-Neuron_minLen1.bed

N_STATES=12
BIN=1000
CHMM="java -mx24G -jar ChromHMM/ChromHMM.jar"


# Download ChromHMM and annotations
wget -nc -q https://github.com/jernst98/ChromHMM/releases/download/v1.28/ChromHMM.zip
[ -d ChromHMM ] || unzip -q ChromHMM.zip
wget -nc -q https://github.com/Boyle-Lab/Blacklist/raw/master/lists/hg38-blacklist.v2.bed.gz
wget -nc -q https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz
# Roadmap DLPFC (E073), 15-state core model lifted to hg38
wget -nc -q https://egg2.wustl.edu/roadmap/data/byFileType/chromhmmSegmentations/ChmmModels/coreMarks/jointModel/final/E073_15_coreMarks_hg38lift_mnemonics.bed.gz


# Binarize and learn the model
python "$CODE_DIR/1_binarize_bigwigs.py" --out binarized_core_neuron \
    --blacklist hg38-blacklist.v2.bed.gz

MODEL=model_core_neuron_$N_STATES
$CHMM LearnModel -b $BIN -p 8 -noautoopen -holdcolumnorder \
    binarized_core_neuron $MODEL $N_STATES hg38
SEG=$MODEL/Neuron_${N_STATES}_segments.bed


# Annotations for OverlapEnrichment (Figure 5L)
mkdir -p annotations
cp "$ANCHORS" annotations/PcG_anchors.bed

zcat cpgIslandExt.txt.gz | cut -f2-4 | sort -k1,1 -k2,2n > annotations/CGI.bed
# CGI clusters: CGIs closer than 5 kb merged, clusters longer than 5 kb
bedtools merge -i annotations/CGI.bed -d 5000 | awk '$3-$2>5000' > annotations/CGI_clusters.bed

# UMRs only (no LMRs); a few intervals >100 kb are low-coverage artifacts
grep -vw LMR "$UMR_BED" \
    | awk 'BEGIN{OFS="\t"} $2~/^[0-9]+$/ && $3-$2<=100000 {print $1,$2,$3}' \
    | sort -k1,1 -k2,2n > annotations/UMR.bed

$CHMM OverlapEnrichment -b $BIN $SEG annotations $MODEL/Neuron_overlap


# Enrichment around anchor centers (Figure 5K)
awk 'BEGIN{OFS="\t"} {print $1, int(($2+$3)/2)}' "$ANCHORS" > anchor_centers.txt
$CHMM NeighborhoodEnrichment -b $BIN -l 30 -r 30 -nostrand $SEG anchor_centers.txt \
    $MODEL/Neuron_anchors_neighborhood
