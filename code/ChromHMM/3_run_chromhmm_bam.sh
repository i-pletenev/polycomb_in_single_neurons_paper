#!/bin/bash

# Alternative ChromHMM models for neurons (Supplementary Table S7):
# all marks reprocessed from reads and binarized with BinarizeBam against input,
# with and without RING1B and H3K9me3, 12 and 15 states.
#
# Run from the same directory as 2_run_chromhmm.sh (ChromHMM and blacklist are reused).

set -euo pipefail

CODE_DIR=$(dirname "$(realpath "$0")")
BIN=1000
CHMM="java -mx24G -jar ChromHMM/ChromHMM.jar"

# nf-core results: histones and H3K9me3 from 0_process_chipseq.sh,
# H3K27me3, BMI1 and RING1B from the runs described in Methods
HIST=histones_results/bwa/merged_library
K27=h3k27me3_results/bwa/merged_library
BMI=bmi1_results/bwa/merged_library
RING=ring1b_results/bwa/merged_library
K9=k9_results/02_alignment/bowtie2/target/dedup
ATAC=BrainTF/ATAC-seq/1238_1242_DLPFC_NeuN_idr.optimal_peak.narrowPeak.gz
S=.mLb.clN.sorted.bam


# Merge replicates (two donors per mark) and link already merged files
mkdir -p bams
merge() { [ -s bams/$1.bam ] || samtools merge -@ 8 -o bams/$1.bam "${@:2}"; }

merge H3K4me1 $HIST/H3K4me1_NEUN_1238_REP1$S $HIST/H3K4me1_NEUN_1242_REP1$S
merge H3K4me3 $HIST/H3K4me3_NEUN_1238_REP1$S $HIST/H3K4me3_NEUN_1242_REP1$S
merge H3K27ac $HIST/H3K27ac_NEUN_1230_REP1$S $HIST/H3K27ac_NEUN_1238_REP1$S
merge BMI1    $BMI/BMI1_NEUN_1238_REP1$S     $BMI/BMI1_NEUN_1242_REP1$S

# inputs: the same ones that were used for each mark in nf-core
merge ctl_H3K4me1 $HIST/control_neun_1238_b2_REP1$S $HIST/control_neun_1242_b1_REP1$S
merge ctl_H3K4me3 $HIST/control_neun_1238_b1_REP1$S $HIST/control_neun_1242_b1_REP1$S
merge ctl_H3K27ac $HIST/control_neun_1230_b1_REP1$S $HIST/control_neun_1238_b1_REP1$S
merge ctl_BMI1    $BMI/control_neun_1238_REP1$S     $BMI/control_neun_1242_REP1$S  # also for H3K27me3
merge ctl_RING1B  $RING/control_neun_7_REP1$S       $RING/control_neun_8_REP1$S

ln -sf $PWD/$K27/H3K27me3_NeuN_merged$S bams/H3K27me3.bam
ln -sf $PWD/$RING/Ring1B_NeuN_merged$S bams/RING1B.bam
ln -sf $PWD/$K9/H3K9me3_neun_DA736_R1.target.dedup.bam bams/H3K9me3.bam
ln -sf $PWD/$K9/igg_neun_DA736_R1.target.dedup.bam bams/ctl_H3K9me3.bam


# cellmarkfiletables: single-end ChIP-seq, paired-end (RING1B, CUT&RUN) and ATAC peaks
tr -s ' ' '\t' > cmt_se.txt <<END
Neuron H3K4me1  H3K4me1.bam  ctl_H3K4me1.bam
Neuron H3K4me3  H3K4me3.bam  ctl_H3K4me3.bam
Neuron H3K27ac  H3K27ac.bam  ctl_H3K27ac.bam
Neuron H3K27me3 H3K27me3.bam ctl_BMI1.bam
Neuron BMI1     BMI1.bam     ctl_BMI1.bam
END
tr -s ' ' '\t' > cmt_pe.txt <<END
Neuron RING1B  RING1B.bam  ctl_RING1B.bam
Neuron H3K9me3 H3K9me3.bam ctl_H3K9me3.bam
END

mkdir -p atac_peaks
zcat $ATAC | cut -f1-3 > atac_peaks/ATAC.bed
printf "Neuron\tATAC\tATAC.bed\n" > cmt_atac.txt

grep -wE "chr([0-9]+|X)" ChromHMM/CHROMSIZES/hg38.txt > hg38.chr1-22X.sizes


# Binarize
mkdir -p bam_binarized/parts
$CHMM BinarizeBam -b $BIN hg38.chr1-22X.sizes bams cmt_se.txt bam_binarized/parts/se
$CHMM BinarizeBam -b $BIN -paired hg38.chr1-22X.sizes bams cmt_pe.txt bam_binarized/parts/pe
$CHMM BinarizeBed -b $BIN -peaks hg38.chr1-22X.sizes atac_peaks cmt_atac.txt bam_binarized/parts/atac
$CHMM MergeBinary bam_binarized/parts bam_binarized/merged


# Mark sets of the models; blacklisted bins -> missing data
python "$CODE_DIR/scripts/select_marks.py" bam_binarized/merged \
    --blacklist hg38-blacklist.v2.bed.gz \
    --model bam_base    H3K4me1 H3K4me3 H3K27ac H3K27me3 BMI1 ATAC \
    --model bam_ring    H3K4me1 H3K4me3 H3K27ac H3K27me3 BMI1 RING1B ATAC \
    --model bam_k9      H3K4me1 H3K4me3 H3K27ac H3K27me3 H3K9me3 BMI1 ATAC \
    --model bam_ring_k9 H3K4me1 H3K4me3 H3K27ac H3K27me3 H3K9me3 BMI1 RING1B ATAC


# Learn models
for SET in bam_base bam_ring bam_k9 bam_ring_k9; do
    for N in 12 15; do
        $CHMM LearnModel -b $BIN -p 8 -noautoopen -holdcolumnorder \
            binarized_$SET model_${SET}_$N $N hg38
    done
done
