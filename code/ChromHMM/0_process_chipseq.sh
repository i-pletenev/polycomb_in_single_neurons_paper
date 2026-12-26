#!/bin/bash

# Read alignment for the alternative ChromHMM models (Supplementary Table S7).
#
# H3K4me1, H3K4me3 and H3K27ac (BrainTF, DLPFC, controlled access) are processed
# with nf-core/chipseq in the same way as H3K27me3, BMI1 and RING1B.
# H3K9me3 CUT&RUN for NeuN+ nuclei is taken from GSE211871 (donor DA736).
#
# Run from the directory with samplesheets/; BrainTF fastq files should be in fastq/.

set -euo pipefail

mkdir -p genome
wget -nc -q -P genome https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
wget -nc -q -P genome https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/genes/hg38.ensGene.gtf.gz
[ -s genome/hg38.fa ] || gunzip -k genome/hg38.fa.gz
FASTA=genome/hg38.fa
GTF=genome/hg38.ensGene.gtf.gz


# ChIP-seq
nextflow run nf-core/chipseq -r 2.1.0 -profile docker \
    --input samplesheets/chipseq_histones.csv \
    --outdir histones_results \
    --fasta $FASTA --gtf $GTF \
    --macs_gsize 2913022398 \
    --max_memory 60.GB --max_cpus 8


# CUT&RUN: H3K9me3 (SRR21227649) and IgG (SRR21227648)
mkdir -p fastq
for SRR in SRR21227649 SRR21227648; do
    DIR=${SRR:0:6}/0${SRR: -2}/$SRR
    for R in 1 2; do
        wget -nc -q -P fastq https://ftp.sra.ebi.ac.uk/vol1/fastq/$DIR/${SRR}_$R.fastq.gz
    done
done

wget -nc -q https://github.com/Boyle-Lab/Blacklist/raw/master/lists/hg38-blacklist.v2.bed.gz
gunzip -kf hg38-blacklist.v2.bed.gz

# yeast spike-in; deduplicate target reads as in nf-core/chipseq
nextflow run nf-core/cutandrun -r 3.2.2 -profile docker \
    --input samplesheets/cutandrun_H3K9me3.csv \
    --outdir k9_results \
    --fasta $FASTA --gtf $GTF \
    --blacklist hg38-blacklist.v2.bed \
    --spikein_genome R64-1-1 \
    --dedup_target_reads true \
    --max_memory 60.GB --max_cpus 8
