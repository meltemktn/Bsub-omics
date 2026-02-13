#!/bin/zsh

cd Downloads/reads
pwd

# Create environment and add channels

conda create -n de_novo
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge

# Activate channel and install packages 

conda activate de_novo

conda install bioconda::fastqc
conda install bioconda::multiqc
conda install bioconda::kallisto
conda install bioconda::gffread # To create cDNA GTF file from PY79 genome file
conda install bioconda::samtools

# Quick quality control 

fastqc *.fastq.gz
multiqc .

# GFF file downloaded from NCBI

py79_gff=py79.gff 

# Genome file downloaded from NCBI

py79_genome=py79.fna 

# Create cDNA transcripts FASTA file from the genome

gffread -g $py79_genome -w py79_transcripts.fa $py79_gff 

# Indexing the transcripts

samtools faidx py79_transcripts.fa 

# Define custom columns for "exons" in the final GTF file - bacteria usually do not have that structure 

awk '{print $1 "\tRefSeq\texon\t1\t" $2 "\t.\t+\t.\tgene_id \"" $1 "\"; transcript_id \"" $1 "\";"}' py79_transcripts.fa.fai > py79_cdna.gtf

# Build a kallisto index and define files 

kallisto index -i py79_transcripts.idx py79_transcripts.fa

py79_1=PY79_1.fastq.gz
py79_2=PY79_2.fastq.gz
ogu1_1=OGU1_1.fastq.gz
ogu1_2=OGU1_2.fastq.gz

# Create directories for each pair of files 

mkdir ogu1_counts
mkdir py79_counts

# Pseudoalignment

kallisto quant -i py79_transcripts.idx -o ogu1_counts  $ogu1_1 $ogu1_2
kallisto quant -i py79_transcripts.idx -o py79_counts  $py79_1 $py79_2



