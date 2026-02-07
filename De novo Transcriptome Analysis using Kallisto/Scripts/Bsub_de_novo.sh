#!/bin/zsh

cd Downloads/reads
pwd

conda create -n de_novo
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge

conda activate de_novo

conda install bioconda::fastqc
conda install bioconda::multiqc
conda install bioconda::kallisto

fastqc *.fastq.gz
multiqc .


transcripts=Bsub_168_transcripts.fa

kallisto index -i bsub_168_transcripts.idx Bsub_168_transcripts.fa

py79_1=PY79_1.fastq.gz
py79_2=PY79_2.fastq.gz
ogu1_1=OGU1_1.fastq.gz
ogu1_2=OGU1_2.fastq.gz

mkdir ogu1_counts
mkdir py79_counts

kallisto quant -i bsub_168_transcripts.idx -o ogu1_counts  $ogu1_1 $ogu1_2
kallisto quant -i bsub_168_transcripts.idx -o py79_counts  $py79_1 $py79_2

                                                               


