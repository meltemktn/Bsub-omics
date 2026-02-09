##  _De novo_ transcriptome analysis using Kallisto

Previously, I did a reference-based RNA-Seq data analysis on PY79 and OGU1, using the reference genome of *B. subtilis* PY79 (NCBI RefSeq Assembly ID: [GCF_000497485.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000497485.1/).  


Here, I demonstrated the same analysis, except it's _de novo_. And with the transcriptome of a slightly different strain, _B. subtilis_ 168.

Steps to follow: 

- Download the raw reads for both samples
- Download the transcripts and the annotation file (GTF) of [_B. subtilis_ 168](https://ftp.ensemblgenomes.ebi.ac.uk/pub/release-62/bacteria//fasta/bacteria_0_collection/bacillus_subtilis_subsp_subtilis_str_168_gca_000009045/cdna/) from Ensembl Bacteria
- QC of raw reads
- Pseudoalignment with Kallisto
- Annotation of count files of both samples
- DGE analysis with edgeR
- Functional enrichment analysis
