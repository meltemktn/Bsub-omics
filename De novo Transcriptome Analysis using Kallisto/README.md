##  _De novo_ transcriptome analysis using Kallisto

Previously, I did a reference-based RNA-Seq data analysis on PY79 and OGU1, using the reference genome of *B. subtilis* PY79 (NCBI RefSeq Assembly ID: [GCF_000497485.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000497485.1/).  


Here, I aim to demonstrate the same analysis, except it's _de novo_. 

Steps to follow: 

- Download the raw reads for both samples
- Create a CDNA GTF file from the PY79 genome using **gffread**
- QC of raw reads
- Pseudoalignment with Kallisto
- Annotation of count files of both samples
- DGE analysis with edgeR
- Functional enrichment analysis

**_Coming soon_**
