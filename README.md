# _B. subtilis_ omics data analysis
Here I try to showcase an analysis of omics data obtained in our lab, using different libraries, tools and approaches. 


Most of what I aim to achieve here is exploratory.


### Differential gene expression (DGE) analysis steps

* Quality control (FastQC + MultiQC)
* Mapping/pseudoalignment (STAR/Kallisto)
* Counting the reads (featureCounts/Kallisto)
    * Importing transcript level estimates (tximport)
* DGE (edgeR/NOISeq)
* Functional enrichment analysis (STRING-DB) 



Results for both method can be viewed/compared [here](https://github.com/meltemktn/Bsub-omics/tree/main/Results).
