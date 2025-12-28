## Reference-based RNA-Seq Data Analysis

Here I attempt to demonstrate the steps to analyze the transcriptomic data of _B. subtilis_ PY79 and its bacilysin non-producer derivative OGU1 from this paper [Ertekin et al. (2020)](https://pubmed.ncbi.nlm.nih.gov/31989543/), starting with downloading the raw reads, followed by identifying differentially expressed genes and functional enrichment analysis. 


These can be easily performed using a Snakemake/nf-core workflow or even a Bash script (more on that later!), but since the number of samples is very small, running the analysis should not take long under normal circumstances. 


Moreover, a thorough description of all the steps is intended. 


Please keep in mind that this analysis is performed for exploratory purposes only due to the lack of replicates for each sample. Under optimal conditions, biological replicates should be included for a more thorough investigation but this may not always be the case due to the cost of sequencing technologies and limited budgets. 



The analysis consists of 4 parts, with hyperlinks to each section:

* [Part I: Downloading the raw reads, quality control and mapping](https://github.com/meltemktn/Bsub-omics/blob/376061575706a24f3d0836d4640bb710356ee650/Reference-based%20RNA-Seq%20Data%20Analysis/Part%201-Raw%20Read%20QC%20and%20Mapping.md)
* [Part II: Differential gene expression analysis](https://github.com/meltemktn/Bsub-omics/blob/main/Reference-based%20RNA-Seq%20Data%20Analysis/Part%20II%20-%20Differential%20Gene%20Expression%20Analysis.md)
* [Part III: Visualizing differentially expressed genes](https://github.com/meltemktn/Bsub-omics/blob/main/Reference-based%20RNA-Seq%20Data%20Analysis/Part%20III%20-%20Visualizing%20Differentially%20Expressed%20Genes.md)
* [Part IV: Functional enrichment analysis of differentially expressed genes]()


Results can be viewed here: [Results](https://github.com/meltemktn/Bsub-omics/tree/main/Results).
