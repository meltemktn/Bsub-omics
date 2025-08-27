## Part II: Differential gene expression analysis 

Now that we're done with alignment, sorting the BAM files and inspecting the mapping results, we need to quantify the number of reads mapping to each gene. To do so, I used featureCounts. I also used htseq-count for this task, but it yielded lower counts as it was too strict.

To count the number of reads mapping to each gene, I downloaded the GTF file of PY79 from NCBI, since _B. subtilis_ PY79 is our control group unlike _B. subtilis_ 168, whose genome vastly differs from the former.

The commands I used for each sample are as follows: 

''
