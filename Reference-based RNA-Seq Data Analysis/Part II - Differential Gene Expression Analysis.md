## Part II: Differential gene expression analysis 

Now that we're done with alignment, sorting the BAM files and inspecting the mapping results, we need to quantify the number of reads mapping to each gene. To do so, I used featureCounts. I also used htseq-count for this task, but it yielded lower counts as it was too strict.

To count the number of reads mapping to each gene, I downloaded the GTF file of PY79 from NCBI, since _B. subtilis_ PY79 is our control group unlike _B. subtilis_ 168, whose genome vastly differs from the former. For a comprehensive review of each genome, please read this paper by [Zeigler et al., 2008](https://pubmed.ncbi.nlm.nih.gov/18723616/).












Here's what the first few lines of  _B. subtilis_ PY79 GTF file look like:

<img width="2876" height="292" alt="image" src="https://github.com/user-attachments/assets/09faf56a-6cf4-4e0b-aad2-edec79c6a357" />






The commands I used to count the reads per gene for each sample are as follows: 

* For **PY79**: `featureCounts -s 2 -t gene -g gene_id -p  -a ./py79/py79.gtf -o PY79_counts.tsv ./alignments/PY79.bam`

* For **OGU1**: `featureCounts -s 2 -t gene -g gene_id -p  -a ./py79/py79.gtf -o OGU1_counts.tsv ./alignments/OGU1.bam`

Here's a description of all the options used:

* `-s 2`  to describe the reversed strandedness
* `-t gene` for feature type (*gene*)
* `-g gene_id` for attribute/identifier type (*gene_id*) 
* `-p` for paired-end reads' alignment
* `-a ./py79/py79.gtf` for the annotation file directory (PY79 GTF file)
* `-o PY79_counts.tsv` output file name
*  `./alignments/PY79.bam` alignment file directory 
