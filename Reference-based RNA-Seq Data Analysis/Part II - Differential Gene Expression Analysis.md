## Part II: Differential gene expression analysis 

Now that we're done with the alignment, sorting the BAM files and inspecting the mapping results, we need to quantify the number of reads mapping to each gene. To do so, I used [featureCounts](https://academic.oup.com/bioinformatics/article/30/7/923/232889). I also used htseq-count for this task, but it yielded lower counts as it was too strict.

To count the number of reads mapping to each gene, I downloaded the GTF file of PY79 from NCBI, since _B. subtilis_ PY79 is our control group unlike _B. subtilis_ 168, whose genome vastly differs from the former. For a comprehensive review of each genome, please read this paper by [Zeigler et al., 2008](https://pubmed.ncbi.nlm.nih.gov/18723616/).

After some data modifications, I used [edgeR v. 4.7.3](https://www.bioconductor.org/packages/devel/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf) for the identification of differentially expressed genes. The advantage of edgeR over other tools such as DESeq2 or Limma is that although its normalization method differs, it allows for the analysis of samples with no replicates via a general linear model (GLM) or the exact test approach under suboptimal conditions, like our case. Since we're comparing two samples (OGU1 vs PY79; bacilysin non-producer vs. parental strain), I saw the exact test as a better fit for a pairwise comparison.   

For now, let's begin with counting the reads for each sample and reshaping our text data.







Here's what the first few lines of  _B. subtilis_ PY79 GTF file look like:

<img width="2876" height="292" alt="image" src="https://github.com/user-attachments/assets/09faf56a-6cf4-4e0b-aad2-edec79c6a357" />






The commands I used to count the reads per gene for each sample are as follows: 

* For **PY79**: `featureCounts -s 2 -t gene -g gene_id -p  -a ./py79/py79.gtf -o PY79_counts.tsv ./alignments/PY79.bam`

* For **OGU1**: `featureCounts -s 2 -t gene -g gene_id -p  -a ./py79/py79.gtf -o OGU1_counts.tsv ./alignments/OGU1.bam`

Here's a description of all the options used:

* `-s 2`  to describe the reversed strandedness
* `-t gene` for feature type (*gene*)
* `-g gene_id` for attribute/identifier type (*gene_id*) 
* `-p` for the alignment of paired-end reads
* `-a ./py79/py79.gtf` for the annotation file directory (PY79 GTF file)
* `-o PY79_counts.tsv` output file name
*  `./alignments/PY79.bam` alignment file directory 




### Data pre-processing 

After getting the read counts for each sample, I had to handle the output files so that I could get the data for differentially expressed protein coding genes. I had to edit the PY79 GTF file, as well. Below is how I edited the annotation file.

I used functions from the **dplyr**, **tidyr** and **stringr** libraries for text-based manipulations. 

The full script can be found [here](https://github.com/meltemktn/Bsub-omics/tree/63bca5ffd0cc4824ee534c65d30e50fe0bef837f/Reference-based%20RNA-Seq%20Data%20Analysis/Scripts): 

```R

# Load the libraries 

library("edgeR")
library("dplyr")
library("tidyr")
library("stringr")

# Libraries for visualization and functional enrichment analyses


library("pheatmap")
library("RColorBrewer")
library("STRINGdb")
library("ggplot2")
library("viridis")


py79<-read.delim("PY79_counts.tsv",
                 sep = "\t",
                 header = T,
                 skip=1)

ogu1<-read.delim("OGU1_counts.tsv",
                 sep = "\t",
                 header = T,
                 skip=1)

# Load the GTF file for annotations

annot<-read.delim("py79_new.gtf",
                  sep="\t",
                  col.names = c("Chromosome","Source","Feature",   # Manually define column names 
                                "Start","End","Score",
                                "Strand","Frame","Attribute"),
                  skip=5) 


# Filter the annotation data for protein coding genes first (gbkey); then add additional filters where necessary ("transcript_id unassigned_transcript")

protein_coding<-annot%>%group_by(Chromosome)%>%distinct(Attribute)%>%subset(grepl("gbkey",Attribute))%>%subset(grepl("transcript_id unassigned_transcript",Attribute))



# Filter the annotation data to extract gene and gene ID's
# Remove gene ID's without any gene names 
# Also remove rRNA encoding genes to focus on protein-coding genes only 

protein_coding<-protein_coding%>%mutate(gene_id=str_extract(Attribute,  'gene_id\\s+[^;]+'),
                                        gene_name=str_extract(Attribute, 'gene\\s+[^;]+'))%>%mutate(gene_id = str_replace_all(gene_id, 'gene_id\\s+', ''),  
                                                                                                    gene_name = str_replace_all(gene_name, 'gene\\s+', '') 
                                        )%>%subset(is.na(gene_name)==0)%>%subset(!grepl("rrf",gene_name))

```




### Read counts 

The read count file for each sample was edited to extract the counts per each protein coding gene. As the original counts data had a few genes duplicated with different counts (i.e., same gene having different read counts), they had to be aggregated: Gene names matching to those in the GTF file were extracted for each sample, followed by their pairing with corresponding read counts. 

```R
# Time to mutate the featureCounts data!

# Since the original counts data had some genes duplicated with differing counts, their counts had to be aggregated

# For PY79

py79<-py79%>%merge(protein_coding,by.x = "Geneid",by.y = "gene_id",all.x=T)%>%drop_na()
py79<-select(py79, -c(Attribute,Chromosome))
py79<-select(py79,c("gene_name","..alignments.PY79.bam"))
py79<-py79%>%group_by(gene_name)%>%summarize(counts=sum(..alignments.PY79.bam)) %>%ungroup()


# For OGU1


ogu1<-ogu1%>%merge(protein_coding,by.x = "Geneid",by.y = "gene_id",all.x=T)%>%drop_na()
ogu1<-select(ogu1,-c(Attribute,Chromosome))
ogu1<-select(ogu1,c("gene_name","..alignments.OGU1.bam"))
ogu1<-ogu1%>%group_by(gene_name)%>%summarize(counts=sum(..alignments.OGU1.bam)) %>%ungroup()


# Combine the counts into a single matrix 

all_counts<-data.frame(genes=py79$gene_name,PY79=py79$counts,OGU1=ogu1$counts)

```

The final dataframe includes the gene names, and read counts of each gene for every sample. 






### Differential gene expression analysis with edgeR using only two samples with no replicates

Here comes the fun part: Identifying differentially expressed genes! I first defined the groups/samples, then created a DGEList object from which I filtered genes with low expression. The read counts were TMM-normalized (For reference please see [here](https://davetang.github.io/muse/edger.html)),
and the biological coefficient of variation (BCV) was defined as 0.1 for closely related samples. Finally, I applied the exact test and filtered the dataset for genes significantly differentially expressed (e.g.: absolute log2FC>=1, p-value <= 0.05 and FDR <=0.005).

```R
# Define groups

group<-factor(c("PY79","OGU1"))

# Create a DGEList object

dge<- DGEList(counts = all_counts,group = group,)


# Filter out genes with low expression

keep <- filterByExpr(dge)
dge <- dge[keep, ,]


# Normalize the counts

dge <- calcNormFactors(dge,"TMM")


# Select the dispersion value

bcv<- 0.1 # Selected because they're genetically identical except for the bac operon


# Do exact test

et<-exactTest(dge,dispersion = bcv^2)


# Define thresholds (optional)

fdr<-0.005
log2FC<-1
pval<-0.05

# Extract and filter the results

dge_results<-topTags(et,n=Inf, p.value = pval,sort.by = "none",adjust.method = "fdr")$table%>%filter(abs(logFC)>=log2FC)%>%filter(FDR<=fdr)%>%filter(PValue<=pval)

write.csv(x = dge_results,"DEG_results.csv")
```
