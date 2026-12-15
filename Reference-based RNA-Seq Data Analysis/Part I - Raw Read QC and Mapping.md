## Part I: Downloading the raw reads, quality control and mapping

Here I attempt to demonstrate the steps to analyze transcriptomic data, from downloading the raw reads to the identification of differentially expressed genes to functional enrichment analysis. These can be easily performed using a Snakemake/nf-core workflow, but since the number of samples is very small, running the analysis should not take long under normal circumstances. Moreover, a thorough description of all the steps is intended. 

### The data

In 2018, our group has had the transcriptomes of _B. subtilis_ PY79 (lab-adapted; e.g.: The strain utilized in our lab for many years) and its bacilysin non-producer derivative OGU1 sequenced as a follow up to previous proteomic studies. The collection of results can be found in this paper: [Ertekin et al. (2020)](https://pubmed.ncbi.nlm.nih.gov/31989543/). 



For RNA-Seq, samples were obtained from the 16 hour cultures of PY79 and OGU1, followed by their paired end sequencing on an Illumina HiSeq 4000 platform. Subsequent data analysis corroborated previous results, pointing to significant changes in the expression of genes particularly related to sporulation and germination. Raw reads are available with the project ID [PRJNA655951](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA655951) on NCBI/ENA/DDBJ.

### Downloading the raw reads

I downloaded all raw reads from ENA, from which a shell script to run locally is promptly downloaded. The script looks like this: 

<img width="604" height="59" alt="Ekran Resmi 2025-08-01 21 05 03" src="https://github.com/user-attachments/assets/e824760f-338e-44bf-805e-f03a8ef0337f" />






* Creating a directory to add the files:

`mkdir raw_reads_py79_ogu1`

* To make the script executable by the user:

`chmod u+x ena-file-download-read_run-PRJNA655951-fastq_ftp-20250801-1536.sh`

* Running the script in the directory it's in:

`./ena-file-download-read_run-PRJNA655951-fastq_ftp-20250801-1536.sh`



The run ID **SRR12414213** is for OGU1 reads, while **SRR12414214** is for PY79. **_1** and **_2** are for forward and reverse reads for each sample. I changed the filenames to **OGU1_1/OGU1_2** and **PY79_1/PY79_2** for convenience.


### Quality control

Now that we have the raw reads, we can check for their quality to see if there are any errors introduced. These may be due to technical limitations of each sequencing platform, mishandling of the samples or the presence of adapter sequences. To do so, I used [FastQC v. 0.13.0](https://github.com/s-andrews/FastQC) within a Conda v. 25.5.1 environment. 


### Mapping the reads

I mapped the reads to _B. subtilis_ PY79 genome, using [STAR v. 2.7.11](https://github.com/alexdobin/STAR). The genome and annotation files were downloaded from NCBI into a directory named `py79`. The genome index was created as follows: 

`STAR --runMode genomeGenerate --runThreadN 8 --genomeDir . --genomeFastaFiles ./py79.fna --genomeSAindexNbases 9`

I had to gunzip the read files for an efficient alignment, so I used the following commands for PY79 and OGU1:

**PY79**


`STAR --genomeDir ./py79 --readFilesIn PY79_1.fastq PY79_2.fastq --runThreadN 8 --alignIntronMax 1 --sjdbGTFfile ./py79/py79.gtf --sjdbGTFfeatureExon gene --sjdbGTFtagExonParentGene gene`

**OGU1**


`STAR --genomeDir ./py79  --readFilesIn OGU1_1.fastq  OGU1_2.fastq --runThreadN 8 --alignIntronMax 1 --sjdbGTFfile ./py79/py79.gtf  --sjdbGTFfeatureExon gene --sjdbGTFtagExonParentGene gene`

The `alignIntronMax` parameter was set to 1 as suggested by Alex Dobin in [this thread](https://groups.google.com/g/rna-star/c/UhKoLcWr4TA?pli=1) for bacterial genomes.




To create sorted BAM files directly from SAM files (as described by [Dave Tang](https://davetang.org/wiki/tiki-index.php?page=SAMTools#Converting_a_SAM_file_to_a_BAM_file)): 





`samtools view -bS PY79.out.sam | samtools sort -o PY79.bam`




`samtools view -bS OGU1.out.sam | samtools sort -o OGU1.bam`


### Inspecting the mapping results

To check the mapping quality of each sample, I used a few tools from the [RSeQC package v. 5.0.4](https://rseqc.sourceforge.net): 

* Infer Experiment to assess strandedness
* Gene Body Coverage to check for the uniformity of reads across the gene body
* Read Distribution to determine where the reads mapped to in the genome

I also compiled the log files from STAR for each sample to evaluate potential contamination and the percentage of uniquely mapped reads, using MultiQC v. 1.35.


