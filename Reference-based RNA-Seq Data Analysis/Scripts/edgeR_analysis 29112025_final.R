# Load the libraries 

library("edgeR")
library("dplyr")
library("tidyr")
library("stringr")
library("pheatmap")
library("RColorBrewer")
library("STRINGdb")
library("ggplot2")
library("viridis")


# Load the featureCounts files 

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


# Time for DGE!


# Define groups

group<-factor(c("PY79","OGU1"))

# Create a DGEList object

dge<- DGEList(counts = all_counts,group = group,)


# Filter out genes with low expression

keep <- filterByExpr(dge)
dge <- dge[keep, ,]


# Normalize the counts

dge <- normLibSizes(dge,"TMM")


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



# Create scatter plot (similar to MA plot)



# Create MA plot

dge_plot<-plotMD(et,hl.col=c("firebrick","steelblue"),main = "MA Plot: logFC vs. logCPM (OGU1 vs PY79)",cex.main=1))
abline(h = c(-log2FC,log2FC),col="grey",lty=2) #log2FC threshold (e.g.: abs(log2FC>=1))
abline(h=0,col="black",lwd=2)


# Create histogram for p-value distributions

pval_hist<- hist(dge_results$PValue, col = "skyblue2",ylim = c(0,2400),xlab="p-values",main = "Histogram of p-values for OGU1 vs PY79")


# Heatmap of counts in OGU1 vs PY79 


# Include gene counts along with log2FC values for each gene

my_new_matrix<-dge_results%>%merge(all_counts,by = "genes")%>%select(-c(logCPM))
my_new_matrix<-my_new_matrix[order(my_new_matrix$logFC,decreasing = T),]

# Select top 100 genes that are most differentially expressed (50 up, 50 down)

top_100<-rbind(head(my_new_matrix,n=50),tail(my_new_matrix,n = 50))

# Transform the data 

top_100$PY79_transformed_counts<-log10(top_100["PY79"]+1)
top_100$OGU1_transformed_counts<-log10(top_100["OGU1"]+1)

top_100_filtered<-top_100%>%filter(OGU1!=0) # Filter for zero normalized reads (optional)



# Create the heatmap!


# Create the matrix using only the transformed counts

top_100_matrix<-as.matrix(top_100[,c("PY79_transformed_counts","OGU1_transformed_counts")]) # You can also use the filtered data (top_100_filtered) here

# Set row names

rownames(top_100_matrix)<-top_100$genes


# Time for the heatmap


# Create the color palette (Purples, not reversed: light purple for low, dark purple for high)

purples_colors <- brewer.pal(n = 5, name = "Purples")  # Light to dark purple
custom_colors <- colorRampPalette(purples_colors)(100)  # Interpolate to 100 colors

my_heatmap<-pheatmap(top_100_matrix,color = custom_colors,fontsize_row=8,labels_col= c("PY79","OGU1"),cluster_rows = TRUE,cluster_cols = TRUE,cellheight = 9.5,width=6, height=12, main= "Normalized counts for the most differentially expressed 100 genes in PY79 vs OGU1", border_color = "grey")



# Volcano plot!

par(mfrow=c(1,1)) # Resetting the plot

# Define up and down-regulated genes

my_new_matrix<-my_new_matrix%>%
  mutate(Regulation=ifelse(my_new_matrix$logFC>=1,"Up","Down"))

# Create the plot (Shoutout to BioStatSquid!)

ggplot(my_new_matrix,aes(x=logFC,y=-log(PValue),col=Regulation))+geom_point(size=1)+
  geom_vline(xintercept = c(-1,1),col="gray",linetype="dashed")+ # Add x axis threshold
  geom_hline(yintercept = -log10(0.05),col="gray",linetype="dashed")+ # Add y axis threshold
  scale_color_manual(values=c("steelblue","firebrick3"), # Manually add colors
                     labels=c("Down","Up"))+labs(title = "Volcano plot of differentially expressed genes",
                                                 x="log2FC")


diff_exp_genes<-write.csv(my_new_matrix,"diffexpgenes.csv")

# STRING-DB enrichment


# Load the latest database

string_db<-STRINGdb$new(version="12.0",species=224308,score_threshold=900,network_type="full",link_data="detailed",input_directory=".")


# Map the ID's

mapped_ids<-string_db$map(dge_results,"genes",removeUnmappedRows = TRUE)

mapped<- write.csv(mapped_ids,"mapped ids.csv")

# Create the regulatory network 

network<-string_db$get_interactions(mapped_ids$STRING_id)
reg_network<-network%>%filter(textmining>0 | database >0 | coexpression>0)%>%select(-c(experimental,fusion,cooccurence))


# Extract unique STRING IDs from the filtered network 

filtered_ids <- unique(c(reg_network$from, reg_network$to))


# Plot the filtered network (Optional)

string_db$plot_network(filtered_ids)


# Do enrichment analysis 

kegg_pathway<-string_db$get_enrichment(mapped_ids,category = "KEGG")
go_component<-string_db$get_enrichment(mapped_ids,category = "Component")
go_process<-string_db$get_enrichment(mapped_ids,category = "Process")
go_function<-string_db$get_enrichment(mapped_ids,category = "Function")


# Do enrichment analysis on the filtered id's (For comparative reasons)

kegg_pathway_filtered<-string_db$get_enrichment(filtered_ids,category = "KEGG")
go_component_filtered<-string_db$get_enrichment(filtered_ids,category = "Component")
go_process_filtered<-string_db$get_enrichment(filtered_ids,category = "Process")
go_function_filtered<-string_db$get_enrichment(filtered_ids,category = "Function")


# Get clusters


clustersList <- string_db$get_clusters(filtered_ids)


# Plot first 4 clusters

par(mfrow=c(2,2))
for(i in seq(1:4)){
  string_db$plot_network(clustersList[[i]])
}


# Visualize enriched terms for all DEG's (You can repeat the process for filtered id's!)

# Bunch of barplots

par(mfrow=c(1,1)) # Resetting the plot once again

# Create custom color palettes

pinks<-colorRampPalette(c("pink","magenta","hotpink2","maroon3","lightpink"))
my_pinks<-pinks(20)

blues<-colorRampPalette(c("steelblue","lightblue","skyblue"))
my_blues<-blues(20)

oranges<-colorRampPalette(c("sienna2","tan1","lightsalmon"))
my_oranges<-oranges(20)

if (nrow(kegg_pathway>0)) {
  kegg_pathway_filtered<- head(kegg_pathway,n = 10)
  barplot(kegg_pathway_filtered$number_of_genes,names=kegg_pathway_filtered$description,
          horiz=TRUE, col=viridis(nrow(kegg_pathway_filtered)),
          cex.names=1, font.lab=2, xlab="Number of genes",border="black",las=2)
} else {
  print("No significant pathways found")
}

if (nrow(go_process)>0) {
  go_process_filtered<-head(go_process, n=10)
  go_process_filtered<-go_process%>%filter(!grepl("metabolic|catabolic|cellular process|biosynthetic process",description,ignore.case = TRUE))
  go_process_filtered<-head(go_process_filtered,n =10)
  barplot(go_process_filtered$number_of_genes, names=go_process_filtered$description,
          horiz=TRUE,cex.names = 1,font.lab=2,xlab = "Number of genes",border = "black",col=my_pinks)
} else {
  print("No significant GO processes found")
}

if (nrow(go_function)>0){
  go_function_filtered<-head(go_function, n=10)
  barplot(go_function_filtered$number_of_genes, names=go_function_filtered$description,
          horiz=TRUE,cex.names = 1,font.lab=2,xlab = "Number of genes",border = "black",col=my_blues)
} else {
  print("No significant GO functions found")
}


if (nrow(go_component)>0){
  go_component_filtered<-head(go_component, n=10)
  barplot(go_component_filtered$number_of_genes, names=go_component_filtered$description,
          horiz=TRUE,cex.names = 1,font.lab=2,xlab = "Number of genes",border = "black",col=my_oranges)
} else {
  print("No significant GO components found")
}


#kegg_graph_plot<-barplot(kegg_pathway$number_of_genes,names=kegg_pathway$description[1:2],horiz = TRUE,col=c("magenta3","pink2","purple4"),xlim=c(0,300),main="KEGG Pathways",cex.names=1,font.lab=2,xlab="Number of genes",border = "black")
#kegg_graph_filtered_plot<-barplot(kegg_pathway_filtered$number_of_genes,names=kegg_pathway_filtered$description[1:nrow(kegg_pathway_filtered)],col=viridis(20),ylim=c(0,150),main="KEGG Pathways",font.lab=1,,font=1,cex.names=0.5,ylab="Number of genes",border = "black",las=2)
#go_function_filtered_plot<-barplot(go_function_filtered$number_of_genes,names=go_function_filtered$description[1:nrow(go_function_filtered)],col=viridis(10),ylim=c(0,max(go_function_filtered$number_of_genes)+100),main="GO Functions",font.lab=1,font=1,cex.names=0.7,ylab="Number of genes",border = "black",las=2)
#go_process_filtered_plot<-barplot(go_process_filtered$number_of_genes,names=unique(go_process_filtered$description[1:nrow(go_process_filtered)]),col=brewer.pal(50,"Set1"),ylim=c(0,max(go_process_filtered$number_of_genes)+100),main="GO Functions",font.lab=1,font=1,cex.names=0.7,ylab="Number of genes",border = "black",las=2)
#go_process_filtered<-go_process_filtered%>%filter(!grepl("metabolic",description))%>%filter(!grepl("catabolic",description))%>%filter(!grepl("Cellular process",description))%>%filter(!grepl("Metabolic process",description))%>%
#  filter(!grepl("Biosynthetic process",description)) # Had to eliminate more generic GO terms

