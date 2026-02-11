## Part III: Visualizing differentially expressed genes

Not only do we need to detect differentially expressed genes across samples but we also need to visually understand the changes in gene expression. That's why we have 

**1-** MA plot 


**2-** p-value distributions


**3-** Heatmaps and/or volcano plots



### MA plot

An MA plot facilitates our understanding of expression changes in conditions/samples. This displays the global view of the relationship between the expression change of conditions (log ratios, M), the average expression strength of the genes (average mean, A), and the ability of the algorithm to detect differential gene expression.
Similar to an MA plot, edgeR includes the **"plotMD"** function which displays the log2-fold change on the y-axis and the average log2-counts per million (logCPM) on the x-axis. For a legible comparison, I colored significantly upregulated genes red and the downregulated ones blue: 

```R
dge_plot<-plotMD(et,hl.col=c("firebrick","steelblue"),main = "MA Plot: logFC vs. logCPM (OGU1 vs PY79)",cex.main=1)
abline(h = c(-log2FC,log2FC),col="grey",lty=2) #log2FC threshold (e.g.: abs(log2FC>=1))
abline(h=0,col="black",lwd=2)
```

<img width="581" height="556" alt="image" src="https://github.com/user-attachments/assets/3a2d6fdb-d844-40c4-b0e0-9dcd11b73ae6" />

### p-value distributions

Displaying the distribution of genes that are significantly differentially expressed:

```R
# Create histogram for p-value distributions

pval_hist<- hist(dge_results$PValue, col = "skyblue2",ylim = c(0,2400),xlab="p-values",main = "Histogram of p-values for OGU1 vs PY79")
```

<img width="600" height="300" alt="image" src="https://github.com/user-attachments/assets/fc575b29-36f5-4641-b829-20611e29f4c7" />

Well... Almost all of the genes in the dge_results dataset is significantly differentially expressed. 😅

### Heatmaps/Volcano plots

Heatmaps are commonly used to visualize RNA-Seq results where the expression of genes across the samples can be displayed. Similarly, volcano plots are also used to show the results of RNA-seq or other omics experiments. The difference between these two plots lies in the way data is represented: A volcano plot is a type of scatterplot that shows statistical significance (P value) versus magnitude of change (fold change). It allows for a rapid visual identification of genes with large fold changes that are also statistically significant. These may be the most biologically significant genes. 


In a volcano plot, the most upregulated genes are towards the right, the most downregulated genes are towards the left, and the most statistically significant genes are towards the top.


I used a heatmap to visualize the 100 most differentially expressed genes (50 upregulated, 50 downregulated). I chose a purple palette merely for aesthetic reasons; however, the darker the color is, the more the expression.

```R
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
custom_colors <- colorRampPalette(purples_colors)(100)  # Interpolate to 100 colors - 100 shades of purple 

my_heatmap<-pheatmap(top_100_matrix,color = custom_colors,fontsize_row=8,labels_col= c("PY79","OGU1"),cluster_rows = TRUE,cluster_cols = TRUE,cellheight = 9.5,width=6, height=12, main= "Normalized counts for the most differentially expressed 100 genes in PY79 vs OGU1", border_color = "grey")

```

The heatmap is available at the [Results](https://github.com/meltemktn/Bsub-omics/tree/main/Results) folder.

I made a volcano plot to further visualize the differences in gene expression:

```R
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


```

<img width="597" height="566" alt="image" src="https://github.com/user-attachments/assets/105bda25-5d31-4431-8e8e-4a8366068b32" />


