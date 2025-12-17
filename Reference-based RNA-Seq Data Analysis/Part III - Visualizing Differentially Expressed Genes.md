## Part III: Visualizing differentially expressed genes

Not only do we need to detect differentially expressed genes across samples but we also need to visually understand the changes in gene expression. That's why we have 

**1-** MA plot 


**2-** p-value distributions


**3-** Heatmaps and/or volcano plots



### **MA plot**

An MA plot facilitates our understanding of expression changes in conditions/samples. This displays the global view of the relationship between the expression change of conditions (log ratios, M), the average expression strength of the genes (average mean, A), and the ability of the algorithm to detect differential gene expression.
Similar to an MA plot, edgeR includes the **"plotMD"** function which displays the log2-fold change on the y-axis and the average log2-counts per million (logCPM) on the x-axis. For a legible comparison, I colored significantly upregulated genes red and the downregulated ones blue: 




