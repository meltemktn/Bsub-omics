## Part IV: Functional enrichment analysis of differentially expressed genes

Now that differentially expressed genes are detected, it is time to identify the biological processes, functions and pathways that are likely impacted under the absence of bacilysin production. What we want to know is that whether these genes are enriched transcripts of genes which belong to more common or specific categories (i.e., whether these genes are overrepresented in certain processes/functions/pathways). For this purpose and for convenience, I decided to use the **"STRINGdb"** package for a comprehensive enrichment analysis, as well as network visualization representing the association between genes.


The ontology for PY79 is not available in STRING-DB. However, one can simply go for _B. subtilis_ 168, which is an ancestral strain of _B. subtilis_ PY79. The species code for _B. subtilis_ 168 in STRING-DB is 224308.


Here is how I did the enrichment and cluster visualization: 

```R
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

```


