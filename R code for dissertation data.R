#set working directory
getwd()
setwd("~/Downloads/Biomed/year 3/AP0606/R /R Dissertation data")
getwd()





#load library packages
library(RColorBrewer)
library(pheatmap)
library(BiocManager)
library(DESeq2)
library(rtracklayer)
library(EnhancedVolcano)
library(clusterProfiler)
library(enrichplot)
library(ReactomePA)



#*Reading in the data*

#read in the counts data
filename <- list.files(path = "counts/", pattern = ".counts.txt")
filename

#making a dataframe
SampleID <- gsub(".counts.txt", "", filename)
SampleID
#renaming the samples
SampleID <- c("NEK9_KO_rep1", "NEK9_KO_rep2", "NEK9_KO_rep3", "NEK9_WT_rep1", "NEK9_WT_rep2", "NEK9_WT_rep3")
SampleID

#create vectors which relate to the treatment and cell type
CellType <- c(rep("KO", 3,), rep("WT", 3))
CellType

#make our dataframe and display it's content in a table
sampleTable <- data.frame(SampleID, filename, CellType)
sampleTable

#use this table to import our files and create a summerisedExperiment (se) object
se <- DESeqDataSetFromHTSeqCount(sampleTable, directory = "counts/", design = ~CellType )
se

#check the metadata is correct
colData(se)

#examine the rows and columns of the se dataset
head(rownames(se))
head(colnames(se))

#remove the .number version numbers on these IDs, before moving forward
rownames(se) <- gsub("\\.\\d+$", "", rownames(se), perl = TRUE )
head(rownames(se))






#*Transforming se to a DESeq dataset (dds)*

# Create the DESeq dataset
dds <- DESeqDataSet(se, design = ~CellType)

# Check contents
dds

# Set the reference conditions in the design
dds$CellType <- as.factor(dds$CellType)
dds$CellType <- relevel(dds$CellType, ref = "WT")






#*Running the main DESeq method*
dds <- DESeq(dds)






#*Quality control*
rld <- rlog(dds, blind=TRUE)





#*PCA plot*
plotPCA(rld, intgroup=c("CellType"))






#*Sample distance matrix and plot*

# measure sample distances using the rld object
sampleDists <- dist(t(assay(rld)))
# Convert to matrix
sampleDistMatrix <- as.matrix(sampleDists)
# Label the matrix
rownames(sampleDistMatrix) <- paste(rld$CellType, sep="-")
colnames(sampleDistMatrix) <- paste(rld$CellType, sep="-")
# Make some colours for plotting
colors <- colorRampPalette( rev(brewer.pal(9, "PuRd")) )(255)
# Use pheatmap function to draw a heatmap
pheatmap(sampleDistMatrix,
         clustering_distance_rows=sampleDists,
         clustering_distance_cols=sampleDists,
         col=colors)





#*Differential expression analysis (DE)*

res <- results(dds, contrast = c("CellType", "KO", "WT" ))

# Also make the Log Fold Change Shrinkage data set, this is useful for some visualisations and use in ranking
# apeglm nees to use a coef, but coefs are wrong from resultsNames(dds)
resLFC <- lfcShrink(dds, contrast = c("CellType", "KO", "WT" ), type="ashr")





#*MA plots*
plotMA(res, alpha = 0.05)

#improve on this plot

# For WT samples
plotMA(res, alpha = 0.05, ylim = c(-6,6), main = "MA plot")
abline(h = 1, col = "blue")
# Note you need to use > arrow to get the abline to work, stepping otherwise causes a closed plot issue
abline(h = -1, col = "blue")





#*DE results*

res

# Check how many genes have NA as padj
# is.na returns TRUE for each NA value, since these evaluate to 1 and FALSE to
# 0 sum will return the total
sum(is.na(res$padj))

#remove these, and save the result to a new object
res_2 <- res[!is.na(res$padj), ]





#* Obtaining annotation for our genes*

# Make gene ID to name annotation for use later
# Note under windows this file will be placed into a dir with the same name uncomment this line:
# gencodev49 <- readGFF("gencode.human.v49.fixed.gtf")
gencodev49 <- readGFF("gencode.human.v49.fixed.gtf")
gencodev49

# Check our colnames
colnames(gencodev49)
# Filter so only have genes
gencodev49 <- gencodev49[gencodev49$type == "gene", ]
# Remove version numbers on geneId
gencodev49$gene_id <- gsub("\\.\\d+$", "", gencodev49$gene_id, perl = TRUE)
anno <- gencodev49[, c("gene_id", "gene_name", "gene_type")]
anno





# *Merging the annotation into our dataframe*

# Convert to a classic dataframe as output is not the standard data.fame but a DataFrame
res_2 <- as.data.frame(res_2)

# Add a coloumn of gene IDs using column bind (cbind)
res_2 <- cbind(rownames(res_2), res_2)
# Remove old rownames
rownames(res_2) <- NULL

# Fix 1st col name
colnames(res_2)[1]
colnames(res_2)[1] <- "gene_id"

# check output
res_2

# Merge in our annotation (changing col ordering)
res_2 <- merge(res_2, anno)[,c(1,8,9,2:7)]
res_2

# Order by log2FC
res_2 <- res_2[order(abs(res_2$log2FoldChange), decreasing = TRUE), ]
res_2

#Finally we should consider removing the genes which were not significant to an FDR corrected p-value of 0.05

res.sig <- res_2[res_2$padj <= 0.05, ]
res.sig <- res.sig[abs(res.sig$log2FoldChange) >= log2(1.5), ]
res.sig

#work out how many genes were removed in that last step,How many deferentially expressed genes are with left with for the WT cell type?
nrow(res_2)
nrow(res.sig)
nrow(res_2) - nrow(res.sig)





# *Saving our table of results to a .csv file*

# Export filtered dataset
write.csv(res.sig, file = "Filtered_DE.csv", quote = FALSE, row.names = FALSE)
dim(res.sig)






#Lets also do the same processing for the LFC dataset, which has shrunken log2 fold-change

# Remove NAs where FDR correction did not work
resLFC_2 <- resLFC[!is.na(resLFC$padj), ]

# Convert to a classic dataframe as output is not the standard data.fame but a DataFrame
resLFC_2 <- as.data.frame(resLFC_2)

# Add a coloumn of gene IDs using column bind (cbind)
resLFC_2 <- cbind(rownames(resLFC_2), resLFC_2)

# Remove old rownames
rownames(resLFC_2) <- NULL

# Fix 1st col name
colnames(resLFC_2)[1] <- "gene_id"

# Merge in our annotation (changing col ordering)
resLFC_2 <- merge(resLFC_2, anno)[,c(1,7,8,2:6)]

# Order by log2FC
resLFC_2 <- resLFC_2[order(abs(resLFC_2$log2FoldChange), decreasing = TRUE), ]

# Filter by FDR corrected p-value <= 0.05
resLFC_2.sig <- resLFC_2[resLFC_2$padj <= 0.05, ]

#filter by lfc 
resLFC_2.sig <- resLFC_2.sig[abs(resLFC_2.sig$log2FoldChange) >= log2(1.5), ]


# Export full dataset
write.csv(resLFC_2, file = "LFCS_DE.csv", quote = FALSE, row.names = FALSE)




#*A heatmap of the top 20 DE genes*

res.sig

#Next extract the IDs, because count data is not normally distributed it won't make a good plot instead we are going to use rlog transformed data again. 

# Extract top 20 gene IDs
top20 <- res.sig$gene_id
# We use the dds object again we made from the counts for rlog transformation
rld2 <- rlog(dds, blind=FALSE)
# Next we jave tp extrac a matrix of values suing the assay() function - this is part of DESeq2
plot_matrix <- assay(rld2)
# Make a index to subset our matrix for plotting
top20idx <- rownames(plot_matrix) %in% top20

#*now going to use the library pheatmap (Pretty heatmap)*

# Simple plot
pheatmap(plot_matrix[top20idx,])

#The following will give you a design data frame from your analysed dds object:

design <- as.data.frame(colData(dds))



#The following code will allow you to extract gene names in the same order as the input matrix to pheatmap:
  
# Make a data frame of gene IDs vs Names with type too
GeneName_df <- anno[anno$gene_id %in% rownames(plot_matrix[top20idx,]), ]
# Re order (so same as plot_matrix[top20idx]) i.e. by gene_id
GeneName_df <- GeneName_df[order(GeneName_df$gene_id), ]



# Plot with gene/ feature names and cell type annotation

# Make a data frame of gene IDs vs Names with type too
GeneName_df <- anno[anno$gene_id %in% rownames(plot_matrix[top20idx,]), ]
# Re order (so same as plot_matrix[top20idx]) i.e. by gene_id
GeneName_df <- GeneName_df[order(GeneName_df$gene_id), ]
# Make data frame for annotation columns on heatmap
anno_df <- as.data.frame(colData(dds)[,c("CellType")])
colnames(anno_df) <- c("Cell Type")
pheatmap(plot_matrix[top20idx,], fontsize_row = 1, labels_row = GeneName_df$gene_name, scale = "row")




#*A volcano plot*

#Traditionally, gene expression results are presented as a volcano plot, with Y -log10 FDR corrected p-value Vs X log2FC
#A basic plot of this type can be produced with:
  
plot(res_2$log2FoldChange, -log10(res_2$padj))




# Make a vector of colours, here we use the ifelse on a conditional
cols <- ifelse(res_2$padj <= 0.05 & abs(res_2$log2FoldChange) >= log2(1.5), "red", "black")

# Plot our volcano, using ylim, xlim and cols to change range of plot, along with xlab, ylab and main to change labels
plot(res_2$log2FoldChange, -log10(res_2$padj), ylim = c(0,45), xlim = c(-10,10), col = cols, xlab = "log2 Fold Change", ylab = "-log10 p-value (FDR)", main = "WT Vs KO")

# But in lines with abline
abline(h = -log10(0.05), col = "blue", lty = 2)
abline(v = -log2(1.5), col = "blue", lty = 2)
abline(v =  log2(1.5), col = "blue", lty = 2)




#*Even better we can use the package EnhancedVolcano to produce some fancy ggplot2 plots with gene names labelled*


# Lets use EnhancedVolcano
#EnhancedVolcano(res_2, lab = resWT_2$gene_name, title = "WT: Treated Vs Untreated", legendPosition = "bottom", x = "log2FoldChange", y = "padj")





#*Lets see if the lfc shrunk datasets produce better plots*


# Lets use EhnahcnedVolcano
EnhancedVolcano(resLFC_2, FCcutoff = 1.5, lab = resLFC_2$gene_name, title = "WT Vs KO", legendPosition = "bottom", x = "log2FoldChange", y = "padj")





#*Next can we do some pathway analysis using ranked gene lists. We are going to use the clusterProfiler package*

# NEW for 2024 and to end of script #
library(clusterProfiler)

# Lets get our significant genes from our WT experiment
# We will use a Log2 Fold Change shrunk dataset for this, which helps with a
# ranked analysis. See lines 259 for the generation of the input object here.

# We will also select genes that are up regulated with a log2FoldChange > 1
resLFC_2.sig_up <- resLFC_2.sig[abs(resLFC_2.sig$log2FoldChange) > log2(1.5), ]
resLFC_2.sig_up
# How many upregulated genes
nrow(resLFC_2.sig_up)





#Now we need to obtain the gene_ids, and run the enrichment analysis on them, we will just use BP for biological process in this instance, we can also test "MF" for molecular function, and "CC" for cellular compartment.

genesToTest <- resLFC_2.sig_up$gene_id
# To test biological process (can take some time)


#AT THE MOMENT YOU ARE HERE! (13/03/26)
#changed org.Mm.eg.db to org.Hs.eg.db
# ‘org.Hs.eg.db’ is producing this "Error in loadNamespace(name) : there is no package called ‘org.Hs.eg.db’" 
#as suggested on help forum, tried using " BiocManager::install("org.Hs.eg.db") ", ran it again but
#produced 'data frame with 0 columns and 0 rows' and then tried to run next line and got 
#Error in h(simpleError(msg, call)) : error in evaluating the argument 'x' in selecting a method for function 'plot': 'height' must be a vector or a matrix 
#so decided to remove installed pkg using 'remove.packages("org.Hs.eg.db")' and now idk how to proceed :|


GOBPenrichment <- enrichGO(gene = genesToTest, OrgDb = "org.Hs.eg.db", keyType = "ENSEMBL", ont = "BP", pAdjustMethod = "BH" , pvalueCutoff = 0.05)
#in order to replicate the Wnt pathway result we had to relax the p-value cutoff to 0.1, adjusted p value was 0.0659807065, so not significant
#after adjusting line 379 so the L2FC is 1.5 and re-ran everything the canonical Wnt signalling pathway is now 0.046984247

#Next lets convert ouR results to a dataframe and look over the pathways its found in the BP GO ontology
GOBPenrichment.df <- as.data.frame(GOBPenrichment)
View(GOBPenrichment.df)

#We can also use a built in function within clusterProfiler to produce some nice plots of the top 20 or top n pathways in the Gene Ontology (GO) Biological Process ontology
# don't actyally need this line plot(barplot(GOBPenrichment, showCategory = 20)) + ggtitle("WT Vs KO")

#can replicate the result but not statistically significantly 
#Top 70, note you might want to plot these out of the markdown in the Console to get the full details and then use Export to save as a .png or .pdf.
plot(barplot(GOBPenrichment, showCategory = 70)) + ggtitle("NEK9 WT vs NEK9 KO")

#We can also do a few more plots. The Dot plot will also show the count and the adjusted p-value. This nice as it can show the point at which the counts of genes in the pathway start to tail off. You may want to play around with the number plotted.
dotplot(GOBPenrichment, showCategory=30) + ggtitle("WT Vs KO upgregulated genes - GO BP Enrichment Analysis")

#We can also map out overlapping gene sets, the different pathways in the BP ontology, those with overlapping genes tend to cluster together, so that functional modules can be identified
similarity <- pairwise_termsim(GOBPenrichment)
#"emapplot(similarity, showCategory = 30)" not working for me, has to do remove.packages("enrichplot"), then install.packages("enrichplot"), and got "Warning in install.packages :
#package ‘enrichplot’ is not available for this version of R
#A version of this package for your version of R might be available elsewhere,
#see the ideas at
#https://cran.r-project.org/doc/manuals/r-patched/R-admin.html#Installing-packages" 
#going to skip this line as not entirely necessary 


#*Next we can try Gen Set Enrichment Analysis (GSEA) with Go which is a slightly different method*

# First we need to make data frame of gene_id and log2FoldChange from our significant gene list.
gene_id <- resLFC_2.sig$gene_id
log2FoldChange <- resLFC_2.sig$log2FoldChange
gse.df <- data.frame(gene_id,log2FoldChange)
# The method requires a list in a particular format a sorted named vector
geneList <- gse.df[,2]
names(geneList) <- as.character(gse.df[,1])
geneList <- sort(geneList, decreasing = TRUE)



#YOU ARE HERE (20/03/26 13:57)
#tried running line 446, got-Error in gseGO(gene = geneList, OrgDb = "org.Hs.eg.db", keyType = "ENSEMBL",  : 
#could not find function "gseGO"
# Run the analysis
GOBP_GSEA <- gseGO(gene = geneList, OrgDb = "org.Hs.eg.db", keyType = "ENSEMBL", ont = "BP", pAdjustMethod = "BH" )
GOBP_GSEA.df <- as.data.frame(GOBP_GSEA)

#also ran line 451 and got-Error: object 'GOBP_GSEA' not found
# The results here are sorted by enrichment score
GOBP_GSEA.df
View(GOBP_GSEA.df)



#googled the error msg and it said i needed to make sure "clusterprofiler" and "org.Hs.eg.db" were installed, 
#the latter i know is definitely installed as it's now working 
#wanted to check clusterprofiler is loaded so did-library(clusterProfiler)
#got this error-Error: package or namespace load failed for ‘clusterProfiler’ in loadNamespace(j <- i[[1L]], c(lib.loc, .libPaths()), versionCheck = vI[[j]]):
#there is no package called ‘enrichplot’
#ran BiocManager::install("clusterProfiler") and BiocManager::install("enrichplot")
#still getting the same error msgs 
#realised i forgot to run library(clusterProfiler) and library(enrichplot)-oops 
#lines 446.447 and 451 are working now


#*The Ridgeplot will visualize expression distributions of core enriched genes for GSEA enriched categories. It helps us to interpret up/down-regulated pathways. The X axis is log2foldchage p-adjust is by colour. So you can see which pathways are due to down regulated genes*
ridgeplot(GOBP_GSEA)


#We can also do a dot plot as with the last analysis
dotplot(GOBP_GSEA, showCategory=30) + ggtitle("WT Vs KO upgregulated genes - GO BP GSEA")


#We can also plot several diagnostic plots for each gene-set, some papers use these plots. This however requires us to pick a gene set with geneSetID = n, where n is the row number in our results. Note that we are also using the same number to change the title dynamically here too
gseaplot2(GOBP_GSEA, geneSetID = 1, title = GOBP_GSEA$Description[1])


#This plot will be useful to show for a specific gene set that you want to talk about.
#But we can also go one step better and show say the top 4 gene-sets
gseaplot2(GOBP_GSEA, geneSetID = 1:4)

#We can also place p-values too.
gseaplot2(GOBP_GSEA, geneSetID = 1:4, pvalue_table = TRUE)
write.csv(GOBP_GSEA.df, file = "GOBP_GSEA.csv", quote = FALSE, row.names = FALSE)






#*Next we try KEGG pathways. Note it will have to download KEGG pathways for our organism, note "hsa" = Human. We also need to convert our ENSEMLB gene IDs to UNIPROT ID*

# Check for KEGG code
search_kegg_organism("hsa", by="kegg_code")
# Convert our Gene IDs to UNIPROT IDs
UNIPROT_IDs <- bitr(genesToTest, fromType = "ENSEMBL", toType = "UNIPROT", OrgDb = "org.Hs.eg.db")
KEGGenrichment <- enrichKEGG(gene = UNIPROT_IDs$UNIPROT, organism  = "hsa", keyType = "uniprot", pAdjustMethod = "BH")
KEGGenrichment.df <- as.data.frame(KEGGenrichment)
KEGGenrichment.df


#Here the Description field might be the best results.

#YOU ARE HERE NOW!(20/03/26 14:33)
#tried running line 505-worked fine, ran lines 506-508 and got error messages :/
#Error in enrichPathway(gene = EntrezIDs$ENTREZID, pvalueCutoff = 0.05,  :  could not find function "enrichPathway"
#looked the help page and still confused so idk what to do now
#ran library(enrichplot), now it's working
#Next lets look at Reactome pathway over-representation analysis, again you may have a different organism. We first need to convert our genes to NCBI Entrez IDs
EntrezIDs <- bitr(genesToTest, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
reactomeOR <- enrichPathway(gene = EntrezIDs$ENTREZID, pvalueCutoff = 0.05, readable = TRUE, organism = "human", pAdjustMethod = "BH")
reactomeOR.df <- as.data.frame(reactomeOR)
reactomeOR.df




#We can also do a Reactome pathway gene set enrichment analysis too. As this is GSEA we need to also get log2fold changes as well.

# First we need to make data frame of gene_id and log2FoldChange from our significant gene list.
gene_id <- resLFC_2.sig$gene_id
# We will use this later to replace the ENSEMBL IDs in a dataframe
EntrezIDs <- bitr(gene_id, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

# Make a dataframe
log2FoldChange <- resLFC_2.sig$log2FoldChange
gse.df <- data.frame(gene_id,log2FoldChange)

# Merge in the mapped EntrezIDs
gse.df <- merge(gse.df, EntrezIDs, by.x = "gene_id", by.y = "ENSEMBL")[,c(3,2)]


# The method requires a list in a particular format a sorted named vector
geneList <- gse.df[,2]
names(geneList) <- as.character(gse.df[,1])
geneList <- sort(geneList, decreasing = TRUE)

# Run GSE analysis
set.seed(42)
#YOU ARE HERE!(20/03/26 15:08)
#ignore the lines below
reactomeGSEA <- gsePathway(geneList, pvalueCutoff = 0.05, pAdjustMethod = "BH", organism = "human", verbose = FALSE)
# Convert to data.frame
reactomeGSEA.df <- as.data.frame(reactomeGSEA)
reactomeGSEA.df
#don't need to do the above few lines as the df is empty


# don't need to do this line gseaplot2(reactomeGSEA, geneSetID = 3, title = reactomeGSEA$Description[3])

# don't need to do thsi line either as the plot is also empty ridgeplot(reactomeGSEA)


#Seems like only two pathways are the result of up-regulated genes here. So we can plot both of them, seems like the two are somewhat linked. We can confirm this by looking for overlap in the various gene sets.
similarity <- pairwise_termsim(reactomeGSEA)
#the line below does produce a plot but may need some tweaking as doesn't show the 'canonical Wnt signaling pathway'
emapplot(similarity, showCategory = 30)

#This would seem to be the case.
#Lets try looking at the stats for these two as well.
#prodcuces an error msg so might not bother-Error in if (abs(max.ES) > abs(min.ES)) { : 
#missing value where TRUE/FALSE needed
# don't need to do this, the data frame is empty aka no significant pathways here-gseaplot2(reactomeGSEA, geneSetID = c(3,17))


#Finally we can plot the GeneRatio and p.adjust values along with count of genes for the top 30 gene sets.

#prodcuces an error msg so might not bother with this either0-Error in `$<-.data.frame`(`*tmp*`, ".sign", value = "activated") : 
#replacement has 1 row, data has 0
#Warning message:
#  In fortify(object, showCategory = showCategory, split = split) :
#  Arguments in `...` must be used.
#✖ Problematic arguments:
#• showCategory = showCategory
#• split = split
#ℹ Did you misspell an argument name?
dotplot(reactomeGSEA, showCategory=30) + ggtitle("WT Vs KO upgregulated genes - reactome GSEA")






