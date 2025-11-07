log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

library(Seurat)
library(ggplot2)

## Load the Seurat object from the RDS
sample <- readRDS(snakemake@input$rds)
sample

## Set the seeed as the number of samples (SAMID) to process for the batch
seed <- length(snakemake@params$samid)
print(snakemake@params$samid)
print(seed)

## Compute the k.param nearest neighbors
sample <- FindNeighbors(sample, dims=1:10)

## Identify clusters of cells by a shared nearest neighbor (SNN) modularity
## optimization based clustering algorithm
sample <- FindClusters(sample, set.seed(seed), resolution=0.25)

## Generate UMAP of clusters for visualization
plot <- DimPlot(sample, group.by="seurat_clusters", label=TRUE,
		pt.size=1.5, raster=FALSE, repel=TRUE)
ggsave(snakemake@output$png, plot=plot)

head(sample@meta.data, 10)
sample

## Save data
saveRDS(sample, file=snakemake@output$rds)
