log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

library(Seurat)
library(ggplot2)
library(cowplot)

## Load the normalized Seurat object from the RDS
sample <- readRDS(snakemake@input$rds)
Assays(sample)
sample

## Print cell cycle marker genes for S phase and G2/M phase
print(cc.genes.updated.2019$s.genes)
print(cc.genes.updated.2019$g2m.genes)

rownames(sample)
## This param should typically be set to TRUE. The option to skip this step was added for the synthetic validation data.
if (snakemake@params$cell_cycle_score == "TRUE") {
    ## Perform cell cycle scoring using predefined S phase and G2/M phase gene sets
    ## Some samples crash at this step, so it is placed in a try statement
    ## Refer to https://github.com/satijalab/seurat/issues/1181#issue-415260625
    try({sample <- CellCycleScoring(sample, s.features=cc.genes.updated.2019$s.genes,
				    g2m.features=cc.genes.updated.2019$g2m.genes,
				    set.ident=TRUE)}, silent=F)

    ## Visualize the distribution of the selected cell cycle markers across cells
    plot1 <- RidgePlot(sample, features=c(snakemake@params$gene1, snakemake@params$gene2, snakemake@params$gene3, snakemake@params$gene4), ncol=2)

    ## Run PCA on cell cycle genes
    #sample <- RunPCA(sample)
    #plot2 <- DimPlot(sample, reduction="pca")

    ## Save plots
    ggsave(snakemake@output$ridgeplot, plot=plot1)
    #ggsave(snakemake@output[[2]], plot=plot2)
} else {
    cat("Cell cycle scoring was NOT performed. Plotting was NOT performed.")
}

head(sample@meta.data)
Assays(sample)
sample

## Save data
saveRDS(sample, file=snakemake@output$rds)
