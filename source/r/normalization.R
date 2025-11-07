log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

library(Seurat)
library(SeuratWrappers)
library(ggplot2)
library(cowplot)

## Resolves error related to future.globals.maxSize.
## Refer to https://github.com/satijalab/seurat/issues/1845
options(future.globals.maxSize = 100000 * 1024^2)
print(getOption("future.globals.maxSize")) 

## Load the filtered Seurat object from the RDS
sample <- readRDS(snakemake@input[[1]])
Assays(sample)
sample

## Perform SCTransform if specified; otherwise, perform default normalization method
if (snakemake@params[[1]] == 'TRUE') {
    sample <- SCTransform(sample, verbose=TRUE)

} else {
    sample <- NormalizeData(sample, verbose=TRUE)
    ## Perform imputation with RunALRA() if specified in the config.yaml
    ## This will need further testing to ensure it is being used correclty
    if (snakemake@params[[2]] == 'TRUE') {
        sample <- RunALRA(sample)
    }
    sample <- FindVariableFeatures(sample, selection.method="vst",
                                   nfeatures=snakemake@params[[3]],
                                   verbose=TRUE)

    ## Normalize the data by centering and scaling gene expression values
    sample <- ScaleData(sample)
}

## Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(sample), 10)

## Plot variable features with and without labels
plot1 <- VariableFeaturePlot(sample)
plot2 <- LabelPoints(plot=plot1, points=top10, repel=TRUE)
plot3 = plot_grid(plot1, plot2, ncol=1)
ggsave(snakemake@output[[2]], plot=plot3)

Assays(sample)
sample

## Save normalized data
saveRDS(sample, file=snakemake@output[[1]])
