log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

library(Seurat)
library(DoubletFinder)
library(dplyr)
library(ggplot2)

options(future.globals.maxSize = 100000 * 1024^2)
print(getOption("future.globals.maxSize"))

## Set working directory to PREDIR/doublet_detection/{sample}/
## DoubletFinder will produce a BCmvn distribution plot in the working
## directory that cannot be renamed.
## Refer to https://github.com/chris-mcginnis-ucsf/DoubletFinder/issues/149
setwd(snakemake@params$wd)

## Load the Seurat object from the RDS
sample <- readRDS(snakemake@input$rds)

Assays(sample)
sample
head(sample@meta.data, 10)

## pK identifcation (no ground-truth)
if (snakemake@params$sctransform == "TRUE") {
    sweep.res.list <- paramSweep(sample, PCs=1:10, sct=TRUE)
} else {
    sweep.res.list <- paramSweep(sample, PCs=1:10, sct=FALSE)
}
sweep.stats <- summarizeSweep(sweep.res.list, GT=FALSE)
bcmvn <- find.pK(sweep.stats)
print(bcmvn)

## Identify optimal pK, which is the max of the biomodality coefficient (BCmvn) distribution
optimal.pk <- bcmvn %>%
    dplyr::filter(BCmetric == max(BCmetric)) %>%
    dplyr::select(pK)
optimal.pk <- as.numeric(as.character(optimal.pk[[1]]))
print(optimal.pk)

## Create plot of BCmvn distribution with labeled axis
pK <- as.numeric(as.character(bcmvn$pK))
BCmetric <- bcmvn$BCmetric
png(snakemake@output$bcmvn, width=800, height=600)
par(mar=c(5,4,4,8) + 1, cex.main=1.2, font.main=2)
plot(x=pK, y=BCmetric, pch=16, type="b", col ="blue", lty=1)
abline(v=optimal.pk, lwd=2, col="red", lty=2)
title("BCmvn Distribution")
text(optimal.pk, max(BCmetric), optimal.pk, pos=4, col="red")

## Close the device
dev.off()

## Estimate the doublet rate based on the number of cells in the dataset
if (snakemake@params$rate == "estimate") {
    doublet.estimator <- length(colnames(sample))*0.00078/100
    nExp_poi <- round(doublet.estimator*length(colnames(sample)))
    cat("The doublet rate was estimated.\n")
} else { ## Doublet rate is provided in the config.yaml
    nExp_poi <- round((snakemake@params$rate/100)*nrow(sample@meta.data))
    print((snakemake@params$rate/100))
    cat("The doublet rate was provided in the config.yaml.\n")
}

print(nExp_poi)

## Generate column names for pANN results
pANN <- paste("pANN", "0.25", optimal.pk, nExp_poi, sep="_")
pANN.class <- paste("DF.classifications", "0.25", optimal.pk, nExp_poi, sep="_")
print(pANN)
print(pANN.class)

## Run DoubletFinder
if (snakemake@params$sctransform == "TRUE") {
    sample <- doubletFinder(sample, PCs=1:10, pN=0.25, pK=optimal.pk, nExp=nExp_poi, reuse.pANN=FALSE, sct=TRUE)
    head(sample@meta.data, 10)
} else {
    sample <- doubletFinder(sample, PCs=1:10, pN=0.25, pK=optimal.pk, nExp=nExp_poi, reuse.pANN=FALSE, sct=FALSE)
    head(sample@meta.data, 10)
}

## Rename doublet classification column
names(sample@meta.data)[colnames(sample@meta.data) == pANN.class] <- "DoubletFinder"

## Visualize doublets in dataset
plot <- DimPlot(object=sample, group.by="DoubletFinder", pt.size=1.5, raster=FALSE, repel=TRUE)
ggsave(snakemake@output$plot, plot=plot)

## Print number of doublets present in the Seurat object
doublet_cells <- rownames(sample@meta.data[sample@meta.data[["DoubletFinder"]]=="Doublet",])
print(length(doublet_cells))

## Remove doublets identified in the Seurat object if specified
if (snakemake@params$remove_doublet == "TRUE") {
    Idents(sample) <- sample@meta.data[["DoubletFinder"]]
    sample <- subset(sample, idents="Singlet")
}

## Print number of doublets present in the Seurat object
doublet_cells <- rownames(sample@meta.data[sample@meta.data[["DoubletFinder"]]=="Doublet",])
print(length(doublet_cells))

head(sample@meta.data)
Assays(sample)
sample

## Save data
saveRDS(sample, file=snakemake@output$rds)
