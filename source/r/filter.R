log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

library(Seurat)
library(ggplot2)
library(cowplot)

## Filter based on min.cells and min.features 
sample <- readRDS(snakemake@input[[1]])
Assays(sample)
sample

#sample <- CreateSeuratObject(counts=sample, project=snakemake@params[[1]], min.cells=snakemake@params[[2]], min.features=snakemake@params[[3]])

## Print params for subsetting
print(snakemake@params$sample)
print(snakemake@params$nfeature_max)
print(snakemake@params$nfeature_min)
print(snakemake@params$ncount_min)
print(snakemake@params$mt_max)

all.genes <- rownames(sample)
remove.genes <- character(0)
## Remove HLA, IGK, IGH, and IGL genes from Seurat object
if (snakemake@params$hla_ig == "TRUE") {
    remove.genes <- c(remove.genes, all.genes[grepl("^[Ii][Gg][Hh]", all.genes) &
		      !grepl("^IGHMBP", all.genes) |
	              grepl("^[Ii][Gg][Kk]", all.genes) |
		      grepl("^[Ii][Gg][Ll]", all.genes) |
		      grepl("^[Hh][Ll][Aa]", all.genes)])
}

## Remove mitochondrial genes from Seurat object
if (snakemake@params$mt == "TRUE") {
    remove.genes <- c(remove.genes, all.genes[grepl("^MT-", all.genes)])
}

## Remove ribosomal genes from Seurat oject
if (snakemake@params$rb == "TRUE") {
    remove.genes <-c(remove.genes, all.genes[grepl("^[Rr][Pp][Ss]", all.genes) |
		     grepl("^[Rr][Pp][Ll]", all.genes)])
}

## TODO: 11/21/2024: Confirmed with Max Shestov that "^HB-" is "^HB[^(P)]"
## Remove hemoglobin genes from Seurat object
if (snakemake@params$hb == "TRUE") {
    remove.genes <- c(remove.genes, all.genes[grepl("^HB[^(P)]", all.genes)])
}

print(all.genes)
print(remove.genes)
if (length(remove.genes) > 0) {
    sample <- sample[all.genes[!all.genes %in% remove.genes],]
}

sample

## Original parameters
## Subset object using nFeature_RNA, nCount_RNA, and percent.mt
#sample <- subset(sample, subset = nFeature_RNA < snakemake@params[[2]] &
#			nFeature_RNA > snakemake@params[[3]] &
#			nCount_RNA > snakemake@params[[4]] &
#			percent.mt < snakemake@params[[5]])

## Researched parameters
sample <- subset(sample, subset = nFeature_RNA > snakemake@params$nfeature_min &
			                        nFeature_RNA < snakemake@params$nfeature_max &
						nCount_RNA < snakemake@params$ncount_max &
						percent.mt < snakemake@params$mt_max)

sample

## Obtain QC stats for mitochondrial, ribosomeal, and hemoglobin genes after filtering
sample[['percent.mt.filtered']] <- PercentageFeatureSet(sample, pattern = "^MT-")
## TODO: 11/21/2024 Confirmed with Max Shestov that "^RPS|RPL" should be "^[Rr][Pp][Ss]|^[Rr][Pp][Ll]"
sample[["percent.rb.filtered"]] <- PercentageFeatureSet(sample, pattern = "^[Rr][Pp][Ss]|^[Rr][Pp][Ll]")
sample[["percent.hb.filtered"]] <- PercentageFeatureSet(sample, "^HB[^(P)]")

## Plot QC stats
plot1 <- VlnPlot(sample, features=c("nFeature_RNA", "nCount_RNA", "percent.mt.filtered", "percent.rb.filtered", "percent.hb.filtered"), ncol=3)
plot2 <- FeatureScatter(sample, feature1="nCount_RNA", feature2="percent.mt.filtered")
plot3 <- FeatureScatter(sample, feature1="nCount_RNA", feature2="nFeature_RNA")
plot4 <- plot_grid(plot2, plot3, ncol=1)

head(sample@meta.data, 10)

## Save plots
ggsave(snakemake@output[[1]], plot=plot1)
ggsave(snakemake@output[[2]], plot=plot4)

## Save filtered data
saveRDS(sample, file=snakemake@output[[3]])
