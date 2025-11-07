log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

library(Seurat)
library(ggplot2)
library(cowplot)
library(patchwork)

sample <- readRDS(snakemake@input$rds)
Assays(sample)
sample

## Add QC stats for mitochondrial, ribosomal, and hemoglobin gene content 
sample[["percent.mt"]] <- PercentageFeatureSet(sample, pattern="^MT-")
## TODO: 11/21/2024: Confirmed with Max Shestov "^RPS|RPL" should be "^[Rr][Pp][Ss]|^[Rr][Pp][Ll]"
sample[["percent.rb"]] <- PercentageFeatureSet(sample, pattern="^[Rr][Pp][Ss]|^[Rr][Pp][Ll]")
## This might need to be checked that it is excluding the genes correctly
## TODO: 11/21/2024: Confirmed with Max Shestov that ^HB[^(P)] is correct
sample[["percent.hg"]] <- PercentageFeatureSet(sample, pattern="^HB[^(P)]")

## Plot QC stats
plot1 <- VlnPlot(sample, features=c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hg"), ncol=3)
plot2 <- FeatureScatter(sample, feature1="nCount_RNA", feature2="percent.mt")
plot3 <- FeatureScatter(sample, feature1="nCount_RNA", feature2="nFeature_RNA")
plot4 <- plot_grid(plot2, plot3, ncol=1)

## Generate QC plots for the individual report
a1 <- VlnPlot(sample,
	     features=c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hg"),
	     ncol=5, group.by="orig.ident", pt.size=0) & theme(plot.title=element_text(size=14))
b1 <- FeatureScatter(sample, feature1="nCount_RNA", feature2="nFeature_RNA", group.by="orig.ident",
		    pt.size=0.5)
                    ## TODO: Leave in to adjust the legend font size. The CIMAC IDs might get cut
                    ## cut off since their IDs are longer than the test IDs.
                    #+ theme(legend.title=element_text(size=10), legend.text=element_text(size=5))
qc.plot <- ggdraw() + draw_plot(a1, x=0, y=1/2, width=1, height=1/2) +
	             draw_plot(b1, x=0, y=0, width=1, height=1/2)
## Save plots
ggsave(snakemake@output$vln, plot=plot1)
ggsave(snakemake@output$scatter, plot=plot4)
ggsave(snakemake@output$plot, plot=qc.plot, bg="white")

## Write out cell count of Seurat object for individual report
ncell <- length(rownames(sample@meta.data))
write.table(ncell, file=snakemake@output$ncell, row.names=FALSE, col.names=FALSE)

## Save Seurat object
saveRDS(sample, file=snakemake@output$rds)
