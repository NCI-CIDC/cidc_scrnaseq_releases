log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

library(Seurat)
library(dplyr)
library(kableExtra)
library(cowplot)
library(ggplot2)
library(patchwork)
library(stringr)

source(snakemake@params$functions)

sample <- readRDS(snakemake@input$rds)
Assays(sample)
sample

## Set metadata for the sample
metadata <- read.csv(snakemake@input$metadata, header=TRUE, stringsAsFactors=FALSE)
print(metadata)
if (nrow(metadata) > 0) {
    metadata <- metadata %>% filter(samid == snakemake@params$sample)
} else { ## Handle cases when no additional metadata was defined
    metadata <- data.frame(samid=snakemake@params$sample)
}
print(metadata)

## Create run parameters table
parameter <- data.frame(
    Parameter = c("Perform SCTransform normalization",
                  "Remove doublets",
		  "Remove HLA, IGH, IGK, and IGL genes",
		  "Remove mitochondrial genes",
		  "Remove ribosomal genes",
		  "Remove hemoglobin genes",
		  "Annotate with Azimuth reference",
		  "Annotate with Tabula Sapiens reference",
		  "Annotate with custom reference",
		  "Filter by cell type quality score",
		  "Subset specific cell type genes"),
    Value = c(snakemake@params$sctransform,
	      snakemake@params$remove_doublet,
	      snakemake@params$hla_ig,
	      snakemake@params$mt,
	      snakemake@params$rb,
              snakemake@params$hb,
	      snakemake@params$azimuth,
	      snakemake@params$ts,
	      snakemake@params$custom,
	      snakemake@params$filter,
	      snakemake@params$subset)
)

## Display the parameters/options if the filter by cell type quality scores is set to "TRUE"
if (snakemake@params$filter == "TRUE") {
     filter.ref <- ref_return(snakemake@params$filter_ref)
     filter.params.header <- "Cell type quality score filtering parameters"
     filter.params <- data.frame(
         Parameter = c("Cell type quality score cutoff",
                       "Reference",
		       "Annotation category/level:"),
         Value = c(snakemake@params$filter_score,
		   filter.ref,
		   snakemake@params$filter_lvl)
     )
} else {
    filter.params.header <- NULL
    filter.params <- NULL
}

## Display the cell types that were subset if subset is set to "TRUE"
if (snakemake@params$subset == "TRUE") {
    subset.ref <- ref_return(snakemake@params$ref)
    subset.params.header <- "Cell type subsetting parameters"
    subset.params <- data.frame(
        Parameter = c("Cell type(s) to subset",
	              "Reference",
	              "Annotation category/level:"),
	Value = c(snakemake@params$type,
		  subset.ref,
		  snakemake@params$lvl)
    )
} else {
    subset.params.header <- NULL
    subset.params <- NULL
}

## Display message about annotation_postprocessing module output that provides more detail
if (snakemake@params$filter == "TRUE" || snakemake@params$subset == "TRUE") {
    annot.postprocess.msg <- paste(
        "NOTE: Refer to the annotation postprocessing output TXT file for more details.",
        "There are cases when cell type quality score filtering and/or cell type subsetting are NOT",
	"performed even when they are set to TRUE in the config.yaml.")
} else {
    annot.postprocess.msg <- NULL
}

## Read in the amount of cells for Seurat object pre- and post- filtering.
ncell.pre <- readLines(snakemake@input$qc_ncell_pre)
print(ncell.pre)
ncell.post <- ncol(sample)
print(ncell.post)

## QC plot for post-filtering
qc.a <- VlnPlot(sample, features=c("nFeature_RNA", "nCount_RNA", "percent.mt.filtered",
	        "percent.rb.filtered","percent.hb.filtered"), ncol=5, group.by="orig.ident",
		pt.size=0, cols="cornflowerblue", assay="RNA") & theme(plot.title=element_text(size=10))
qc.b <- FeatureScatter(sample, feature1="nCount_RNA", feature2="nFeature_RNA",
			   group.by="orig.ident", pt.size=0.5, cols="cornflowerblue")
qc.plot <- ggdraw() +
	   draw_plot(qc.a, x=0, y=1/2, width=1, height=1/2) +
	   draw_plot(qc.b, x=0, y=0, width=1, height=1/2)

ggsave(snakemake@output$qc, plot=qc.plot, bg="white")

## Doublet detection plot
doublet.header <- "Doublet Detection"
if (snakemake@params$remove_doublet == "TRUE") {
    doublet.message <- paste("The plot is a UMAP visualization highlighting the detected doublets",
			     "within the sample dataset. These doublets were subsequently removed",
			     "from the data.")
} else {
    doublet.message <- paste("The plot is a UMAP visualization highlighting the detected doublets",
			     "within the sample dataset. These doublets were not removed from the",
			     "data.")
}

## Density cell quality score plot
if (snakemake@params$filter == "TRUE" &
    (snakemake@params$azimuth == "TRUE" ||
     snakemake@params$ts == "TRUE" ||
     snakemake@params$custom == "TRUE")) {
    density.header <- "Cell type prediction quality density plot"
    density.message <- "The plot represents the distribution of cell quality scores. The red line indicates the cutoff score."
    density.plot <- snakemake@input$density_plot
} else {
    density.header <- NULL
    density.message <- NULL
    density.plot <- NULL
}

## Heatmap plot
## TODO: Might need to make this an option specifically for the heatmap report section in the config
## Refers to line 794
if (snakemake@params$sctransform == "TRUE") {
    markers <- FindAllMarkers(sample, only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25, assay="SCT")
} else {
    markers <- FindAllMarkers(sample, only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25, assay="RNA")
}

top5 <- markers %>% group_by(cluster) %>% top_n(n=5, wt=avg_log2FC)
feat.hm <- top5$gene

if (snakemake@params$sctransform == "TRUE") {
    sample <- ScaleData(sample, verbose=FALSE, assay="SCT", features=feat.hm)
    heatmap.plot <- DoHeatmap(sample, features=feat.hm, assay="SCT", slot="scale.data")
} else {
    sample <- ScaleData(sample, verbose=FALSE, assay="RNA", features=feat.hm)
    heatmap.plot <- DoHeatmap(sample, features=feat.hm, assay="RNA", slot="scale.data")
}

ggsave(snakemake@output$heatmap, plot=heatmap.plot)

## Azimuth cell type annotation plots
if (snakemake@params$azimuth == "TRUE") {
    ## Sepcify the reference argument used for RunAzimuth()
    azimuth.ref <- snakemake@params$azimuth_ref
    azimuth.lvl <- snakemake@params$azimuth_lvl
    ## Read in levels previously identified in the Azimuth module
    azimuth.lvls <- readLines(snakemake@input$azimuth_txt, n=1)
    azimuth.lvls <- unlist(strsplit(azimuth.lvls, ",\\s*"))
    azimuth.a <- create_dimplot(sample, azimuth.lvls[1])
    ggsave(snakemake@output$azimuth_a, plot=azimuth.a)
    azimuth.a <- snakemake@output$azimuth_a
    ## If there is more than one level, plot the first 2 levels listed
    if (length(azimuth.lvls) > 1) {
        azimuth.b <- create_dimplot(sample, azimuth.lvls[2])
        ggsave(snakemake@params$azimuth_b, plot=azimuth.b)
	azimuth.b <- snakemake@params$azimuth_b
    } else {
        azimuth.b <- NULL
    }
    azimuth.message <- paste0(
        "Cell type annotation was performed using Azimuth with annotation ",
	"level(s): ", azimuth.lvl, ". The reference was set to ",
	azimuth.ref, ". Only the first two annotation levels were used for ",
	"plotting if more than two levels were provided.")
} else {
    azimuth.a <- NULL
    azimuth.b <- NULL
    azimuth.message <- paste0(
        "Cell type annotation was NOT performed using Azimuth, as the run ",
	"parameters were configured to exclude this step.")
}

## Tabula Sapiens cell type annotation plots
if (snakemake@params$ts == "TRUE") {
    ## Read in the reference type identified in the Tabula Sapiens module
    ts.txt <- readLines(snakemake@input$ts_txt, n=2)
    ts.ref <- ts.txt[-1]
    ts.ref <- gsub("_", " ", ts.ref)
    ts.lvl <- snakemake@params$ts_lvl
    ## Read in categories/levels identified in the Tabula Sapiens module
    ts.lvls <- ts.txt[1]
    ts.lvls <- unlist(strsplit(ts.lvls, ",\\s*"))
    ts.a <- create_dimplot(sample,ts.lvls[1])
    ggsave(snakemake@output$ts_a, plot=ts.a)
    ts.a <- snakemake@output$ts_a
    ## If there is more than one annotation category/level, plot the first two
    print(length(ts.lvls))
    if (length(ts.lvls) > 1) {
        ts.b <- create_dimplot(sample, ts.lvls[2])
        ggsave(snakemake@params$ts_b, plot=ts.b)
	ts.b <- snakemake@params$ts_b
    } else {
        ts.b <- NULL
    }
    ts.message <- paste0(
        "Cell type annotation was performed using the Tabula Sapiens ",
	 ts.ref, " reference with annotation categories (or category): ",
	 ts.lvl, ". Only the first two annotation categories were used ",
	 "for plotting if more than two catgories were provided.")
} else {
    ts.a <- NULL
    ts.b <- NULL
    ts.message <- paste0(
        "Cell type annotation was NOT performed using a Tabula Sapiens ",
        "reference, as the run parameters were configured to exclude this step.")
}

## Custom cell type annotation plots
if (snakemake@params$custom == "TRUE") {
    ## Read in the reference type identified in the custom module
    custom.lvls <- readLines(snakemake@input$custom_txt, n=1)
    custom.lvl <- gsub("\\bcustom_", "", custom.lvls)
    custom.lvls <- unlist(strsplit(custom.lvls, ",\\s*"))
    ## Remove "custom_" from the beginning of the annotation category
    custom.a <- create_dimplot(sample, custom.lvls[1])
    ggsave(snakemake@output$custom_a, plot=custom.a)
    custom.a <- snakemake@output$custom_a
    if (length(custom.lvls) > 1) {
        custom.b <- create_dimplot(sample, custom.lvls[2])
	ggsave(snakemake@params$custom_b, plot=custom.b)
	custom.b <- snakemake@params$custom_b
    } else {
        custom.b <- NULL
    }
    custom.message <- paste0(
        "Cell type annotation was performed using a custom reference ",
	"with annotation categories (or category): ", custom.lvl, ". ",
	"Only the first two annotation categories were used ",
	"for plotting if more than two catgories were provided.")
} else {
    custom.a <- NULL
    custom.b <- NULL
    custom.message <- paste0(
        "Cell type annotation was NOT performed using a custom reference, ",
	"as the run parameters were configured to exclude this step.")
}

## Have to set the working directory to the "report" directory or else
## knitr::spin will use the current working directory (PREDIR) and place
## the final report HTML there
setwd(snakemake@params$dir)

## Generate report
test.knit <- file.copy(snakemake@params$report_template, snakemake@output$r)
knitr::spin(snakemake@output$r, knit=TRUE)
