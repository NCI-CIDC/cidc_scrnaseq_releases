log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

library(Seurat)

options(Seurat.object.assay.calcn=TRUE)

## If workflow is set to "10x" then read in the 10X directory provided in the config.yaml.
## Otherwise, the STARsolo output will be used to generate the Seurat object.
if (snakemake@params$workflow == "10x") {
    sample <- Read10X(snakemake@input$tenx_dir)
} else {
    sample <- ReadSTARsolo(snakemake@params$dir)
}

seurat.obj <- CreateSeuratObject(counts=sample, project=snakemake@params$sample, min.cells=snakemake@params$min_cells,
				 min.features=snakemake@params$min_features)

## Read in the metadata
metadata.df <- read.csv(snakemake@input$csv, header=TRUE, stringsAsFactors=FALSE)
print(metadata.df)

if (nrow(metadata.df) == 0) {
    cat("No additional metadata was identified.\n")
} else {
    ## Select the metadata row for the current sample
    metadata.sample <- subset(metadata.df, samid==snakemake@params$sample)
    metadata.sample <- merge(seurat.obj@meta.data, metadata.sample, by.x="orig.ident", by.y="samid", all.x=TRUE)
    print(metadata.sample, 10)
    ## Add the metadata columns to the Seurat object
    seurat.obj <- AddMetaData(seurat.obj, metadata=metadata.sample)
    cat("Additional metadata was added to the Seurat object.\n")
}

head(seurat.obj@meta.data, 10)
saveRDS(seurat.obj, file=snakemake@output$rds)
