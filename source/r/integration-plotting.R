log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

source(snakemake@params$functions)

library(Seurat)
library(dplyr)
library(ggplot2)
library(cowplot)
library(viridis)

## Load integrated Seurat object from RDS
dataset.integrated <- readRDS(snakemake@input$rds)
head(dataset.integrated@meta.data, 10)

## Filter/Select metadata columns for use in UMAP, percentage, and heatmap plotting
## Returns character vector of the selected metadata columns
selected.metadata <- select_metadata_names(dataset.integrated)
print(selected.metadata)

## Generate lists to hold file paths to output plots.
## List heatmap_plots will get generated from the heatmap_plot function.
umap_plots <- list()
percent_plots <- list()
split_umap_plots <- list()
split_percent_plots <- list()
marker_genes_plots <- list()

## Set the resolution (dpi)
dpi <- 200

###### Cell Type Prediction Scores Distribution Plotting ###############
if (snakemake@params$filter == "TRUE") {
    col.filter <- column_construct(snakemake@params[[5]], snakemake@params[[2]],
				   snakemake@params[[3]], snakemake@params[[6]])
    col.score <- paste0(col.filter, ".score")
    print(col.score)
    col.check <- column_exists(dataset.integrated, col.score)
    print(col.check)
    if (col.check == "TRUE") {
        plot1 <- density_plot(dataset.integrated, col.score, snakemake@params[[7]])
    } else {
        ## Since the column for filtering does not exit, a plot will be generated using the first column name
	## in the Seurat object that contains "score"
        sprintf("The column \"%s\" was NOT present in the Seurat object.", col.score)
        cols.score <- grep("\\.score$", colnames(dataset.integrated@meta.data), value=TRUE, ignore.case=FALSE)
	print(cols.score)
	print("MAPPING.SCORE IS REMOVED")
	## Azimuth runs will include a "mapping.score" column. Remove the "mapping.score" column
	cols.score <- cols.score[!grepl("^mapping\\.score$", cols.score, ignore.case=FALSE)]
	print(cols.score)
	col.score.alt <- cols.score[1]
	print(col.score.alt)

	plot1 <- density_plot(dataset.integrated, col.score.alt, snakemake@params[[7]])
    }

    ggsave(snakemake@output$filter, plot=plot1, height=9, width=16)
}

###### QC Plotting ####################################################
## Generate a violin plot using VlnPlot for various features across the "orig.ident" groups
qc.plot1 <- VlnPlot(dataset.integrated, features=c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hg"),
	            ncol=6, group.by = "orig.ident", pt.size=0)
## Generate a scatter plot comparing "nCount_RNA" and "nFeature_RNA" using FeatureScatter
qc.plot2 <- FeatureScatter(dataset.integrated, "nCount_RNA", "nFeature_RNA", group.by="orig.ident", pt.size=0.5)
## Create a combined plot for qc.plot1 and qc.plot2
qc.plot <- ggdraw() +
	draw_plot(qc.plot1, x=0, y=1/2, width=1, height=1/2) +
	draw_plot(qc.plot2, x=0, y=0, width=1, height=1/2)

## Save the combined plot as a PNG file
png(snakemake@output$qc, width=dpi*16, height=dpi*12, units="px", res=dpi, type="cairo")
print(qc.plot)
dev.off()

###### UMAP and Percentage Bar Plotting ###############################
## Remove the selected metadata that has over 40 unique values
count.unique <- rapply(dataset.integrated@meta.data[, selected.metadata], function(x) length(unique(x))) < 40
print(count.unique)
metadata.list <- selected.metadata[count.unique]
print(metadata.list)

## Generate UMAPs and percentage bar plots for metadata
for(meta in metadata.list) {
    Idents(dataset.integrated) <- meta
    if (length(unique(as.character(Idents(dataset.integrated)))) > 1) {
        ## UMAP plot
        umap.path <- paste0(snakemake@params$dir, "/umap_", meta, ".png")
        umap_plots <- append(umap_plots, umap.path)
        png(file=umap.path, width=dpi*16, height=dpi*9, units="px", res=dpi, type="cairo")
	print(DimPlot(object=dataset.integrated, group.by="ident", label=TRUE, pt.size=1.5, raster=FALSE, repel=TRUE, order=F))
	dev.off()

	## Percentage plot
        percent.path <- paste0(snakemake@params$dir, "/percentage_plot_", meta, ".png")
	percent_plots <- append(percent_plots, percent.path)
	percentage_plot(seurat.obj=dataset.integrated, group.by=meta, split.by=NA, file.name=percent.path)
    }
}

## Identify split.by list
metadata.df <- read.csv(snakemake@input$metadata, header=TRUE, stringsAsFactors=FALSE)
if (nrow(metadata.df) == 0) {
    cat(paste0("No additional metadata was identified. Therefore, split percentage ",
	       "plots and split UMAP plots were NOT generated.\n"))
} else {
    print(metadata.df)
    split.list <- colnames(metadata.df)
    print(split.list)
    split.list <- setdiff(split.list, "samid")
    print(split.list)
    for (split in split.list) {
        for (meta in metadata.list) {
	    if (split == meta) {
		next
            }
	        Idents(dataset.integrated) <- meta
                ## Split UMAP plot
                if (length(unique(as.character(Idents(dataset.integrated)))) > 1) {
		    split.umap.path <- paste0(snakemake@params$dir, "/split_", split, "_umap_", meta, ".png")
		    split_umap_plots <- append(split_umap_plots, split.umap.path)
	            png(file=split.umap.path, width=dpi*32, height=dpi*9, units ="px", res=dpi, type="cairo")
	            print(DimPlot(object=dataset.integrated, group.by ="ident", split.by=split, label=TRUE, pt.size=1.5, raster=FALSE, repel=TRUE))
	            dev.off()

		    ## Split percentage bar plot
		    split.percent.path <- paste0(snakemake@params$dir, "/split_", split, "_percentage_plot_", meta, ".png")
	            split_percent_plots <- append(split_percent_plots, split.percent.path)
                    percentage_plot(seurat.obj=dataset.integrated, group.by=meta, split.by=split, file.name=split.percent.path)
	        }
        }
    }
}

###### Marker Genes Plotting ##########################################
## Retrieve the marker genes specified in the config.yaml
marker.genes <- snakemake@params$genes
marker.genes <- unlist(strsplit(marker.genes, ", "))
## Obtain features in Seurat object
available.features <- Features(dataset.integrated)
## Identify any genes that are not found in the features of Seurat object
missing.genes <- setdiff(marker.genes, available.features)
#print(marker.genes)
#print(missing.genes)

## Check if there are missing genes present
if (length(missing.genes) > 0) {
    for (gene in missing.genes) {
        cat("Warning: The marker \"", gene,"\" was not found in the dataset.\n", sep="")
        }
} else {
    cat("All markers found in the dataset.\n")
}

## Update marker.genes to include only those genes that are available in the dataset
marker.genes <- intersect(marker.genes, available.features)
#print(marker.genes)

## Check if there are any valid marker genes remaining for plotting
if (length(marker.genes) > 0) {
    markers.file <- file.path(snakemake@params$dir, "marker_genes.png")
    png(file=markers.file, width=dpi*32, height=dpi*16, units="px", res=dpi, type="cairo")
    print(FeaturePlot(dataset.integrated, reduction="umap", features=marker.genes))
    dev.off()
    ## Add plot to group of files that will be moved into their own output directory
    marker_genes_plots <- append(marker_genes_plots, markers.file)
} else {
    cat("Warning: None of the specified marker genes were found in the dataset. Plotting was NOT performed.\n")
}

###### Heatmap Plotting ###############################################
heatmap_plots <- heatmap_plot(dataset.integrated, snakemake@params$dir,
			      subset=snakemake@params$subset,
			      subset.size=snakemake@params$subset_size,
			      assay.use=snakemake@params$assay,
			      markers.csv=snakemake@params$markers_csv,
                              metadata.vector=selected.metadata)

###### Directory Creation for Output Files ############################
## Generate the directories to hold the corresponding output files. These directories
## serve as the outputs for the rule integration_plotting.

directories <- c("umap_plots", "percent_plots", "split_umap_plots",
		 "split_percent_plots", "marker_genes_plots", "heatmap_plots")
for (directory in directories) {
    dir.name <- directory
    directory <- get(directory)

    ## Create new directory to hold figures for that specific plot type
    new.dir <- file.path(snakemake@params$dir, dir.name)
    print(new.dir)
    if (!dir.exists(new.dir)) {
        dir.create(new.dir)
        print(paste0("Directory ", new.dir, " created."))
    }

    ## Check to see if figures were generated for the plot type. If there are files,
    ## move them to the newly generated directory
    print(length(directory))
    if (length(directory) > 0) {
        for (file in directory) {
            new.path <- file.path(new.dir, basename(file))
            print(paste("Moving file:", file, "to", new.path))
	    file.rename(file, new.path)
	}
    } else {
        no.figure.txt <- file.path(new.dir, "no_figure.txt")
        message <- paste("No figures were generated for the", dir.name, "directory.")
        writeLines(message, no.figure.txt)
        print(message)
    }
}

#dataset.integrated@meta.data
#Assays(integrated.dataset)
#dataset.integrated
#table(dataset.integrated$orig.ident)

## Save data
#saveRDS(dataset.integrated, file=snakemake@output[[2]])
