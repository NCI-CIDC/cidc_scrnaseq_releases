log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

source(snakemake@params[[11]])

library(Seurat)
library(dplyr)
library(ggplot2)

## Load the normalized Seurat object from the RDS
sample <- readRDS(snakemake@input[[1]])
org.sample <- readRDS(snakemake@input[[1]])

sample
head(sample@meta.data,10)

## Define summary txt file to write
txt <- snakemake@output[[2]]
txt.wt <- file(txt, open="wt")

###############SUBSETTING CODE###############
## If the subset option is set to true, perform subsetting based on the specified column and cell type
cat("-------------SUBSETTING-------------\n", file=txt.wt)
if (snakemake@params[[1]] == "TRUE") {
    column <- column_construct(snakemake@params[[2]], snakemake@params[[3]], snakemake@params[[4]], snakemake@params[[5]])
    Idents(sample) <- column
    head(sample@meta.data, 10) 
    
    ## Create vector to hold the cell types 
    type <- trimws(strsplit(snakemake@params[[6]], ",")[[1]])
    
    ## Check to see if column exists in Seurat object
    col.check <- column_exists(sample, column, txt.wt)
    if (col.check == TRUE) {
        ## Check to see if the cell type exists in the column
        type.check <- type %in% sample@meta.data[[column]]
        #print(type.check)
        type.true <- list()
        type.false <- list()
        for (i in seq_along(type)) {
	    ## If cell type value exists, append to the checked.type list
	    if (type.check[i] == TRUE) {
                type.true <- c(type.true, type[i])
            } else {
                type.false <- c(type.false, type[i])
	    }
        }
        
	# Assuming type.true and type.false are defined as vectors of cell types
        type.status <- list("PRESENT" = type.true, "NOT PRESENT" = type.false)

        # Loop through each status in the list
        for (status in names(type.status)) {
            cat(sprintf("\nCell type(s) %s in the \"%s\" column:\n", status, column), file=txt.wt)
            if (length(type.status[[status]]) > 0) {
                cat(paste(type.status[[status]], collapse = "\n"), "\n", file=txt.wt)
	    } else {
	        cat("N/A\n", file=txt.wt)
            }
        }
        if (length(type.true) > 0) {
            ## Subset the Seurat object with the cell types that exist in the column
	    cat(sprintf("\nOnly cell types present in the \"%s\" column were used for subsetting.\n", column), file=txt.wt)
            sample <- subset(sample, idents=type.true)
        } else {
            cat(sprintf("\nThe requested cell types were NOT present in the \"%s\" column.
			\nSubsetting was NOT performed.
			\nCheck the \"type\" option under \"annotation_postprocessing\" in the config.yaml was set correctly.\n", column), file=txt.wt)
        }
    } else  ## If the column does not exist in Seurat object, no subsetting is performed!
        cat(sprintf("\nThe column \"%s\" was NOT present in the Seurat object. Therefore, no subsetting occurred.\n", column), file=txt.wt) 
} else { ## Subsetting is not set to TRUE and will not be performed
    cat(sprintf("\nThe subset option in the config.yaml was set to FALSE. Subsetting was NOT performed.\n"), file=txt.wt)
}

head(sample@meta.data, 10)

###############FILTERING CODE###############
cat("\n-------------FILTERING-------------\n", file=txt.wt)

if (snakemake@params[[7]] == "TRUE") {
    col.filter <- column_construct(snakemake@params[[8]], snakemake@params[[3]], snakemake@params[[4]], snakemake@params[[9]])
    col.score <- paste0(col.filter, ".score")
    col.check.filter <- column_exists(sample, col.score, txt.wt)

    ## If the the filtering column exists in the Seurat object then filtering can occur
    if (col.check.filter == "TRUE") {
        sample@meta.data = sample@meta.data %>% mutate(cell_quality_group =
                           case_when(sample@meta.data[[col.score]] >= snakemake@params[[10]] ~ "Keep",
                                     sample@meta.data[[col.score]] < snakemake@params[[10]] ~ "Remove"))

        table.counts <- table(sample$cell_quality_group)

        #write.table(table.counts, file=txt.wt, col.names=c("cell_filter_status", "count"), row.names=FALSE, sep="\t", quote=FALSE)

        keep <- table.counts["Keep"]
        remove <- table.counts["Remove"]

	cat(sprintf("\nFilter condition: %s >= %s\n", col.score, snakemake@params[[10]]), file=txt.wt)
        if (is.na(remove)) {
            cat(paste("\nThere were no cells flagged for removal based on the filtering criteria.",
		      "All cells were retained. Filtering was NOT  performed.\n"), file=txt.wt)
        } else if (is.na(keep)) {
            cat(paste0("\nAll cells were flagged for removal based on the filtering criteria.\n",
		       "\nAs a precaution, filtering was NOT performed.\n",
		       "\nPlease ensure the filter criteria was set correctly in the config.yaml.\n"), file=txt.wt)
        } else if (!is.na(keep) && !is.na(remove)) {
            Idents(sample) = "cell_quality_group"
            sample = subset(sample, idents="Keep")
	    cat(sprintf("\n%s cells were removed. %s cells remain after filtering.\n", remove, keep), file=txt.wt)
        } else {
            cat(paste("\nAn unexpected case occurred. The filtering criteria may be invalid or incomplete.",
		      "Filtering was NOT performed.\n"), file=txt.wt)
        }


	## Generate a density plot with the specified column annototation scores and cutoff value
	plot <- density_plot(org.sample, col.score, snakemake@params[[10]])

    } else { ## This occurs when the column is not found in the Seurat object
        cat(sprintf("\nThe column \"%s\" was NOT present in the Seurat object. Therefore, filtering was NOT performed.\n",
		    col.score), file=txt.wt)
        cols.score <- grep("\\.score$", colnames(sample@meta.data), value=TRUE, ignore.case=TRUE)
        ## Azimuth runs will include a "mapping.score" column. Remove the "mapping.score" column
	cols.score <- cols.score[!grepl("^mapping\\.score$", cols.score, ignore.case = TRUE)]
	col.score.alt <- cols.score[1]

	## Since the column for filtering does not exits, a plot will be generated using the first column name
        ## in the Seurat object that contains "score"
        plot <- density_plot(org.sample, col.score.alt, snakemake@params[[10]])
    }

    ## Density plot should get generated if filter option is set to "TRUE"
    ggsave(snakemake@output[[3]], plot)

} else {
    cat(sprintf("\nThe filter option in the config.yaml was set to FALSE. Filtering was NOT performed.\n"), file=txt.wt)
}

## TODO: 11/13/2024: Spoke with Max Shestov. We can consider adding a step to subset the
## Seurat object based on cell count in the future if we receive large datasets that take
## a long time to process. Refer to line 702 of the Single_Cell_Pipeline_with_visualization_module.R
## https://github.com/NCI-CIDC/cidc_scrnaseq/blob/66792a8dad99566af7a8815c8d46fb6771b5a69d/Single_Cell_Pipeline_with_visualization_module.R#L702

head(sample@meta.data, 10)
sample

## Close the report
close(txt.wt)

## Save data
saveRDS(sample, file=snakemake@output[[1]])
