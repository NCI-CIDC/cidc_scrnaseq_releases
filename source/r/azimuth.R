log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

library(Seurat)
library(Azimuth)
library(SeuratData)
library(patchwork)
library(ggplot2)

options(future.globals.maxSize = 8000 * 1024^2)

## Load the normalized Seurat object from the RDS
sample <- readRDS(snakemake@input$rds)
Assays(sample)
sample

## Run Azimuth annotation with specified reference
sample <- RunAzimuth(sample, reference=snakemake@params$ref)

head(sample@meta.data, 10)

## Parse out the reference type
type <- sub("ref$", "", snakemake@params$ref)

lvls <- unlist(strsplit(snakemake@params$lvl, ", "))
#lvls <-  unlist(strsplit("celltype.l1", ", "))

## Vector to hold the first two annotation levels listed
updated.cell.names <- c()

## Rename annotation columns and add a score bins column for each annotation level
for (i in seq_along(lvls)) {
    lvl <- lvls[i]
    cell <- paste0("predicted.", lvl)
    score <- paste0("predicted.", lvl, ".score")

    ## Rename the annotation columns to include the reference type and the sample type
    cell.rename <- paste("Azimuth", type, lvl, sep=".")
    score.rename <- paste("Azimuth", type, lvl, "score", sep=".")
    names(sample@meta.data)[names(sample@meta.data) == cell] <- cell.rename
    names(sample@meta.data)[names(sample@meta.data) == score] <- score.rename

    ## Save the updated column name for the first two annotation levels in the list
    if (i <= 2) {
        updated.cell.names <- c(updated.cell.names, cell.rename)
    }

    ## Add score bins as a column
    bin <- paste("Azimuth", type, lvl, "score.bins", sep =".")
    sample@meta.data[[bin]] <- cut(round(sample@meta.data[[score.rename]], 2), breaks=c(0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1),
                                        labels=c("0-10","11-20","21-30","31-40","41-50","51-60","61-70","71-80","81-90","91-100"))
}

head(sample@meta.data, 10)

print(length(lvls))

## Save the renamed levels for use in the report
updated.cell.names.list <- paste(updated.cell.names, collapse=", ")
print(updated.cell.names.list)
writeLines(updated.cell.names.list, snakemake@output$txt)

## Visualize the annotation plots for the first two annotation levels listed
#plot1 <- DimPlot(sample, group.by=updated.cell.names[1], reduction="ref.umap", label=TRUE, repel=TRUE, label.size=3)
#if (length(lvls) > 1) {
#    plot2 <- DimPlot(sample, group.by=updated.cell.names[2], reduction="ref.umap", label=TRUE, repel=TRUE, label.size=3)
#    plot1 <- plot1 + plot2 + plot_layout(ncol=1)
#}

#ggsave(snakemake@output$plot, plot=plot1, height=10, width=9)

############################################

#Already commented out code

## Visualize the expression of canonical marker genes to examine the accuracy of predictions.
## Commented out since if one of the genes is not present for the sample, it will cause an error
#p1 <- FeaturePlot(sample, reduction="ref.umap", features="SDC1")
#p2 <- FeaturePlot(sample, reduction="ref.umap", features="TNFRSF17")
#p3 <- FeaturePlot(sample, reduction="ref.umap", features="IGLC6")
#p4 <- FeaturePlot(sample, reduction="ref.umap", features="CD34")
#p5 <- p1 + p2 + p3 + p4 + plot_layout(ncol=2)

#############################################

# Define the genes you want to check
#genes_to_check <- c("SDC1", "IGLC6")

# Find the intersection of genes_to_check and the features in the Seurat object
#genes_present <- intersect(genes_to_check, rownames(sample))

# Print the genes that are present
#print(genes_present)

# Optionally, print genes that are not present
#genes_not_present <- setdiff(genes_to_check, genes_present)
#print(genes_not_present)

## Save plots
#ggsave(snakemake@output[[1]], plot=plot3, height=10, width=9)
#ggsave(snakemake@output[[2]], plot=p5, width=9)

#Assays(sample)
#sample

## Save data
saveRDS(sample, file=snakemake@output$rds)
