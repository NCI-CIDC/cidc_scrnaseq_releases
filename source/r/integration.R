log=file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")

library(Seurat)

## Identify the total amount of samples to process
total <- length(snakemake@input) - 1
print(total)

sample.list <- list()

## Load the Seurat object from the RDS
for (i in 1:total) {
    sample.name <- paste0("sample.", i)
    assign(sample.name, readRDS(snakemake@input[[i]]))
    sample.list[[i]] <- get(sample.name)
}

print(sample.list)
#sample.list[[1]] <- sample.1
#sample.list[[2]] <- sample.2
#sample.list[[3]] <- sample.3

if (total == 1) {
    ## Only 1 sample to process. No integration occurs.
    print("Single sample processing is occurring.")
    if (snakemake@params[[1]] == "TRUE") {
        dataset.integrated <- RunUMAP(sample.1, dims=1:10, assay="SCT")
    } else {
        dataset.integrated <- RunUMAP(sample.1, dims=1:10, assay="RNA")
    }

    #### CLUSTERING #########################################################
    dataset.integrated <- FindNeighbors(dataset.integrated, dims=1:10)
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.01, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.05, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.1, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.2, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.4, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.8, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=1.2, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=1.8, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=2.4, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=3.0, set.seed(total))

    if (snakemake@params[[1]] == "TRUE") {
        dataset.integrated <- RunUMAP(dataset.integrated, dims=1:10, assay="SCT")
    }

} else {
    #### INTEGRATION OF ALL SAMPLES #########################################
    print("Integration for more than 1 sample is occuring.")
    if (snakemake@params[[1]] == "TRUE") { ## SCTranform = TRUE
        features <- SelectIntegrationFeatures(object.list=sample.list, nfeatures=snakemake@params[[2]])
        sample.list <- PrepSCTIntegration(object.list=sample.list, anchor.features=features,
					  verbose=TRUE)

        if (snakemake@params[[3]] == "TRUE") { ## Use reference = TRUE
            ## Identify sample in the batch that contains the most cells
            cells <- sapply(sample.list, ncol)
	    print(cells)
	    print(which.max(cells))
	    ref <- which.max(cells)
	    print(ref)

	    anchors <- FindIntegrationAnchors(object.list=sample.list, normalization.method="SCT",
					      anchor.features=features, verbose=TRUE,
	                                      reference=ref)
	    print("finished running FindIntegrationAnchors")

        } else {
            anchors <- FindIntegrationAnchors(object.list=sample.list, normalization.method="SCT",
                                              anchor.features=features, verbose=TRUE)
	}

        dataset.integrated <- IntegrateData(anchorset=anchors, normalization.method="SCT",
					    verbose=TRUE)
    } else { ## SCTransform = FALSE
        anchors <- FindIntegrationAnchors(object.list=sample.list, dims=1:50)
        dataset.integrated <- IntegrateData(anchorset=anchors, dims=1:50, features.to.integrate=rownames(anchors))
    }

    rm(sample.list)
    gc()

    all.genes <-rownames(dataset.integrated)

    #### PROCESS INTEGRATED DATASET #########################################
    if (snakemake@params[[1]] == "TRUE") {
        DefaultAssay(dataset.integrated) <- "SCT"
        dataset.integrated <- RunPCA(dataset.integrated, verbose=TRUE, features=all.genes, assay="SCT")
	dataset.integrated <- RunUMAP(dataset.integrated, dims=1:10, assay="SCT")
    } else {
        DefaultAssay(dataset.integrated) <- "RNA"
        dataset.integrated <- ScaleData(dataset.integrated, features=all.genes)
	dataset.integrated <- FindVariableFeatures(dataset.integrated, selection.method="vst")
	dataset.integrated <- RunPCA(dataset.integrated, features=VariableFeatures(object=dataset.integrated))
	dataset.integrated <- RunUMAP(dataset.integrated, dims=1:10, assay="RNA")
    }

    #### CLUSTERING  #########################################################
    dataset.integrated <- FindNeighbors(dataset.integrated, dims=1:10)
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.01, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.05, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.1, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.2, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.4, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=0.8, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=1.2, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=1.8, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=2.4, set.seed(total))
    dataset.integrated <- FindClusters(dataset.integrated, resolution=3.0, set.seed(total))

    if (snakemake@params[[1]] == "TRUE") {
        dataset.integrated <- PrepSCTFindMarkers(dataset.integrated, assay ="SCT")
    }

    DefaultAssay(dataset.integrated) <- "RNA"
    dataset.integrated <- JoinLayers(dataset.integrated)
    cat("JoinLayers was applied to assay 'RNA' in the Seurat object.")

    if (snakemake@params[[1]] == "TRUE") {
        DefaultAssay(dataset.integrated) <- "SCT"
    }
}



Assays(dataset.integrated)
dataset.integrated
table(dataset.integrated$orig.ident)

## Save data
saveRDS(dataset.integrated, file=snakemake@output[[2]])
