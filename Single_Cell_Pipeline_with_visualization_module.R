#############################################################################################################################################################

# Program: Single_Cell_Pipeline.R
# Version: 0.1
# Author: Max Shestov
# Purpose: main analysis of single cell data

#############################################################################################################################################################

##### PACKAGES LIST #########################################################################################################################################
library(Seurat)
library(Matrix)
library(dplyr)
library(ggplot2)
library(org.Hs.eg.db)
library(DESeq2)
library(DoubletFinder)
library(cowplot)
library(kableExtra)
library(SeuratWrappers)
library(ggrepel)
library(stringr)
library(Azimuth)
options(future.globals.maxSize = 100000 * 1024^2)
test_mode = FALSE
##### NAME FOR SAVING FIGURES AND DATA ##################################################################
fig_names = 'Example_Run_Timeline'
#fig_names = "Anand_AML_hashtag"########################################################################################################
#########################################################################################################

#############################################################################################################################################################
setwd(paste("C:/Users/Max/Dropbox/Essex/",fig_names,sep = ''))
#############################################################################################################################################################
data_directory = 'data'

reference_directory = 'C:/Users/Max/Dropbox/Essex/Custom_SC_References/'

if (!file.exists('scRNAseq_HTML_report_knit.R')) {

    file.copy(from = 'C:/Users/Max/Dropbox/Essex/Pipeline Testing/scRNAseq_HTML_report_knit.R', to = getwd())

}
#### CLEAR CHECKPOINT FILES FROM PREVIOUS RUNS ##################################

checkpoint_files <- list.files(pattern = "\\.checkpoint$")
unlink(checkpoint_files)

starting_wd = getwd()
setwd(data_directory)

checkpoint_files <- list.files(pattern = "\\.checkpoint$")

unlink(checkpoint_files)


setwd(starting_wd)


sink(paste(starting_wd, '/Packages loaded - checking for checkpoints','.checkpoint',sep = ''), split = TRUE, append = FALSE)
sink()
#### CHECK FOR CHECKPOINTS FROM PREVIOUS RUN ####################################

if (file.exists(paste(fig_names, '_', "Samples.integrated.RData",sep = ''))) {
  
  sink(paste(starting_wd, '/Loading checkpoint integrated samples','.checkpoint',sep = ''), split = TRUE, append = FALSE)
  sink()
  cat('Loading checkpoint integrated samples \n')
  
  
  
  load(paste(fig_names, '_', "Samples.integrated.RData",sep = '')) 
  
} else {
  
  if (file.exists(paste(fig_names, '_', "Samples.list.RData",sep = ''))) {
    
    sink(paste(starting_wd, '/Loading checkpoint processed samples','.checkpoint',sep = ''), split = TRUE, append = FALSE)
    sink()
    cat('Loading checkpoint processed samples \n')
    
    
    
    load(paste(fig_names, '_', "Samples.list.RData",sep = ''))
    
  } else {
    
    #### Start here for file list only ###############################################################################################
    ##################################################################################################################################
    #### SET PIPELINE PARAMETERS #####################################################################################################
    
    
    reference_name = "_"
    use_reference = F
    Imputation_TRUE_FALSE = FALSE
    SCTransform_TRUE_FALSE = TRUE
    
    Marker_genes = c("CD3D","CD19","MS4A1","CD79A","CD14","SERPINA1")

    factor_1 = NA 
    factor_2 = NA
    
    
    make_figures = FALSE
    report_TRUE_FALSE = FALSE
    
    filter_cell_quality = FALSE
    filter_cell_quality_score_use = "BoneMarrow.Normal.celltype.score"
    filter_cell_quality_cutoff = 0.25
    
    
    cell_type_ident_azimuth = T
    azimuth_references = c('bonemarrowref') # adiposeref bonemarrowref fetusref heartref humancortexref kidneyref lungref mousecortexref pancreasref pbmcref tonsilref
    
    
    cell_type_ident_TS = TRUE
    cell_type_ident_TS_tissues = c('Bone_Marrow') # Bone_Marrow Blood Spleen 
    
    
    cell_type_ident_Custom = FALSE
    cell_type_reference_Custom_file = "reference_SCT_PBMC.rds"
    
    
    cell_cycle_scoring = T
    
    
    remove_genes_HLA_IG = FALSE
    remove_genes_MT = FALSE
    remove_genes_RIBO = FALSE
    remove_genes_HEMO = FALSE
    
    
    doublet_detection = TRUE
    remove_doublets = FALSE
    remove_platelets = FALSE
    
    
    subset_TRUE_FALSE = FALSE
    subset_size = 50000
    subset_size_fig = 30000
    subset_celltype_TRUE_FALSE = FALSE
    subset_celltype_ident = "predicted.celltype.l1"
    subset_celltype = 'CD8 T'
    
    
    SAVE_TRUE_FALSE = TRUE #integrated dataset saved regardless
    save_image = FALSE
    
    
    SCTransform_integration_features = 3000
    nfeatures_for_find_var_feat = 3000
    nFeature_RNA_low = 100
    nFeature_RNA_high = 30000
    min_features = 20 ### 200 usual
    min_cells = 0 ### 20 usual
    percent_mito_filter = 10
    nCount_RNA_filter = 5
    
    starting_wd = getwd()
    
    if(test_mode == TRUE) {
      save_image = FALSE
    }
    
    plot_fig = function(plot_object, file_name = 'plot.png', width = 16, height = 8, title_plot = '') {
      dpi = 200
      png(file=file_name, width = dpi*width, height = dpi*height, units = "px",res = dpi,type='cairo')
      try(print(plot_object + ggplot2::labs(title = title_plot)),silent = F)
      dev.off()
    }
    
    if (doublet_detection == FALSE & remove_doublets == TRUE) {

      stop("doublet_detection = FALSE and remove_doublets = TRUE isn't compatible")

    }
    
    if (cell_type_ident_Custom == FALSE & remove_platelets == TRUE) {
      
      stop("cell_type_ident_Custom = FALSE and remove_platelets = TRUE isn't compatible")
      
    }
    
    #### GENERATE SAMPLES LIST FOR PROCESSING #####################################################################################################
    
    setwd(data_directory)
    
    #### PROCESS METADATA FILE ##################################################
    
    meta_data_file = list.files(pattern = "\\meta_data.csv$")
    if (!identical(meta_data_file, character(0))) {
      meta_data = read.csv(meta_data_file, stringsAsFactors = F)
      colnames(meta_data)[1] = 'File'
      colnames(meta_data)[2] = 'ID'
      meta_data_list = colnames(meta_data)
      meta_data$ID = as.character(meta_data$ID)
      samples_list = meta_data$File
    }
    
    split_list = colnames(meta_data)[3:length(colnames(meta_data))]
    
    #### SAVE RUN PARAMETERS ####################################################
    
    setwd(starting_wd)
    save.image(paste(fig_names, '_', "Seurat_run_parameters.RData",sep = ''))
    setwd(data_directory)
    
    # load(paste(fig_names, '_', "Seurat_run_parameters.RData",sep = ''))
    #### LOAD CELL TYPE REFERENCES ################################################################################################################
    
    sink(paste(starting_wd, '/Loading references','.checkpoint',sep = ''), split = TRUE, append = FALSE)
    sink()
    cat('Loading references \n')
    

    if (cell_type_ident_TS == TRUE) {
      wd_preload = getwd()
      setwd(reference_directory)
      reference_TS_files <- list.files(pattern = "reference_SCT_TS_")
      cell_type_ident_TS_tissues_filename = paste("reference_SCT_TS_",cell_type_ident_TS_tissues,'.rds',sep = '')
      
      reference_TS_files_load = reference_TS_files[reference_TS_files %in% cell_type_ident_TS_tissues_filename]
      
      TS_references_loaded = list()
      
      for (reference_TS_file_load in reference_TS_files_load) {
        
        TS_references_loaded[[reference_TS_file_load]] = readRDS(reference_TS_file_load)
        
        
      }
      setwd(wd_preload)
    }
    
    if (cell_type_ident_Custom == TRUE) {
      # classifier <- readRDS("hsPBMC_20191017.RDS")
      if (is.na(reference_directory)) {
        
        cell_type_reference_Custom = readRDS(cell_type_reference_Custom_file)
        
      } else {
        
        cell_type_reference_Custom = readRDS(paste(reference_directory,cell_type_reference_Custom_file, sep = ''))
        
      }
    
    
    #### CREATE LISTS FOR INTERMEDIATE DATA PROCESSING/SAVING ###################
    
    counts_list = list()
    Samples.list = list()
    feat_uni = as.character()
    options(future.globals.maxSize = 100000 * 1024^2)
    i = 0
    
    #### LOOP FOR INDIVIDUAL SAMPLES PROCESSING ################################################################################################################
    
    for(sample_s in samples_list){
      
      
      
      data_wd = getwd()
      setwd(starting_wd)
      
      #### CHECK FOR PREVIOUSLY PROCESSED SAMPLES ###############################
      
      if (file.exists(paste(fig_names,'_' ,sample_s, '_sample.rds', sep = ''))) {
        
        i = i + 1
        sink(paste(starting_wd, '/Loading sample ', i,' (',sample_s ,') out of ', as.character(length(samples_list)),'.checkpoint',sep = ''), split = TRUE, append = FALSE)
        sink()
        cat('Loading sample', i, ' out of ', as.character(length(samples_list)), '\n')
        cat()
        
        
        sample.tmp.seurat = readRDS(paste(fig_names,'_' ,sample_s, '_sample.rds', sep = ''))
        
        setwd(data_wd)
        
        Samples.list[sample_s] = sample.tmp.seurat
        
      } else {
        
        i = i + 1
        sink(paste(starting_wd, '/Processing sample ', i,' (', str_replace_all(sample_s, "[^[:alnum:]]", "") ,') out of ', as.character(length(samples_list)),'.checkpoint',sep = ''), split = TRUE, append = FALSE)
        sink()
        cat('Processing sample', i, ' out of ', as.character(length(samples_list)),'\n')
        cat()
        
        setwd(data_wd)
        
        #### CHECK FILE TYPE FOR LOADING ##########################################
        
        # }
        if(endsWith(sample_s, ".h5")) {
          sample.tmp = Read10X_h5(sample_s)
        } else if(endsWith(sample_s, ".rds")) {
          sample_s_seurat = readRDS(sample_s)
          sample.tmp = sample_s_seurat@assays$RNA@counts
          sample_s_meta = sample_s_seurat@meta.data
          meta_data_list = colnames(sample_s_seurat@meta.data)
          remove(sample_s_seurat)
          gc()
        } else  {
          sample.tmp = Read10X(sample_s)
          cat("Loaded Data for ", sample_s, '\n')
        }
        
        
        #### DROP OUT IMPUTATION ################################################################################################################
        
        
        if(Imputation_TRUE_FALSE == TRUE) {
          sample.tmp.foralra=CreateSeuratObject(counts = sample.tmp, min.cells = 0, min.features = 0)
          sample.tmp.foralra = RunALRA(sample.tmp.foralra)
          sample.tmp = sample.tmp.foralra@assays$alra@data
          sample.tmp = round(sample.tmp)
          cat("Imputation finished for ", sample_s, '\n')
        }
        
        ### CREATE QC INFO PRIOR TO FILTERING IF GENERATING A REPORT ##############
        
        if (report_TRUE_FALSE == TRUE) {
          if (endsWith(sample_s, ".rds")) {
            sample.tmp.seurat.qc <- CreateSeuratObject(counts = sample.tmp, meta.data = meta_data_for_seurat)
          } else {
            sample.tmp.seurat.qc <- CreateSeuratObject(counts = sample.tmp,
                                                       project = meta_data[i,2])
          }
          
          ncell_pre = length(rownames(sample.tmp.seurat.qc@meta.data))
          
          sample.tmp.seurat.qc[['percent.mito']] <- PercentageFeatureSet(sample.tmp.seurat.qc, pattern = "^MT-")
          sample.tmp.seurat.qc[["percent.rb"]] <- PercentageFeatureSet(sample.tmp.seurat.qc, pattern = "^RPS|RPL")
          sample.tmp.seurat.qc[["percent.hg"]] <- PercentageFeatureSet(sample.tmp.seurat.qc, "^HB[^(P)]")
          
          a1 = VlnPlot(sample.tmp.seurat.qc, features = c("nFeature_RNA", "nCount_RNA", "percent.mito", "percent.rb", "percent.hg"), ncol = 5, group.by = "orig.ident", pt.size = 0)
          b1 = FeatureScatter(sample.tmp.seurat.qc, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
          
          qc_orig = ggdraw() +
            draw_plot(a1, x = 0, y = 1/2, width = 1, height = 1/2) +
            draw_plot(b1, x = 0, y = 0, width = 1, height = 1/2)
          rm(sample.tmp.seurat.qc)
        }
        
        #### REMOVING GENES FROM ANALYSIS (MITCHODIRAL RIBOSOMOAL HLA IGH) ################################################################################################################
        
        
        allGenes <- rownames(sample.tmp)
        if (remove_genes_HLA_IG == TRUE) {
          ### Remove HLA IGK IGH IGL genes from analysis #####
          RemoveGenes <- allGenes[grepl("^[Ii][Gg][Hh]", allGenes) & !grepl("^IGHMBP", allGenes) | grepl("^[Ii][Gg][Kk]", allGenes)
                                  | grepl("^[Ii][Gg][Ll]", allGenes) | grepl("^[Hh][Ll][Aa]", allGenes)]
          sample.tmp <- sample.tmp[allGenes[!allGenes %in% RemoveGenes],]
        }
        allGenes <- rownames(sample.tmp)
        if (remove_genes_MT == TRUE) {
          ### Remove Mitochodrial genes from analysis #####
          RemoveGenes <- allGenes[grepl("^MT-", allGenes)]
          sample.tmp <- sample.tmp[allGenes[!allGenes %in% RemoveGenes],]
        }
        allGenes <- rownames(sample.tmp)
        if (remove_genes_RIBO == TRUE) {
          ### Remove ribosomal genes from analysis #####
          RemoveGenes <- allGenes[grepl("^[Rr][Pp][Ss]", allGenes) | grepl("^[Rr][Pp][Ll]", allGenes)]
          sample.tmp <- sample.tmp[allGenes[!allGenes %in% RemoveGenes],]
        }
        allGenes <- rownames(sample.tmp)
        if (remove_genes_HEMO == TRUE) {
          ### Remove Mitochodrial genes from analysis #####
          RemoveGenes <- allGenes[grepl("^HB-", allGenes)]
          sample.tmp <- sample.tmp[allGenes[!allGenes %in% RemoveGenes],]
        }
        
        #### CREATE TEMPORARY SEURAT OBJECT #######################################
        
        if(endsWith(sample_s, ".rds")) {
          meta_data_for_seurat = sample_s_meta
        } 
        
        if (endsWith(sample_s, ".rds")) {
          sample.tmp.seurat <- CreateSeuratObject(counts = sample.tmp, min.cells = min_cells, min.features = min_features,
                                                  project = sample_s, meta.data = meta_data_for_seurat)
        } else {
          sample.tmp.seurat <- CreateSeuratObject(counts = sample.tmp, min.cells = min_cells, min.features = min_features,
                                                  project = meta_data[i,2])
        }
        
        #### QC STATISTICS FOR MITOCHODIRIAL RIBOSOMAL AND HEMOGLOBIN GENE CONTENT ####
        
        sample.tmp.seurat[['percent.mito']] <- PercentageFeatureSet(sample.tmp.seurat, pattern = "^MT-")
        sample.tmp.seurat[["percent.rb"]] <- PercentageFeatureSet(sample.tmp.seurat, pattern = "^RPS|RPL")
        sample.tmp.seurat[["percent.hg"]] <- PercentageFeatureSet(sample.tmp.seurat, "^HB[^(P)]")
        
        
        if (!identical(meta_data_file, character(0))) {
          u = 0
          for(meta in meta_data_list) {
            u = u + 1
            sample.tmp.seurat@meta.data[, meta] <- meta_data[i,u]
          }
          remove(u)
          
        }
        
        #### QC FILTERING OF SEURAT OBJECT ########################################
        
        sample.tmp.seurat <- subset(x = sample.tmp.seurat, subset = nFeature_RNA > nFeature_RNA_low & nFeature_RNA < nFeature_RNA_high 
                                    & nCount_RNA > nCount_RNA_filter & percent.mito < percent_mito_filter)
        cat("Seurat object created for ", sample_s, '\n')
        # saveRDS(sample.tmp.seurat,file = 'SCTransform_crash.rds')
        # sample.tmp.seurat = readRDS(file = 'SCTransform_crash.rds')
        
        #### PERFORM NORMALIZATION OF CORRECTION OF SEURAT OBJECT #################
        
        if (SCTransform_TRUE_FALSE == TRUE) {
          sink(paste(starting_wd, '/Performing SCTransform on sample', i, 'out of', as.character(length(samples_list)),'.checkpoint', sep = ''))
          sink()
          
          cat('Performing SCTransform on sample ', i, ' out of', as.character(length(samples_list)),'\n')
          cat()
          sample.tmp.seurat <- SCTransform(sample.tmp.seurat, verbose = TRUE) 
          sample.tmp.seurat <- RunPCA(sample.tmp.seurat)
          sample.tmp.seurat <- RunUMAP(sample.tmp.seurat, dims = 1:20)
          feat_uni = union(feat_uni,sample.tmp.seurat@assays$SCT@var.features)
        } else {
          sink(paste(starting_wd, '/Performing normalization and scaling on sample', i, 'out of', as.character(length(samples_list)),'.checkpoint', sep = ''))
          sink()
          
          cat('Performing normalization and scaling on sample', i, 'out of', as.character(length(samples_list)),'\n')
          cat()
          sample.tmp.seurat <- NormalizeData(sample.tmp.seurat, verbose = TRUE)
          sample.tmp.seurat <- FindVariableFeatures(sample.tmp.seurat, selection.method = "vst", nfeatures = nfeatures_for_find_var_feat,verbose = FALSE)
          sample.tmp.seurat <- ScaleData(sample.tmp.seurat)
          sample.tmp.seurat <- RunPCA(sample.tmp.seurat)
          sample.tmp.seurat <- RunUMAP(sample.tmp.seurat, dims = 1:20)
        }
        
        #### CELL CYCLE SCORING ###################################################
        
        try({ ### CRASHES ON CERTAIN SAMPLES - USING TRY
          
          if (cell_cycle_scoring == TRUE) {
            
            cat("Starting cell cycle scoring for ", sample_s, '\n')
            
            sample.tmp.seurat = CellCycleScoring(sample.tmp.seurat,  s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes, set.ident = FALSE)
            
          }
          
        }, silent = F)
        
        #### CELLTYPE IDENTIFICATION FROM REFERENCES ################################################################################################################
        
        #### TABULSA SAPIENS CELL TYPE ANNOTATIONS ################################
        
        cat("Starting celltype identification for ", sample_s, '\n')
        
        if (cell_type_ident_TS == TRUE) {
          ii = 1
          for (TS_reference in TS_references_loaded){
            # reference_TS_files
            tryCatch(expr = {
              cat("Starting celltype identification for ", sample_s, " using Tabula Sapiens ",names(TS_references_loaded)[ii],'\n')
              
              anchors <- FindTransferAnchors(
                reference = TS_reference,
                query = sample.tmp.seurat,
                normalization.method = "SCT",
                reference.reduction = "pca",
                dims = 1:50
              )
              # modify for custom datasets
              
              sample.tmp.seurat <- MapQuery(
                anchorset = anchors,
                query = sample.tmp.seurat,
                reference = TS_reference,
                refdata = list(
                  TS_cell_ontology_class = "cell_ontology_class", # modify for custom datasets
                  TS_free_annotation = "free_annotation"
                ),
                reference.reduction = "pca"
              )
              
              names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.TS_free_annotation"] <- paste("TS_free_annotation_",substr(names(TS_references_loaded)[ii], 18, nchar(names(TS_references_loaded)[ii]) - 4),'.celltype', sep = '')
              sample.tmp.seurat@meta.data[,'predicted.TS_free_annotation.score.bins'] <- cut(round(sample.tmp.seurat@meta.data$predicted.TS_free_annotation.score,2), breaks=c(0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1), labels=c("0-10","11-20","21-30","31-40","41-50","51-60","61-70","71-80","81-90","91-100"))
              names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.TS_free_annotation.score"] <- paste("TS_free_annotation_",substr(names(TS_references_loaded)[ii], 18, nchar(names(TS_references_loaded)[ii]) - 4),'.celltype','.score', sep = '')
              names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.TS_free_annotation.score.bins"] <- paste("TS_free_annotation_",substr(names(TS_references_loaded)[ii], 18, nchar(names(TS_references_loaded)[ii]) - 4),'.celltype','.score.bins', sep = '')
              
              names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.TS_cell_ontology_class"] <- paste("TS_cell_ontology_class_",substr(names(TS_references_loaded)[ii], 18, nchar(names(TS_references_loaded)[ii]) - 4),'.celltype', sep = '')
              sample.tmp.seurat@meta.data[,'predicted.TS_cell_ontology_class.score.bins'] <- cut(round(sample.tmp.seurat@meta.data$predicted.TS_cell_ontology_class.score,2), breaks=c(0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1), labels=c("0-10","11-20","21-30","31-40","41-50","51-60","61-70","71-80","81-90","91-100"))
              names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.TS_cell_ontology_class.score"] <- paste("TS_cell_ontology_class_",substr(names(TS_references_loaded)[ii], 18, nchar(names(TS_references_loaded)[ii]) - 4),'.celltype','.score', sep = '')
              names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.TS_cell_ontology_class.score.bins"] <- paste("TS_cell_ontology_class_",substr(names(TS_references_loaded)[ii], 18, nchar(names(TS_references_loaded)[ii]) - 4),'.celltype','.score.bins', sep = '')
              
              ii = ii + 1
            }, error = function(e) {sink(paste(starting_wd, '/Tabula_Sapiens_',TS_reference,'celltype_annotation_failed.error',sep = ''))
              sink()
            })
          }
          rm(ii)
          
          
        }
        
        
        # tryCatch({log("1")}, error = function(e) {sink(paste(starting_wd, '/failed.error',sep = '')) 
        #   sink()
        # })
        
        
        #### CUSTOM DATASETS CELL TYPE ANNOTATION #################################
        
        if (cell_type_ident_Custom == TRUE) {
          
          tryCatch({
            cat("Starting celltype identification for ", sample_s, " using Custom Reference",'\n')
            
            
            anchors <- FindTransferAnchors(
              reference = cell_type_reference_PBMC,
              query = sample.tmp.seurat,
              normalization.method = "SCT",
              reference.reduction = "spca",
              dims = 1:50
            )
            
            sample.tmp.seurat <- MapQuery(
              anchorset = anchors,
              query = sample.tmp.seurat,
              reference = cell_type_reference_PBMC,
              refdata = list(
                celltype.l1 = "celltype.l1",
                celltype.l2 = "celltype.l2",
                predicted_ADT = "ADT"
              ),
              reference.reduction = "spca", 
              reduction.model = "wnn.umap"
            )
            
            names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.celltype.l1"] <- "PBMC.celltype.l1"
            names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.celltype.l2"] <- "PBMC.celltype.l2"
            names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.celltype.l1.score"] <- "PBMC.celltype.l1.score"
            names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.celltype.l2.score"] <- "PBMC.celltype.l2.score"
            sample.tmp.seurat@meta.data$PBMC.celltype.l1.score.bins <- cut(round(sample.tmp.seurat@meta.data$PBMC.celltype.l1.score,2), breaks=c(0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1), labels=c("0-10","11-20","21-30","31-40","41-50","51-60","61-70","71-80","81-90","91-100"))
            sample.tmp.seurat@meta.data$PBMC.celltype.l2.score.bins <- cut(round(sample.tmp.seurat@meta.data$PBMC.celltype.l2.score,2), breaks=c(0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1), labels=c("0-10","11-20","21-30","31-40","41-50","51-60","61-70","71-80","81-90","91-100"))
          }, error = function(e) {sink(paste(starting_wd, '/PBMC_celltype_annotation_failed.error',sep = ''))
            sink()
          })
          
        }
        
        #### AZIMUTH CELLTYPE ANNOTATION ##########################################
        
        if (cell_type_ident_azimuth == TRUE) {
          
          for(reference_az in azimuth_references) {
            
            cat("Starting celltype identification for ", sample_s, " using Azimuth", reference_az ,'\n')
            
            
            sample.tmp.seurat <- RunAzimuth(sample.tmp.seurat, reference = reference_az)
            DefaultAssay(sample.tmp.seurat) = 'SCT'
            
            names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.celltype.l1"] <- paste('Azimuth.',reference_az,".celltype.l1", sep ='')
            names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.celltype.l2"] <- paste('Azimuth.',reference_az,".celltype.l2", sep ='')
            names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.celltype.l1.score"] <- paste('Azimuth.',reference_az,".celltype.l1.score", sep ='')
            names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data) == "predicted.celltype.l2.score"] <- paste('Azimuth.',reference_az,".celltype.l2.score", sep ='')
            # sample.tmp.seurat@meta.data$PBMC.celltype.l1.score.bins <- cut(round(sample.tmp.seurat@meta.data$PBMC.celltype.l1.score,2), breaks=c(0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1), labels=c("0-10","11-20","21-30","31-40","41-50","51-60","61-70","71-80","81-90","91-100"))
            # sample.tmp.seurat@meta.data$PBMC.celltype.l2.score.bins <- cut(round(sample.tmp.seurat@meta.data$PBMC.celltype.l2.score,2), breaks=c(0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1), labels=c("0-10","11-20","21-30","31-40","41-50","51-60","61-70","71-80","81-90","91-100"))
            
            
          }
          
        }
        

        #############################################################################################
        
        #### SAVING RAW COUNTS ##################################################
        
        counts_list[sample_s] = sample.tmp
        
        #### SUBSETTING SEURAT OBJECTS OPTION ###################################
        
        if (subset_celltype_TRUE_FALSE == TRUE){
          
          Idents(sample.tmp.seurat) = subset_celltype_ident
          subset_celltype = intersect(unique(Idents(sample.tmp.seurat)),subset_celltype)
          if (len(subset_celltype) > 0){
          sample.tmp.seurat = subset(sample.tmp.seurat, idents = subset_celltype)
          }
        }
        
        cat("Finished celltype identification for ", sample_s, '\n')
        
        
        if (report_TRUE_FALSE == TRUE) {
          if (filter_cell_quality == TRUE) {
            p_qc <- tibble(value = sample.tmp.seurat@meta.data[,filter_cell_quality_score_use]) %>%
              ggplot(aes(value)) +
              geom_density(fill = 'grey', alpha = 0.8) +
              geom_vline(xintercept = filter_cell_quality_cutoff, color = 'red') +
              scale_y_continuous(name = 'Mean log-normalized expression') +
              scale_y_continuous(name = 'Density') +
              theme_bw()
          } else {
            p_qc = NA
            
          }
        }
        
        ##### DOUBLET DETECTION ##################################################################################################################################
        
        if (doublet_detection == TRUE) {
          cat("Starting doublets detection for ", sample_s, '\n')
          if (SCTransform_TRUE_FALSE == TRUE) {
            sweep.res.list <- paramSweep_v3(sample.tmp.seurat, PCs = 1:10, sct = TRUE)
          } else {
            sweep.res.list <- paramSweep_v3(sample.tmp.seurat, PCs = 1:10, sct = FALSE)
          }
          
          
          
          sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
          bcmvn <- find.pK(sweep.stats)
          
          
          ## Homotypic Doublet Proportion Estimate -------------------------------------------------------------------------------------
          # homotypic.prop <- modelHomotypic(annotations)           ## ex: annotations <- sample.tmp.seurat@meta.data$ClusteringResults
          TenxGenomics_Doublet_Estimator = length(colnames(sample.tmp.seurat))*0.00078/100
          nExp_poi <- round(TenxGenomics_Doublet_Estimator*length(colnames(sample.tmp.seurat)))  ## Assuming 7.5% doublet formation rate - tailor for your dataset
          # nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
          
          ## Run DoubletFinder with varying classification stringencies ----------------------------------------------------------------
          if (SCTransform_TRUE_FALSE == TRUE) {
            sample.tmp.seurat <- doubletFinder_v3(sample.tmp.seurat, PCs = 1:10, pN = 0.25, pK = 0.09, nExp = nExp_poi, reuse.pANN = FALSE, sct = TRUE)
          } else {
            sample.tmp.seurat <- doubletFinder_v3(sample.tmp.seurat, PCs = 1:10, pN = 0.25, pK = 0.09, nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
          }
          names(sample.tmp.seurat@meta.data)[names(sample.tmp.seurat@meta.data)==
                                               colnames(sample.tmp.seurat@meta.data)[startsWith(colnames(sample.tmp.seurat@meta.data)
                                                                                                , 'DF.classifications')]] <- "DoubletFinder"
          
          ## add processed sample to list
          cat("Finished doublets detection for ", sample_s, '\n')
        }
        
        if (report_TRUE_FALSE == TRUE){
          
          if (doublet_detection == TRUE) {
            UMAP_doublets = DimPlot(object = sample.tmp.seurat, group.by = 'DoubletFinder', label = TRUE ,pt.size = 1.5, raster=FALSE, repel = TRUE)
          } else {
            UMAP_doublets = DimPlot(object = sample.tmp.seurat, group.by = 'orig.ident', label = TRUE ,pt.size = 1.5, raster=FALSE, repel = TRUE)
          }
          
        }
        
        #### REMOVE PLATELETS OPTION ##############################################
        
        if (remove_platelets == TRUE) {
          
          try({
            Idents(sample.tmp.seurat) = 'predicted.celltype.l2'
            sample.tmp.seurat = subset(sample.tmp.seurat, idents = "Platelet", invert = TRUE)
          },silent = FALSE)
          
        }
        
        if (doublet_detection == FALSE) {
          remove_doublets = FALSE
        }
        
        if (remove_doublets == TRUE) {
          
          
          Idents(sample.tmp.seurat) = 'DoubletFinder'
          sample.tmp.seurat = subset(sample.tmp.seurat, idents = "Singlet")
          
          
        }
        
        #### FILTER OBJECTION USING CELL TYPE ID CONFIDENCE OPTION ################
        
        if (filter_cell_quality == TRUE) {
          
          sample.tmp.seurat@meta.data = sample.tmp.seurat@meta.data %>% mutate(cell_quality_group =
                                                                                 case_when(filter_cell_quality_score_use >= filter_cell_quality_cutoff ~ "Keep", 
                                                                                           filter_cell_quality_score_use < filter_cell_quality_cutoff ~ "Remove"))
          
          sample.tmp.seurat@meta.data = sample.tmp.seurat@meta.data %>% mutate(cell_quality_group = if_else(sample.tmp.seurat@meta.data[,filter_cell_quality_score_use] >= filter_cell_quality_cutoff, "Keep", "Remove"))
          table(sample.tmp.seurat$cell_quality_group)
          
          
          
          Idents(sample.tmp.seurat) = 'cell_quality_group'
          sample.tmp.seurat = subset(sample.tmp.seurat, idents = "Keep")
          
          
        }
        
        
        if (subset_TRUE_FALSE == TRUE) {
          if (nrow(sample.tmp.seurat@meta.data) > subset_size) {
            sample.tmp.seurat <- sample.tmp.seurat[, sample(colnames(sample.tmp.seurat), size = subset_size, replace = FALSE)]
          }
        }
        
        
        if (SAVE_TRUE_FALSE == TRUE) {
          data_wd = getwd()
          setwd(starting_wd)
          
          saveRDS(sample.tmp.seurat, paste(fig_names,'_' ,sample_s, '_sample.rds', sep = ''))
          setwd(data_wd)
        }
        
        
        
        Samples.list[sample_s] = sample.tmp.seurat
        cat("Finished processing ", sample_s, '\n')
      }
      # rm(sample.tmp.seurat)
      # rm(sample.tmp)
      
      #### GENERATE REPORT FOR PROCESSED SAMPLE #################################
      
      #### Add report stuff here  ##################################################################
      # sample.tmp.seurat = Samples.list[[1]]
      if (report_TRUE_FALSE == TRUE) {
        
        ncell_post = length(rownames(sample.tmp.seurat@meta.data))
        
        a = VlnPlot(sample.tmp.seurat, features = c("nFeature_RNA", "nCount_RNA", "percent.mito", "percent.rb", "percent.hg"), ncol = 5, group.by = "orig.ident", pt.size = 0, col = 'cornflowerblue', assay = 'RNA')
        
        b = FeatureScatter(sample.tmp.seurat, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5, cols = 'cornflowerblue')
        
        qc = ggdraw() +
          draw_plot(a, x = 0, y = 1/2, width = 1, height = 1/2) +
          draw_plot(b, x = 0, y = 0, width = 1, height = 1/2)
        
        sample_meta = meta_data[i,]
        
        total_cells = length(colnames(sample.tmp.seurat))
        
        cellcount_l1 = table(sample.tmp.seurat@meta.data$predicted.celltype.l1)
        cellcount_l2 = table(sample.tmp.seurat@meta.data$predicted.celltype.l2)
        
        
        sample.tmp.seurat <- FindNeighbors(sample.tmp.seurat, dims = 1:10)
        sample.tmp.seurat <- FindClusters(sample.tmp.seurat, set.seed(length(samples_list)),resolution = 0.25)
        
        sample.tmp.seurat_meta.data_colnames = colnames(sample.tmp.seurat@meta.data)
        
        sample.tmp.seurat_meta.data_colnames.celltype = sample.tmp.seurat_meta.data_colnames[grepl('celltype',sample.tmp.seurat_meta.data_colnames)]
        
        sample.tmp.seurat_meta.data_colnames.celltype <- sort(sample.tmp.seurat_meta.data_colnames.celltype[-grep("\\.score$", sample.tmp.seurat_meta.data_colnames.celltype)])
        
        
        
        # sample.tmp.seurat_meta.data_colnames[grepl('celltype',sample.tmp.seurat_meta.data_colnames)][1]
        
        
        
        
        
        if (length(sample.tmp.seurat_meta.data_colnames.celltype) == 1){
          
          celltype1 = sample.tmp.seurat_meta.data_colnames.celltype[1]
          
        } else if (length(sample.tmp.seurat_meta.data_colnames.celltype) > 1) {
          
          celltype1 = sample.tmp.seurat_meta.data_colnames.celltype[1]
          
          celltype2 = sample.tmp.seurat_meta.data_colnames.celltype[2]
          
        } else {
          
          celltype1 = 'orig.ident'
          celltype2 = 'orig.ident'
          
        }
        
        
        UMAP_celltype_l1 = DimPlot(object = sample.tmp.seurat, group.by = celltype1, label = TRUE ,pt.size = 1.5, raster=FALSE, repel = TRUE)
        UMAP_celltype_l2 = DimPlot(object = sample.tmp.seurat, group.by = celltype2, label = TRUE ,pt.size = 1.5, raster=FALSE, repel = TRUE)
        
        
        
        
        UMAP_clusters = DimPlot(object = sample.tmp.seurat, group.by = 'seurat_clusters', label = TRUE ,pt.size = 1.5, raster=FALSE, repel = TRUE)
        
        setwd(starting_wd)
        
        if (file.exists(paste(fig_names, '_', sample_s, "_AllClusterMarkers.csv", sep = ''))) {
          
          sample.tmp.seurat.markers = read.csv2(paste(fig_names, '_', sample_s, "_AllClusterMarkers.csv", sep = ''),sep = ',', row.names = 1)
          
        } else {
          
          sample.tmp.seurat.markers <- FindAllMarkers(sample.tmp.seurat, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, assay = "SCT")
          
          write.csv(sample.tmp.seurat.markers, file = paste(fig_names, '_', sample_s, "_AllClusterMarkers.csv", sep = ''))
          
        }
        
        setwd(data_directory)
        
        # sample.tmp.seurat.markers <- FindAllMarkers(sample.tmp.seurat, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, assay = "SCT")
        
        top5 <- sample.tmp.seurat.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
        feat_hm <- top5$gene
        
        sample.tmp.seurat <- ScaleData(sample.tmp.seurat, verbose = FALSE, assay = "SCT", features = feat_hm)
        
        Heatmap_cluster_Genes = DoHeatmap(sample.tmp.seurat, features = feat_hm, assay = "SCT", slot = 'scale.data') + NoLegend()
        
        current = getwd()
        setwd(starting_wd)
        
        files = c(paste(meta_data[i,1],'_report.R',sep = ''),paste(meta_data[i,1],'_report.md',sep = ''),paste(meta_data[i,1],'_report.html',sep = ''))
        
        for (fn in files) {
          if (file.exists(fn)) {
            #Delete file if it exists
            file.remove(fn)
          }
        }
        
        # test_knit = file.copy('scRNAseq_HTML_report_knit.R',paste(meta_data[i,1],'_report.R',sep = ''))
        test_knit = file.copy('scRNAseq_HTML_report_knit.R',paste(sample_s,'_report.R',sep = ''))
        
        if (test_knit == TRUE) {
          # knitr::spin(paste(meta_data[i,1],'_report.R',sep = ''))
          knitr::spin(paste(sample_s,'_report.R',sep = ''))
        }
        unlink("figures")
        setwd(current)
        
      }
      
      gc()
      
      
    } #### End here for file list only ###############################################################################################
    
    
    gc()
    
    
    sink(paste(starting_wd, '/Saving processed individual samples','.checkpoint',sep = ''), split = TRUE, append = FALSE)
    sink()
    cat('Saving processed individual samples','\n')
    
    setwd(starting_wd)
    
    if (SAVE_TRUE_FALSE == TRUE) {
      saveRDS(Samples.list, paste(fig_names, '_Samples.list.rds', sep = ''))
      if (save_image == TRUE) {
        
        save.image(paste(fig_names, '_', "Samples.list.RData",sep = ''))
        
      }
      
      # load(paste(fig_names, '_', "Samples.list.RData",sep = ''))
      
      
      # Samples.list = readRDS(paste(fig_names, '_Samples.list.rds', sep = ''))
    }
    
    
    
    
    
    #### End here for file list only ####
    
    
    
    }    # START OF ANALYSIS IF LIST FILE FOUND ######
    #####################################################
    #####################################################
    #####################################################
    #####################################################
    #####################################################
    
    #### SAVE ALL THE RAW COUNTS FROM ANALYSIS ####################################
    
    saveRDS(counts_list,file = paste(fig_names,'_counts_list.rds'))
    
    #### CLEAN UP #################################################################
    
    try({
      rm(sample.tmp.seurat)
      rm(TS_reference)
      rm(counts_list)
      rm(TS_references_loaded)
      rm(cell_type_reference_PBMC)
      rm(reference_SCT_BM)
      rm(reference_SCT_BM_AML)
      rm(reference_SCT_TabulaS_PBMC)
      rm(reference_SCT_TabulaS_BM)
      rm(reference_SCT_TabulaS_Lung)
      rm(sample.tmp)
    }, silent = T)
    
    gc()
    
    setwd(starting_wd)
    
    #### IF SINGLE SAMPLE FINISH PROCESSING #######################################
    
    if (length(Samples.List) == 1){
      
      Dataset.Integrated = sample.tmp.seurat
      
      Dataset.Integrated <- RunUMAP(Dataset.Integrated, dims = 1:10, assay = "SCT")
      
      #### CLUSTERING #############################################################
      
      Dataset.Integrated <- FindNeighbors(Dataset.Integrated, dims = 1:10)
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.01, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.05, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.1, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.2, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.4, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.8, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 1.2, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 1.8, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 2.4, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 3.0, set.seed(length(samples_list)))
      
      #### NORMALIZE UMIs FOR CORRECTED COUNTS DIFFERENTIAL EXPRESSION ############
      
      Dataset.Integrated = PrepSCTFindMarkers(Dataset.Integrated, assay = 'SCT')
      
      if (SAVE_TRUE_FALSE == TRUE) {
        
        sink(paste(starting_wd, '/Saving dataset (ran in single sample mode)','.checkpoint',sep = ''), split = TRUE, append = FALSE)
        sink()
        cat('Saving dataset (ran in single sample mode)','\n')
        saveRDS(Dataset.Integrated, paste(fig_names, '_Dataset.Integrated.rds', sep = ''))
        if(save_image == TRUE) {
          
          save.image(paste(fig_names, '_', "nCoV.dataset.RData",sep = ''))
          
        }
      }
      
      
      
    } else {
      #### INTEGRATION OF ALL SAMPLES STEP #####################################################################################################
      
      rm(i)
      sink(paste(starting_wd, '/Starting Integration','.checkpoint',sep = ''), split = TRUE, append = FALSE)
      sink()
      cat('Starting Integration','\n')
      
      if(SCTransform_TRUE_FALSE == TRUE) {
        # for (i in names(Samples.List)) {
        #   Samples.List[[i]] <- SCTransform(Samples.List[[i]], verbose = FALSE)
        # }
        
        nCoV.features <- SelectIntegrationFeatures(object.list = Samples.List, nfeatures = SCTransform_integration_features)
        Samples.List <- PrepSCTIntegration(object.list = Samples.List, anchor.features = nCoV.features, 
                                        verbose = TRUE)
        if (use_reference == TRUE) {
          reference_dataset <- which(names(Samples.List) == reference_name)
          
          nCoV.anchors <- FindIntegrationAnchors(object.list = Samples.List, normalization.method = "SCT", 
                                                 anchor.features = nCoV.features, verbose = TRUE, reference = reference_dataset)
          rm(Samples.List)
          gc()
          
        } else {
          nCoV.anchors <- FindIntegrationAnchors(object.list = Samples.List, normalization.method = "SCT", 
                                                 anchor.features = nCoV.features, verbose = TRUE)
          
          rm(Samples.List)
          gc()
          
        }
        Dataset.Integrated <- IntegrateData(anchorset = nCoV.anchors, normalization.method = "SCT", 
                                         verbose = TRUE)
      } else {
        
        nCoV <- FindIntegrationAnchors(object.list = Samples.List, dims = 1:50)
        Dataset.Integrated <- IntegrateData(anchorset = nCoV, dims = 1:50,features.to.integrate = rownames(nCoV))
        
        rm(Samples.List)
        gc()
      }
      
      #### IMPLEMENT CORRECT SAMPLE ORDERING ########################################
      
      # if (!is.na(factor_1) == TRUE) {
      # try(Dataset.Integrated@meta.data[,split_list[1]] = factor(Dataset.Integrated@meta.data[,split_list[1]], levels = factor_1))
      # }
      # if (!is.na(factor_2) == TRUE) {
      # try(Dataset.Integrated@meta.data[,split_list[2]] = factor(Dataset.Integrated@meta.data[,split_list[2]], levels = factor_2))
      # }
      
      
      # Dataset.Integrated@meta.data
      
      # Dataset.Integrated@meta.data$BTM_Others <- plyr::mapvalues(
      #   x = Dataset.Integrated@meta.data$predicted.celltype.l1, 
      #   from = c("B",       "CD4 T",      "CD8 T",       "other T", "Mono",      "other",   "DC",      "NK"),
      #   to = c(  "B cells", "T cells",    "T cells",     "T cells", "Monocytes", "Others",  "Others",  "Others")
      # )
      
      sink(paste(starting_wd, '/Starting standard analysis on integrated raw RNA data','.checkpoint',sep = ''), split = TRUE, append = FALSE)
      sink()
      cat('Starting standard analysis on integrated raw RNA data','\n')
      
      
      all.genes.COVID <- rownames(Dataset.Integrated)
      
      feat = intersect(rownames(Dataset.Integrated),feat_uni)
      
      #### PROCESS INTEGRATED DATASET ###############################################
      
      if (SCTransform_TRUE_FALSE == TRUE) {
        DefaultAssay(Dataset.Integrated) <- "SCT"
        Dataset.Integrated <- RunPCA(Dataset.Integrated, verbose = TRUE, features = all.genes.COVID, assay = "SCT")
        
      } else {
        DefaultAssay(Dataset.Integrated) <- "RNA"
        Dataset.Integrated <- ScaleData(Dataset.Integrated, features = all.genes.COVID)
        Dataset.Integrated <- FindVariableFeatures(Dataset.Integrated, selection.method = "vst")
        Dataset.Integrated <- RunPCA(Dataset.Integrated, features = VariableFeatures(object = Dataset.Integrated))
      }
      
      
      Dataset.Integrated <- RunUMAP(Dataset.Integrated, dims = 1:10, assay = "SCT")
      
      #### CLUSTERING ###############################################################
      
      Dataset.Integrated <- FindNeighbors(Dataset.Integrated, dims = 1:10)
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.01, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.05, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.1, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.2, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.4, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 0.8, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 1.2, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 1.8, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 2.4, set.seed(length(samples_list)))
      Dataset.Integrated <- FindClusters(Dataset.Integrated, resolution = 3.0, set.seed(length(samples_list)))
      
      #### NORMALIZE UMIs FOR CORRECTED COUNTS DIFFERENTIAL EXPRESSION ############
      
      Dataset.Integrated = PrepSCTFindMarkers(Dataset.Integrated, assay = 'SCT')
      
      sink(paste(starting_wd, '/Saving integrated dataset','.checkpoint',sep = ''), split = TRUE, append = FALSE)
      sink()
      cat('Saving integrated dataset','\n')
      saveRDS(Dataset.Integrated, paste(fig_names, '_Dataset.Integrated.rds', sep = ''))
      
      if (SAVE_TRUE_FALSE == TRUE) {
        
        
        if(save_image == TRUE) {
          
          save.image(paste(fig_names, '_', "Dataset.Integrated.RData",sep = ''))
          
        }
        # load(paste(fig_names, '_', "Dataset.Integrated.RData",sep = ''))
        
        
        # Dataset.Integrated = readRDS(paste(fig_names, '_Dataset.Integrated.rds', sep = ''))
      }
      
    }
  }
  if (make_figures == TRUE) {
    
    ### Get list of metadata for split UMAPs
    split_list = colnames(meta_data)[2:length(colnames(meta_data))]
    
    
    sink(paste('Making plots','.checkpoint',sep = ''), split = TRUE, append = FALSE)
    sink()
    cat('Making plots','\n')
    
    ### Generate figure for cell type prediction scores ### TO DO implement into all cell type predictions 
    
    if (filter_cell_quality == TRUE) {
      
      p <- tibble(value = nCoV.integrated@meta.data[,filter_cell_quality_score_use]) %>%
        ggplot(aes(value)) +
        geom_density(fill = 'grey', alpha = 0.8) +
        geom_vline(xintercept = filter_cell_quality_cutoff, color = 'red') +
        scale_y_continuous(name = 'Mean log-normalized expression') +
        scale_y_continuous(name = 'Density') +
        theme_bw()
      
      
      
      
      ggsave(paste(fig_names,filter_cell_quality_score_use,'_Celltype_prediction_score_distribution.png',sep = ''), p, height = 9, width = 16)
      
    }
    
    ### QC PLOT
    
    a = VlnPlot(nCoV.integrated, features = c("nFeature_RNA", "nCount_RNA", "percent.mito", "percent.rb", "percent.hg"), ncol = 6, group.by = "orig.ident", pt.size = 0)
    b = FeatureScatter(nCoV.integrated, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
    
    c = ggdraw() +
      draw_plot(a, x = 0, y = 1/2, width = 1, height = 1/2) +
      draw_plot(b, x = 0, y = 0, width = 1, height = 1/2)
    
    
    dpi = 200
    png(file=paste(fig_names, '_QC','.png', sep = ''), width = dpi*16, height = dpi*12, units = "px",res = dpi,type='cairo')
    print(c)
    dev.off()
    
    ### Get all meta data for various plots
    
    meta_data_list_plots = colnames(nCoV.integrated@meta.data)
    
    ### remove metadata that has over 40 unique values 
    
    count_unique <- rapply(nCoV.integrated@meta.data, function(x) length(unique(x))) < 40
    meta_data_list_plots = meta_data_list_plots[count_unique]
    
    ### to do finish percentage bar plots 
    
    percentage_plot = function(Seurat_Object, group.by, split.by = NA, text_angle = 45, text_size = 5, file_name = 'plot.png',
                               width = 16, height = 10, title_plot = '', order.by = NA, plot_file = 'png')
      
    ### Generate UMAPs and percentage bar plots for metadata
    
    for(meta in meta_data_list_plots) {
      Idents(nCoV.integrated) <- meta
      if (length(unique(as.character(Idents(nCoV.integrated)))) > 1) {
        
        dpi = 200
        png(file=paste(fig_names, '_',paste(meta,'.png', sep = ''), sep = ''), width = dpi*16, height = dpi*9, units = "px",res = dpi,type='cairo')
        print(DimPlot(object = nCoV.integrated, group.by = "ident", label = TRUE ,pt.size = 1.5, raster=FALSE, repel = TRUE,order = F))
        dev.off()
      }
      if (length(unique(as.character(Idents(nCoV.integrated)))) > 1) {
        
        percentage_plot(Seurat_Object = nCoV.integrated, group.by = meta,split.by = NA, file_name = paste(fig_names, '_',paste(meta,'_percentage_plot.png', sep = ''), sep = ''))
        
      }
      # }, silent = T)
    }
    
    ### Generate split UMAPs and split percentage bar plots for metadata
    
    
    for(split_ in split_list) {
      for(meta in meta_data_list_plots) {
        Idents(nCoV.integrated) <- meta
        if (length(unique(as.character(Idents(nCoV.integrated)))) > 1) {
          dpi = 200
          png(file=paste('Split_',split_,'_', fig_names, '_',paste(meta,'.png', sep = ''), sep = ''), width = dpi*32, height = dpi*9, units = "px",res = dpi,type='cairo')
          print(DimPlot(object = nCoV.integrated, group.by = "ident",split.by = split_, label = TRUE ,pt.size = 1.5, raster=FALSE, repel = TRUE))
          dev.off()
        }
        if (length(unique(as.character(Idents(nCoV.integrated)))) > 1) {
          
          percentage_plot(Seurat_Object = nCoV.integrated, group.by = meta,split.by = split_, file_name = paste('Split_',split_,'_', fig_names, '_',paste(meta,'_percentage_plot.png', sep = ''), sep = ''))
          
        }
        # }, silent = T)
      }
    }
    
    ### MARKER GENES PLOTS
    try(expr = {
      dpi = 200
      png(file=paste(fig_names, '_',paste('Marker_Genes','.png', sep = ''), sep = ''), width = dpi*32, height = dpi*16, units = "px",res = dpi,type='cairo')
      print(FeaturePlot(nCoV.integrated, reduction = "umap", features = Marker_genes))
      dev.off()
    },silent = T)
    
    ### HEATMAP CLUSTERS PLOTS
    
    if (subset_size_fig > length(rownames(nCoV.integrated@meta.data))) {
      
      subset_size_fig = length(rownames(nCoV.integrated@meta.data))
      
    }
    
    ### Generate heatmap plots for metadata
    
    count_unique_heatmap <- rapply(nCoV.integrated@meta.data, function(x) length(unique(x))) < 11
    meta_data_list_plots_heatmap = colnames(nCoV.integrated@meta.data)
    
    meta_data_list_plots_heatmap = meta_data_list_plots_heatmap[count_unique_heatmap]
    
    
    for (meta in meta_data_list_plots_heatmap) {
      
      
      # meta = 'Transduction_Stimulation'
      try(expr = {
        Idents(nCoV.integrated.Singlets) = meta
        Idents(nCoV.integrated.Singlets.subset) = meta
        
        if (file.exists(paste(fig_names, '_', meta, "_AllClusterMarkers.csv", sep = ''))) {
          
          nCoV.integrated.Singlets.markers = read.csv2(paste(fig_names, '_', meta, "_AllClusterMarkers.csv", sep = ''),sep = ',', row.names = 1)
          
        } else {
          
          nCoV.integrated.Singlets.markers <- FindAllMarkers(nCoV.integrated.Singlets, only.pos = TRUE, min.pct = 0.05, logfc.threshold = 0.1, assay = "RNA")
          
          
          write.csv(nCoV.integrated.Singlets.markers, file = paste(fig_names, '_', meta, "_AllClusterMarkers.csv", sep = ''))
          
        }
        
        top5 <- nCoV.integrated.Singlets.markers %>% group_by(cluster) %>% top_n(n = 6, wt = avg_log2FC)
        feat_hm <- top5$gene
        
        nCoV.integrated.Singlets.subset <- ScaleData(nCoV.integrated.Singlets.subset, verbose = FALSE, assay = "RNA", features = feat_hm)
        
        dpi = 200
        png(file=paste(fig_names, paste('_cluster_heatmap_',meta,'.png', sep = ''), sep = ''), width = dpi*16, height = dpi*12, units = "px",res = dpi,type='cairo')
        print(DoHeatmap(nCoV.integrated.Singlets.subset, features = feat_hm, assay = "RNA", slot = 'scale.data'))
        dev.off()
      },silent = F)
      
      
      
    }
  
    FindClusters_res_list = c('SCT_snn_res.0.01', 'SCT_snn_res.0.05', 'SCT_snn_res.0.1', 'SCT_snn_res.0.2', 'SCT_snn_res.0.4', 'SCT_snn_res.0.8', 'SCT_snn_res.1.2', 'SCT_snn_res.1.8', 'SCT_snn_res.2.4', 'SCT_snn_res.3')
    
    ### generate heatmaps for unsupervised clustering
    
    for (res in FindClusters_res_list) {
      if (length(unique(as.character(nCoV.integrated.Singlets@meta.data[, res]))) < 17 & length(unique(as.character(nCoV.integrated.Singlets@meta.data[, res]))) > 6) {
        Idents(nCoV.integrated.Singlets) <- res
        DefaultAssay(nCoV.integrated.Singlets) <- "SCT"
        Idents(nCoV.integrated.Singlets.subset) <- res
        DefaultAssay(nCoV.integrated.Singlets.subset) <- "SCT"
        if (file.exists(paste(fig_names, '_', res, "_AllClusterMarkers.csv", sep = ''))) {
          
          nCoV.integrated.Singlets.markers2 = read.csv2(paste(fig_names, '_', res, "_AllClusterMarkers.csv", sep = ''),sep = ',', row.names = 1)
          
        } else {
          
          nCoV.integrated.Singlets.markers <- FindAllMarkers(nCoV.integrated.Singlets, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, assay = "SCT")
          
          write.csv(nCoV.integrated.Singlets.markers, file = paste(fig_names, '_', res, "_AllClusterMarkers.csv", sep = ''))
          
        }
        # nCoV.integrated.Singlets.markers = read.csv2(paste(fig_names, '_', res, "_AllClusterMarkers.csv", sep = ''),sep = ',', row.names = 1)
        top5 <- nCoV.integrated.Singlets.markers %>% group_by(cluster) %>% top_n(n = 7, wt = avg_log2FC)
        feat_hm <- top5$gene
        
        nCoV.integrated.Singlets.subset <- ScaleData(nCoV.integrated.Singlets.subset, verbose = FALSE, assay = "SCT", features = feat_hm)
        
        dpi = 200
        png(file=paste(fig_names, paste('_cluster_heatmap_',res,'.png', sep = ''), sep = ''), width = dpi*16, height = dpi*12, units = "px",res = dpi,type='cairo')
        print(DoHeatmap(nCoV.integrated.Singlets.subset, features = feat_hm, assay = "SCT", slot = 'scale.data') + NoLegend())
        dev.off()
        
      } else if (length(unique(as.character(nCoV.integrated.Singlets@meta.data[, res]))) < 30 & length(unique(as.character(nCoV.integrated.Singlets@meta.data[, res]))) >= 17) {
        Idents(nCoV.integrated.Singlets) <- res
        DefaultAssay(nCoV.integrated.Singlets) <- "SCT"
        Idents(nCoV.integrated.Singlets.subset) <- res
        DefaultAssay(nCoV.integrated.Singlets.subset) <- "SCT"
        if (file.exists(paste(fig_names, '_', res, "_AllClusterMarkers.csv", sep = ''))) {
          
          nCoV.integrated.Singlets.markers = read.csv2(paste(fig_names, '_', res, "_AllClusterMarkers.csv", sep = ''),sep = ',', row.names = 1)
          
        } else {
          
          nCoV.integrated.Singlets.markers <- FindAllMarkers(nCoV.integrated.Singlets, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, assay = "SCT")
          
          write.csv(nCoV.integrated.Singlets.markers, file = paste(fig_names, '_', res, "_AllClusterMarkers.csv", sep = ''))
          
        }
        
        
        # nCoV.integrated.Singlets.markers = read.csv2(paste(fig_names, '_', res, "_AllClusterMarkers.csv", sep = ''),sep = ',', row.names = 1)
        top5 <- nCoV.integrated.Singlets.markers %>% group_by(cluster) %>% top_n(n = 4, wt = avg_log2FC)
        feat_hm <- top5$gene
        
        nCoV.integrated.Singlets.subset <- ScaleData(nCoV.integrated.Singlets.subset, verbose = FALSE, assay = "SCT", features = feat_hm)
        
        dpi = 200
        png(file=paste(fig_names, paste('_cluster_heatmap_',res,'.png', sep = ''), sep = ''), width = dpi*16, height = dpi*12, units = "px",res = dpi,type='cairo')
        print(DoHeatmap(nCoV.integrated.Singlets.subset, features = feat_hm, assay = "SCT", slot = 'scale.data') + NoLegend())
        dev.off()
        
      }
    }
    
    
    
  }
  
  ##################################################################################################################################
  ########################################### PLOTS DONE ###########################################################################
  ##################################################################################################################################
  
  
  if(save_image == TRUE) {
    sink(paste('Saving final workspace','.checkpoint',sep = ''), split = TRUE, append = FALSE)
    sink()
    cat('Saving final workspace','\n')
    
    
    
    save.image(paste(fig_names, '_', "nCoV.integrated.Final_Workspace.RData",sep = ''))
  }
  stop("finished run")
  if (str_sub(getwd(), 1,1) != 'C') {
    quit(save = 'no')
  }
}
