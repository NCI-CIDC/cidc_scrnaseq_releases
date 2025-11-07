create_custom_celltype_reference = function(counts_file_csv, metadata_file_csv) {
  
  
  library(earlycross)
  library(Seurat)
  library(stringr)
  library(SeuratDisk)
  library(data.table)
  
  counts = as.data.frame(data.table::fread(counts_file_csv,sep = ',',showProgress = T))
  
  rownames(counts) = counts$V1
  counts$V1 = NULL
  
  meta.data = read.table(metadata_file_csv,sep = ',')
  
  Tabula_Sapiens_Dataset = CreateSeuratObject(counts = counts,meta.data = meta.data)
  
  NormalizeData(object = Tabula_Sapiens_Dataset, normalization.method = "LogNormalize", scale.factor = 10000, margin = 1)
  gc()
  Tabula_Sapiens_Dataset = ScaleData(Tabula_Sapiens_Dataset,features = rownames(Tabula_Sapiens_Dataset),assay = 'RNA')
  gc()
  Tabula_Sapiens_Dataset = FindVariableFeatures(object = Tabula_Sapiens_Dataset)
  gc()
  Tabula_Sapiens_Dataset = RunPCA(Tabula_Sapiens_Dataset, verbose = TRUE)
  gc()
  Tabula_Sapiens_Dataset = SCTransform(Tabula_Sapiens_Dataset)
  gc()
  Tabula_Sapiens_Dataset = RunPCA(Tabula_Sapiens_Dataset, verbose = TRUE)
  Tabula_Sapiens_Dataset = RunUMAP(Tabula_Sapiens_Dataset, dims = 1:10, verbose = TRUE)
  gc()
  saveRDS(Tabula_Sapiens_Dataset, file = 'custom_reference.rds')
  
  
}

create_custom_celltype_reference(counts_file_csv = 'counts.csv', metadata_file_csv = 'metadata.csv')