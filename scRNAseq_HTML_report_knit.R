#' # Essex Single Cell `r fig_names` `r meta_data[i,1]` report
#' ---
#' # Run metadata:
#' ---
kbl(cbind(meta_data[i,]))%>%
  kable_styling() %>%
  scroll_box(width = "100%", height = "100px")
#' ---
#' # Run parameters:
#' ---
#' ## Standard SCT normalization T/F: `r SCTransform_TRUE_FALSE`
#' ## Remove Doublets T/F: `r remove_doublets`
#' ## Filter cell type quality scores T/F: `r filter_cell_quality` score cutoff: `r filter_cell_quality_cutoff`
#' ## Remove HLA/IGH/IGK/IGL genes T/F: `r remove_genes_HLA_IG`
#' ## Remove mitochondrial genes T/F: `r remove_genes_MT`
#' ## Remove ribosomal genes T/F: `r remove_genes_RIBO`
#' ## Subset specfic celltype genes T/F: `r subset_celltype_TRUE_FALSE` if so: `r subset_celltype `
#' ---
#' ## QC summary plots pre and post filtering
#' ---
#' ## QC pre filtering. Sample contains `r ncell_pre` cells
#+ fig.width=16, fig.height=9
qc_orig
#' ---
#' ## QC post filtering. Sample contains `r ncell_post` cells
#+ fig.width=16, fig.height=9
qc
#' ## Cell type prediction quality density plot
#' ---
#+ fig.width=16, fig.height=9
p_qc
#' ## UMAP cell type 1 `r celltype1`
#' ---
#+ fig.width=16, fig.height=9
UMAP_celltype_l1 
#' ## UMAP cell type 2 if exists `r celltype2`
#' ---
#+ fig.width=16, fig.height=9
UMAP_celltype_l2
#' ## UMAP doublets detection*
#' ---
#+ fig.width=16, fig.height=9
UMAP_doublets
#' ## A UMAP of clustering
#' ---
#+ fig.width=16, fig.height=9
UMAP_clusters
#' ## A QC Gene counts summary plot
#' ---
#+ fig.width=16, fig.height=9
Heatmap_cluster_Genes
#' ## Top 5 highest expressed genes per cluster
#' ---
kbl(cbind(top5))%>%
  kable_styling() %>%
  scroll_box(width = "100%", height = "250px")

#' ## Notes
#'
#' 1. Notes
#' 1. Notes