rule dimensionality_reduction:
    input:
        rds=rules.normalization.output.rds
    output:
        pca=paths.dimensionality_reduction.pca,
        vizdim=paths.dimensionality_reduction.vizdim,
        heatmap=paths.dimensionality_reduction.heatmap,
        umap=paths.dimensionality_reduction.umap,
        rds=paths.dimensionality_reduction.rds
    benchmark:
        "benchmark/{sample}_dimensionality_reduction.tab"
    log:
        "log/{sample}_dimensionality_reduction.log"
    conda:
        "../envs/seurat.yaml"
    script:
        "../source/r/dimensionality-reduction.R"
