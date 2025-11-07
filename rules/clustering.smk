rule clustering:
    input:
        rds=CLUSTERING_INPUT
    output:
        png=paths.clustering.png,
        rds=paths.clustering.rds
    benchmark:
        "benchmark/{sample}_clustering.tab"
    log:
        "log/{sample}_clustering.log"
    conda:
        "../envs/seurat.yaml"
    params:
        samid=SAMID
    script:
        "../source/r/clustering.R"
