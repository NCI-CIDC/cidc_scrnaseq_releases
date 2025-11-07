rule normalization:
    input:
        rds=rules.filter.output.rds
    output:
        rds=paths.normalization.rds,
        plot=paths.normalization.plot
    benchmark:
        "benchmark/{sample}_normalization.tab"
    log:
        "log/{sample}_normalization.log"
    conda:
        "../envs/seurat.yaml"
    params:
        sctransform=config["normalization"]["sctransform"],
        imputation=config["normalization"]["imputation"],
        nfeatures=config["normalization"]["nfeatures"]
    threads: config["normalization_threads"]
    script:
        "../source/r/normalization.R"
