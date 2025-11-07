rule doublet_detection:
    input:
        rds=rules.dimensionality_reduction.output.rds
    output:
        plot=paths.doublet_detection.plot,
        rds=paths.doublet_detection.rds,
        bcmvn=paths.doublet_detection.bcmvn
    benchmark:
        "benchmark/{sample}_doublet_detection.tab"
    log:
        "log/{sample}_doublet_detection.log"
    conda:
        "../envs/seurat.yaml"
    params:
        sctransform=config["normalization"]["sctransform"],
        rate=config["doublet_detection"]["rate"],
        remove_doublet=config["doublet_detection"]["remove_doublet"],
        wd=PREDIR+"/doublet_detection/{sample}/",
        sample="{sample}"
    threads: config["doublet_threads"]
    script:
        "../source/r/doublet-detection.R"
