rule check_additional_metadata:
    input:
        metadata=METADATA_CSV
    output:
        csv=paths.qc.csv
    benchmark:
        "benchmark/check_additional_metadata.tab"
    log:
        "log/check_additional_metadata.log"
    script:
        "../source/r/check-additional-metadata.R"

rule create_rds:
    input:
        packages=rules.install_packages.output.csv,
        mtx=rules.run_star.output.mtx_filtered if config["workflow"] != "10x" else [],
        barcodes=rules.run_star.output.barcodes_filtered if config["workflow"] != "10x" else [],
        features=rules.run_star.output.features_filtered if config["workflow"] != "10x" else [],
        tenx_dir=lambda wildcards: TENX_DIR.at[wildcards.sample, "tenx_dir"] if config["workflow"] == "10x" else [],
        csv=rules.check_additional_metadata.output.csv
    output:
        rds=paths.qc.rds
    benchmark:
        "benchmark/{sample}_create_rds.tab"
    log:
        "log/{sample}_create_rds.log"
    conda:
        "../envs/seurat.yaml"
    params:
        dir=PREDIR+"/star/{sample}.Solo.out/Gene/filtered",
        sample="{sample}",
        min_cells=config["qc"]["min_cells"],
        min_features=config["qc"]["min_features"],
        workflow=config["workflow"]
    script:
        "../source/r/create-rds.R"

rule qc:
    input:
        rds=rules.create_rds.output.rds
    output:
        vln=paths.qc.vln,
        scatter=paths.qc.scatter,
        rds=paths.qc.rds_qc,
        plot=paths.qc.plot,
        ncell=paths.qc.ncell
    benchmark:
        "benchmark/{sample}_qc.tab"
    log:
        "log/{sample}_qc.log"
    conda:
        "../envs/seurat.yaml"
    params:
        sample="{sample}"
    script:
        "../source/r/qc.R"
