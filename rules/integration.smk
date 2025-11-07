rule integration:
    input:
        rds=expand(rules.clustering.output.rds, sample=SAMID)
    output:
        rds=paths.integration.rds
    benchmark:
        "benchmark/integration.tab"
    log:
        "log/integration.log"
    conda:
        "../envs/seurat.yaml"
    params:
        sctransform=config["normalization"]["sctransform"],
        nfeatures=config["integration"]["nfeatures"],
        ref=config["integration"]["ref"]
    threads: config["integration_threads"]
    script:
        "../source/r/integration.R"

rule integration_plotting:
    input:
        rds=rules.integration.output.rds,
        csv=directory(paths.integration.markers_csv) if config["integration"]["markers_csv"] == "TRUE" else [],
        metadata=rules.check_additional_metadata.output.csv
    output:
        filter=paths.integration.filter if config["annotation_postprocessing"]["filter"] == "TRUE" else [],
        qc=paths.integration.qc,
        csv=directory(paths.integration.markers_csv) if config["integration"]["markers_csv"] == "FALSE" else [],
        umap=directory(paths.integration.umap),
        percent=directory(paths.integration.percent),
        umap_split=directory(paths.integration.umap_split),
        percent_split=directory(paths.integration.percent_split),
        genes=directory(paths.integration.genes),
        heatmap=directory(paths.integration.heatmap)
    benchmark:
        "benchmark/integration_plotting.tab"
    log:
        "log/integration_plotting.log"
    conda:
        "../envs/seurat.yaml"
    params:
        functions=SOURCEDIR+"/r/functions.R",
        azimuth_ref=config["cell_type_annotation"]["azimuth_ref"],
        ts_ref=config["cell_type_annotation"]["ts_ref"],
        filter=config["annotation_postprocessing"]["filter"],
        filter_ref=config["annotation_postprocessing"]["filter_ref"],
        filter_lvl=config["annotation_postprocessing"]["filter_lvl"],
        filter_score=config["annotation_postprocessing"]["filter_score"],
        genes=config["integration"]["genes"],
        markers_csv=config["integration"]["markers_csv"],
        sctransform=config["normalization"]["sctransform"],
        dir=PREDIR+"/integration",
        subset=config["integration"]["subset"],
        subset_size=config["integration"]["subset_size"],
        assay=config["integration"]["assay"],
    threads: config["integration_threads"]
    script:
        "../source/r/integration-plotting.R"

rule targz_integration_plotting:
    input:
        filter=rules.integration_plotting.output.filter,
        qc=rules.integration_plotting.output.qc,
        csv=directory(paths.integration.markers_csv),
        umap=rules.integration_plotting.output.umap,
        percent=rules.integration_plotting.output.percent,
        umap_split=rules.integration_plotting.output.umap_split,
        percent_split=rules.integration_plotting.output.percent_split,
        genes=rules.integration_plotting.output.genes,
        heatmap=rules.integration_plotting.output.heatmap
    output:
        targz=paths.integration.targz
    benchmark:
        "benchmark/targz_integration_plotting.tab"
    log:
        "log/targz_integration_plotting.log"
    params:
        dir=PREDIR+"/integration/",
        filter=paths.integration.filter if config["annotation_postprocessing"]["filter"] == "TRUE" else []
    shell:
        '''
          echo "tar -czf {output.targz} -C {params.dir} {params.filter} heatmap_plots marker_genes_plots \
          markers percent_plots qc.png split_percent_plots split_umap_plots umap_plots" | tee {log}

          tar -czf {output.targz} -C {params.dir} {params.filter} heatmap_plots marker_genes_plots \
          markers percent_plots qc.png split_percent_plots split_umap_plots umap_plots 2>> {log}
        '''
