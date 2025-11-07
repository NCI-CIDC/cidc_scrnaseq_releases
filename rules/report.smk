rule render_report:
    input:
        rds=rules.clustering.output.rds,
        metadata=rules.check_additional_metadata.output.csv,
        qc_plot_pre=rules.qc.output.plot,
        qc_ncell_pre=rules.qc.output.ncell,
        doublet_plot=rules.doublet_detection.output.plot,
        density_plot=rules.annotation_postprocessing.output.png,
        azimuth_txt=rules.azimuth.output.txt if config["cell_type_annotation"]["azimuth"] == "TRUE" else [],
        ts_txt=rules.tabula_sapiens.output.txt if config["cell_type_annotation"]["ts"] == "TRUE" else [],
        custom_txt=rules.custom.output.txt if config["cell_type_annotation"]["custom"] == "TRUE" else [],
        cluster_plot=rules.clustering.output.png
    output:
        qc=paths.report.qc,
        heatmap=paths.report.heatmap,
        azimuth_a=paths.report.azimuth_a if config["cell_type_annotation"]["azimuth"] == "TRUE" else [],
        ts_a=paths.report.ts_a if config["cell_type_annotation"]["ts"] == "TRUE" else [],
        custom_a=paths.report.custom_a if config["cell_type_annotation"]["custom"] == "TRUE" else [],
        r=paths.report.r,
        html=paths.report.html
    benchmark:
        "benchmark/{sample}_render_report.tab"
    log:
        "log/{sample}_render_report.log"
    conda:
        "../envs/seurat.yaml"
    params:
       functions=SOURCEDIR+"/r/functions.R",
       dir=PREDIR+"/report",
       sample="{sample}",
       sctransform=config["normalization"]["sctransform"],
       remove_doublet=config["doublet_detection"]["remove_doublet"],
       filter=config["annotation_postprocessing"]["filter"],
       filter_score=config["annotation_postprocessing"]["filter_score"],
       filter_ref=config["annotation_postprocessing"]["filter_ref"],
       filter_lvl=config["annotation_postprocessing"]["filter_lvl"],
       subset=config["annotation_postprocessing"]["subset"],
       ref=config["annotation_postprocessing"]["ref"],
       lvl=config["annotation_postprocessing"]["lvl"],
       type=config["annotation_postprocessing"]["type"],
       hla_ig=config["filter"]["hla_ig"],
       mt=config["filter"]["mt"],
       rb=config["filter"]["rb"],
       hb=config["filter"]["hb"],
       azimuth=config["cell_type_annotation"]["azimuth"],
       azimuth_ref=config["cell_type_annotation"]["azimuth_ref"],
       azimuth_lvl=config["cell_type_annotation"]["azimuth_lvl"],
       ts=config["cell_type_annotation"]["ts"],
       ts_lvl=config["cell_type_annotation"]["ts_lvl"],
       custom=config["cell_type_annotation"]["custom"],
       azimuth_b=paths.report.azimuth_b,
       ts_b=paths.report.ts_b,
       custom_b=paths.report.custom_b,
       report_template=SOURCEDIR+"/r/report-template.R"
    script:
        "../source/r/render-report.R"
