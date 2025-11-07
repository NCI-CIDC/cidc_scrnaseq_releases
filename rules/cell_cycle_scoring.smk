rule cell_cycle_scoring:
    input:
        rds=paths.doublet_detection.rds if config["doublet_detection"]["detect"] == "TRUE" else rules.dimensionality_reduction.output.rds
    output:
        ridgeplot=paths.cell_cycle_scoring.ridgeplot if config["cell_cycle_scoring"]["cell_cycle_score"] == "TRUE" else [],
        rds=paths.cell_cycle_scoring.rds
    benchmark:
        "benchmark/{sample}_cell_cycle_scoring.tab"
    log:
        "log/{sample}_cell_cycle_scoring.log"
    conda:
        "../envs/seurat.yaml"
    params:
        cell_cycle_score=config["cell_cycle_scoring"]["cell_cycle_score"],
        gene1=config["cell_cycle_scoring"]["gene1"],
        gene2=config["cell_cycle_scoring"]["gene2"],
        gene3=config["cell_cycle_scoring"]["gene3"],
        gene4=config["cell_cycle_scoring"]["gene4"]
    script:
        "../source/r/cell-cycle-scoring.R"
