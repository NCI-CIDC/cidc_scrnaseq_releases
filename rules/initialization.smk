## Set up directory structure based on dirs supplied in config
## Ignores non-zero exit status returned when any directories already exist
rule directory_setup:
    output:
        dirs="progress/dirs.done"
    params:
        subdirs=SUBDIRS
    threads:1
    shell:
        '''
          mkdir {params.subdirs} -p 2> /dev/null
          touch {output}
        '''

## Download reference genome fa, fai, and supporting gtf annotation
rule retrieve_reference_genome:
    input:
        dirs=rules.directory_setup.output.dirs
    output:
        fa=paths.ref_files.fa,
        fai=paths.ref_files.fai,
        gtf=paths.ref_files.gtf
    benchmark:
        "benchmark/retrieve_reference_genome.tab"
    log:
        "log/retrieve_reference_genome.log"
    params:
        fa_uri=GENOME_FA_URI,
        fai_uri=GENOME_FAI_URI,
        gtf_uri=GENOME_GTF_URI,
        cloud=CLOUD
    priority: 1000
    threads: 1
    shell:
        '''
          echo "{params.cloud} cp {params.fa_uri} {params.fai_uri} {params.gtf_uri} ref_files" | tee {log}
          {params.cloud} cp {params.fa_uri} {params.fai_uri} {params.gtf_uri} ref_files 2>> {log}
        '''

## Download built star_index files for the specified genome
rule retrieve_star_index:
    input:
        dirs=rules.directory_setup.output.dirs,
        fa=rules.retrieve_reference_genome.output.fa
    output:
        done="progress/retrieve_star_index.done"
    benchmark:
        "benchmark/retrieve_star_index.tab"
    log:
        "log/retrieve_star_index.log"
    params:
        star_uri=GENOME_STAR_URI,
        cloud=CLOUD
    priority: 1000
    threads: 1
    shell:
        '''
          echo "{params.cloud} cp -r {params.star_uri} ref_files && touch {output.done}" | tee {log}
          {params.cloud} cp -r {params.star_uri} ref_files && touch {output.done} 2>> {log}
        '''

## Retrieve the barcode list for use in STAR solo
rule retrieve_barcode_whitelist:
    output:
        barcode=paths.ref_files.v3 if config["version"]=='v3' else paths.ref_files.v4 if config["version"]=='v4' else paths.ref_files.v2
    benchmark:
        "benchmark/retrieve_barcode_whitelist.tab"
    log:
        "log/retrieve_barcode_whitelist.log"
    params:
        barcode_uri=BARCODE_URI,
        cloud=CLOUD
    shell:
        '''
          echo "{params.cloud} cp {params.barcode_uri} {output.barcode}" | tee {log}
          {params.cloud} cp {params.barcode_uri} {output.barcode} 2>> {log}
        '''

## Install SeuratWrappers, DoubletFinder, and SeuratData (version 0.2.2.9001)
rule install_packages:
    output:
        csv=PREDIR+"/R_package_versions.csv"
    benchmark:
        "benchmark/install_packages.tab"
    log:
        "log/install_packages.log"
    conda:
        "../envs/seurat.yaml"
    script:
        "../source/r/install-packages.R"

## Install the specified reference for use in rule azimuth for cell type annotation
rule install_azimuth_ref:
    input:
        packages=rules.install_packages.output.csv
    output:
        done=PREDIR+"/progress/install_azimuth_ref.done"
    benchmark:
        "benchmark/install_azimuth_ref.tab"
    log:
        "log/install_azimuth_ref.log"
    conda:
        "../envs/seurat.yaml"
    params:
        ref=config["cell_type_annotation"]["azimuth_ref"]
    script:
        "../source/r/install-azimuth-ref.R"

## Retrieve the specified reference for use in rule tabula_sapiens for cell type annotation
rule retrieve_ts_ref:
    output:
        ts_ref=TS_PATH
    benchmark:
        "benchmark/retrieve_ts_ref.tab"
    log:
        "log/retrieve_ts_ref.log"
    params:
        uri=config["cell_type_annotation"]["ts_ref"],
        cloud=CLOUD
    shell:
        '''
          echo "{params.cloud} cp {params.uri} ref_files" | tee {log}
          {params.cloud} cp {params.uri} ref_files 2>> {log}
        '''

## THIS RULE MIGHT BE DELETED!
## Retrieve the specified reference for use in rule custom for cell type annotation
rule retrieve_custom_ref:
    output:
        custom_ref=CUSTOM_PATH
    benchmark:
        "benchmark/retrieve_custom_ref.tab"
    log:
        "log/retrieve_custom_ref.log"
    params:
        uri=config["cell_type_annotation"]["custom_ref"],
        cloud=CLOUD
    shell:
        '''
          echo "{params.cloud} cp {params.uri} ref_files" | tee {log}
          {params.cloud} cp {params.uri} ref_files 2>> {log}
        '''

## Retrieve the counts CSV and metadata CSV to generate the custom reference for cell type annotation
rule retrieve_custom_files:
    output:
        counts=CUSTOM_COUNTS,
        metadata=CUSTOM_METADATA
    benchmark:
        "benchmark/retrieve_custom_files.tab"
    log:
        "log/retrieve_custom_files.log"
    params:
        counts=config["cell_type_annotation"]["custom_counts"],
        metadata=config["cell_type_annotation"]["custom_metadata"],
        cloud=CLOUD
    shell:
        '''
          echo "{params.cloud} cp {params.counts} {params.metadata} ref_files" | tee {log}
          {params.cloud} cp {params.counts} {params.metadata} ref_files 2>> {log}
        '''
## Create custom reference
rule create_custom_ref:
    input:
        counts=rules.retrieve_custom_files.output.counts,
        metadata=rules.retrieve_custom_files.output.metadata,
        packages=rules.install_packages.output.csv
    output:
        txt=paths.ref_files.custom_txt,
        rds=paths.ref_files.custom_ref
    benchmark:
        "benchmark/create_custom_ref.tab"
    log:
        "log/create_custom_ref.log"
    conda:
        "../envs/seurat.yaml"
    threads: config["custom_ref_threads"]
    script:
        "../source/r/create-custom-ref.R"
