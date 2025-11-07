## Map reads to the reference genome using STAR solo and output sorted bam
rule run_star:
    input:
        done=rules.retrieve_star_index.output.done,
        fq1=paths.input.input_fastq_1,
        fq2=paths.input.input_fastq_2,
        barcode=rules.retrieve_barcode_whitelist.output.barcode
    output:
        bam=paths.star.bam,
        mtx_filtered=paths.star.mtx_filtered,
        barcodes_filtered=paths.star.barcodes_filtered,
        features_filtered=paths.star.features_filtered,
        mtx_raw=paths.star.mtx_raw,
        barcodes_raw=paths.star.barcodes_raw,
        features_raw=paths.star.features_raw
    benchmark:
        'benchmark/{sample}_run_star.tab'
    log:
        'log/{sample}_run_star.log'
    conda:
        "../envs/star.yaml"
    params:
        sample='{sample}',
        barcode=BARCODE_URI,
        soloUMIlen=SOLO_UMI_LEN,
        barcode_length=config["barcode_length"]
    priority: 4
    threads: config["star"]
    shell:
        '''
          echo "STAR --runThreadN {threads} --genomeDir ref_files/star_index \
          --readFilesIn {input.fq2} {input.fq1} --readFilesCommand zcat \
          --soloType CB_UMI_Simple --soloCBwhitelist {input.barcode} \
          --soloUMIlen {params.soloUMIlen} --clipAdapterType CellRanger4 \
          --outFilterScoreMin 30 --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
          --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR \
          --outSAMattributes CR UR CY UY CB UB --outSAMtype BAM SortedByCoordinate \ 
          --soloBarcodeReadLength {params.barcode_length} --soloCellFilter EmptyDrops_CR \
          --outFileNamePrefix star/{params.sample}. " | tee {log}

          STAR --runThreadN {threads} --genomeDir ref_files/star_index \
          --readFilesIn {input.fq2} {input.fq1} --readFilesCommand zcat \
          --soloType CB_UMI_Simple --soloCBwhitelist {input.barcode} \
          --soloUMIlen {params.soloUMIlen} --clipAdapterType CellRanger4 \
          --outFilterScoreMin 30 --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
          --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR \
          --outSAMattributes CR UR CY UY CB UB --outSAMtype BAM SortedByCoordinate \
          --soloBarcodeReadLength {params.barcode_length} --soloCellFilter EmptyDrops_CR \
          --outFileNamePrefix star/{params.sample}. 2>> {log}

          ## Export rule env details
          conda env export --no-builds > info/star.info
        '''

## Index BAM
rule index_bam:
    input:
        bam=rules.run_star.output.bam
    output:
        idx=paths.star.index
    benchmark:
        'benchmark/{sample}_index_bam.tab'
    log:
        'log/{sample}_index_bam.log'
    conda:
        SOURCEDIR+"/../envs/samtools.yaml"
    params:
        sample='{sample}'
    priority: 5
    threads: max(1,min(8,NCORES))
    shell:
        '''
          echo "samtools index -@ {threads} {input.bam}" > {log}
          samtools index -@ {threads} {input.bam} 2>> {log}
        '''

## Run FASTQC
rule fastqc:
    input:
        rules.run_star.output.bam
    output:
        targz=paths.fastqc.targz
    benchmark:
        'benchmark/{sample}_fastqc.tab'
    log:
        'log/{sample}_fastqc.log'
    conda:
        SOURCEDIR+"/../envs/fastqc.yaml"
    params:
        sample='{sample}',
        fq_base='fastqc/{sample}.Aligned.sortedByCoord.out_fastqc',
        fq_zip='fastqc/{sample}.Aligned.sortedByCoord.out_fastqc.zip',
        fq_html='fastqc/{sample}.Aligned.sortedByCoord.out_fastqc.html'
    priority: 1
    threads: 1
    shell:
        '''
          echo "fastqc {input} -q -o fastqc" > {log}
          fastqc {input} -q -o fastqc 2>> {log}

          ## unzip, remove zipped results, HTML duplicate, and tarball results
          unzip -qq {params.fq_zip} -d {params.fq_base} && tar -zcf {output.targz} {params.fq_base} && rm -r {params.fq_zip} {params.fq_html} {params.fq_base}

          ## export rule env details
          conda env export --no-builds > info/fastqc.info
        '''

## Run RSEQC bam_stat.py
rule bam_qc:
    input:
        bam=rules.run_star.output.bam,
        idx=rules.index_bam.output.idx
    output:
        paths.rseqc.bamqc_txt
    benchmark:
        'benchmark/{sample}_bam_qc.tab'
    log:
        'log/{sample}_bam_qc.log'
    conda:
        SOURCEDIR+"/../envs/rseqc.yaml"
    params:
        sample='{sample}'
    priority: 1
    threads: 1
    shell:
        '''
          echo "bam_stat.py -i {input.bam} > {output}" | tee {log}
          bam_stat.py -i {input.bam} > {output} 2>> {log}
        '''

## Run RSEQC read_gc.py
rule bam_gc:
    input:
        bam=rules.run_star.output.bam,
        idx=rules.index_bam.output.idx
    output:
        r=paths.rseqc.bamgc_r,
        txt=paths.rseqc.bamgc_txt
    benchmark:
        'benchmark/{sample}_bam_gc.tab'
    log:
        'log/{sample}_bam_gc.log'
    conda:
        SOURCEDIR+"/../envs/rseqc.yaml"
    params:
        sample='{sample}'
    priority: 1
    threads: 1
    shell:
      '''
        echo "read_GC.py -i {input.bam} -o rseqc/{params.sample}" | tee {log}
        read_GC.py -i {input.bam} -o rseqc/{params.sample} 2>> {log}

        ## R script to get txt output info
        echo "out=as.vector(summary(gc));dta = data.frame('{params.sample}',out[1],out[2],out[3],out[4],out[5],out[6]);write.table(dta,file='{output.txt}',sep="\t",row.names=F,col.names=F,quote=F);" >> {output.r}
        sed -i "s/pdf/png/g" {output.r} 
        sed -i 's/main=""/main="{params.sample}"/g' {output.r} 
        Rscript --vanilla --quiet {output.r}

        ## export rule env details
        conda env export --no-builds > info/rseqc.info
      '''

