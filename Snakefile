#############################################################################################################
# pipeline_template
#
# This program is free software that contains third party software subject to various licenses, 
# namely, the GNU General Public License version 3 (or later), the GNU Affero General Public License 
# version 3 (or later), and the LaTeX Project Public License v.1.3(c). A list of the software contained 
# in this program, including the applicable licenses, can be accessed here: 
#
# You can redistribute and/or modify this program, including its components, only under the terms of 
# the applicable license(s).  
#
# This program is distributed in the hope that it will be useful, but "as is," WITHOUT ANY WARRANTY; 
# without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
#
#
# Program:  Snakefile
# Version:  0.1
# Author:   Sami R. Cherikh, Travis L. Jensen
# Purpose:  Main snakefile for workflow template.
# Input:    Sample fastq files stored in a cloud location (google cloud, aws)
# Output:   'sample_metadata.csv','rseqc/bam_qc_parsed.tab', 'rseqc/bam_gc_parsed.tab'
#############################################################################################################

## Import modules
import shutil
import logging as _logging
import psutil
import os
from pathlib import Path
from box import Box
import yaml
import pandas as pd
from typing import Literal

wildcard_constraints:
    sample="[^_]+"


##############################
#       CONFIGURATION        #
##############################
# Specify YAML config file location
CONFIG_PATH = "config/config.yaml"
configfile: CONFIG_PATH

# Directories
# working output dir
PREDIR     = config["predir"]
# source dir for supporting scripts
SOURCEDIR  = config["srcdir"]
# analysis data results and reporting within working dir
DATADIR    = PREDIR+'/analysis/data'
REPDIR     = PREDIR+'/analysis/report'
# path location for the sample_metadata.csv
METADATA_CSV = os.path.join(os.path.dirname(SOURCEDIR), config["sample_metadata"])

# Use the source dir to import helper modules
try:
    sys.path.append(SOURCEDIR+'/python')
    import trimadapters
    import getfile
    import putfile
    import utils
    import time
except:
    print("The srcdir value in the config file has not been properly configured. \
           Please configure the config/config.yaml file and try again.")

#added back in for to_log and to_benchmark functions
include: "./rules/common.smk"


## create file accessor
paths = create_path_accessor()

## read in reference genome locations file
reference_df = pd.read_table(config["reference"], sep=",")
#print(reference_df)
## read in sample metadata file
sample_metadata_df = pd.read_table(config["sample_metadata"], sep=",", keep_default_na=False, comment = "#")

# Reference genome and GTF from Cell Ranger version 8.1.0 
GENOME_FA_URI = reference_df.loc[reference_df["ref_file_name"]=="genome_fa", "google_bucket_URI"].item()
GENOME_FAI_URI = reference_df.loc[reference_df["ref_file_name"]=="genome_fai", "google_bucket_URI"].item()
GENOME_GTF_URI = reference_df.loc[reference_df["ref_file_name"]=="genome_gtf", "google_bucket_URI"].item()

# Index data for STAR solo
GENOME_STAR_URI = reference_df.loc[reference_df["ref_file_name"]=="genome_star_index", "google_bucket_URI"].item()

# Barcode whitelist used for STAR solo
if config["version"] == "v3":
    BARCODE_URI = reference_df.loc[reference_df["ref_file_name"]=="barcode_v3", "google_bucket_URI"].item()
    SOLO_UMI_LEN = "12"
elif config["version"] == "v4":
    BARCODE_URI = reference_df.loc[reference_df["ref_file_name"]=="barcode_v4", "google_bucket_URI"].item()
    ## This option needs to be checked for V4.
    SOLO_UMI_LEN = "12"
else:
    BARCODE_URI = reference_df.loc[reference_df["ref_file_name"]=="barcode_v2", "google_bucket_URI"].item()
    SOLO_UMI_LEN = "10"

def ref_path(gcp_uri: str) -> Path:
    """
    Constructs a local file path based on the provided GCP URI string.

    Parameters
    ----------
    gcp_uri : str
        The GCP URI or path as a string.

    Returns
    -------
    Path
        A Path object representing the local file path for the reference file.
    """
    name = os.path.basename(gcp_uri)
    path = Path(PREDIR) / "ref_files" / name
    return path

## Generate the output path for the reference file URI. The reference dataframe is not used to hold these references
## since they can vary and are not set.
TS_PATH = ref_path(config["cell_type_annotation"]["ts_ref"])
CUSTOM_PATH = ref_path(config["cell_type_annotation"]["custom_ref"])
CUSTOM_COUNTS = ref_path(config["cell_type_annotation"]["custom_counts"])
CUSTOM_METADATA = ref_path(config["cell_type_annotation"]["custom_metadata"])

#print(TS_PATH)
#print(CUSTOM_PATH)
#print(CUSTOM_COUNTS)
#print(CUSTOM_METADATA)

def custom_input(azimuth: Literal["TRUE", "FALSE"], ts: Literal["TRUE", "FALSE"], paths: Box) -> Path:
    """
    Returns the appropriate Path object for an RDS file to use as an input based on whether the Azimuth
    and/or Tabula Sapiens cell type annotations were performed.

    Parameters
    ----------
    azimuth : Literal["TRUE", "FALSE"]
        Indicates whether Azimuth cell type annotation was performed.
        - "TRUE": Azimuth cell type annotation was performed.
        - "FALSE": Azimuth cell type annotation was not performed.
    ts : Literal["TRUE", "FALSE"]
        Indicates whether Tabula Sapiens cell type annotation was performed.
        - "TRUE": Tabula Sapiens cell type annotation was performed.
        - "FALSE": Tabula Sapiens cell type annotation was not performed.
    paths : Box
        An instance of Box containing the paths for the reference files
        structured with file aliases corresponding to different data files.

    Returns
    -------
    Path
        A Path object representing the local file path for the selected RDS file
        based on the specified annotation methods.
    """
    if azimuth=="FALSE" and ts=="FALSE":
        input = paths.cell_cycle_scoring.rds
    elif azimuth=="TRUE" and ts=="FALSE":
        input = paths.cell_type_annotation.rds_azimuth
    elif azimuth=="TRUE" and ts=="TRUE":
        input = paths.cell_type_annotation.rds_ts
    elif azimuth=="FALSE" and ts=="TRUE":
        input = paths.cell_type_annotation.rds_ts
    return input

## Return the input for rule custom depending on if the Azimuth and Tabula Sapiens modules were performed
CUSTOM_INPUT = custom_input(config["cell_type_annotation"]["azimuth"], config["cell_type_annotation"]["ts"], paths)
#print(CUSTOM_INPUT)

def annot_postprocess_input(azimuth: Literal["TRUE", "FALSE"], ts: Literal["TRUE", "FALSE"], custom: Literal["TRUE", "FALSE"], paths: Box) -> Path:
    """
    Returns the appropriate Path object for an RDS file to use as an input based on whether the Azimuth,
    Tabula Sapiens, and/or custom cell type annotations were performed.

    Parameters
    ----------
    azimuth : Literal["TRUE", "FALSE"]
        Indicates whether Azimuth cell type annotation was performed.
        - "TRUE": Azimuth cell type annotation was performed.
        - "FALSE": Azimuth cell type annotation was not performed.
    ts : Literal["TRUE", "FALSE"]
        Indicates whether Tabula Sapiens cell type annotation was performed.
        - "TRUE": Tabula Sapiens cell type annotation was performed.
        - "FALSE": Tabula Sapiens cell type annotation was not performed.
    custom : Literal["TRUE", "FALSE"]
        Indicates whether a custom cell type annotation was performed.
        - "TRUE": Custom cell type annotation was performed.
        - "FALSE": Custom cell type annotation was not performed.
    paths : Box
        An instance of Box containing the paths for the reference files
        structured with file aliases corresponding to different data files.

    Returns
    -------
    Path
        A Path object representing the local file path for the selected RDS file
        based on the specified annotation methods.
    """
    if azimuth == "FALSE" and ts == "FALSE" and custom == "FALSE":
        input = paths.cell_cycle_scoring.rds
    elif azimuth == "FALSE" and ts == "FALSE" and custom == "TRUE":
        input = paths.cell_type_annotation.rds_custom
    elif azimuth == "FALSE" and ts == "TRUE" and custom == "FALSE":
        input = paths.cell_type_annotation.rds_ts
    elif azimuth == "FALSE" and ts == "TRUE" and custom == "TRUE":
        input = paths.cell_type_annotation.rds_custom
    elif azimuth == "TRUE" and ts == "FALSE" and custom == "FALSE":
        input = paths.cell_type_annotation.rds_azimuth
    elif azimuth == "TRUE" and ts == "FALSE" and custom == "TRUE":
        input = paths.cell_type_annotation.rds_custom
    elif azimuth == "TRUE" and ts == "TRUE" and custom == "FALSE":
        input = paths.cell_type_annotation.rds_ts
    elif azimuth == "TRUE" and ts == "TRUE" and custom == "TRUE":
        input = paths.cell_type_annotation.rds_custom
    return input

## Return the input for rule annotation_postprocessing depending on if the Azimuth, Tabula Sapiens, and/or custom modules were performed
ANNOT_POSTPROCESS_INPUT = annot_postprocess_input(config["cell_type_annotation"]["azimuth"],
                                                  config["cell_type_annotation"]["ts"],
                                                  config["cell_type_annotation"]["custom"],
                                                  paths)
#print(ANNOT_POSTPROCESS_INPUT)

## Return the input for rule clustering depending on if Azimuth, Tabula Sapiens, and/or custom modules were performed
if (config["cell_type_annotation"]["azimuth"] == "TRUE"
    or config["cell_type_annotation"]["ts"] == "TRUE"
    or config["cell_type_annotation"]["custom"] == "TRUE"):
    CLUSTERING_INPUT = paths.annotation_postprocessing.rds
elif (config["cell_type_annotation"]["azimuth"] == "FALSE"
      and config["cell_type_annotation"]["ts"] == "FALSE"
      and config["cell_type_annotation"]["custom"] == "FALSE"):
    CLUSTERING_INPUT = paths.cell_cycle_scoring.rds

#print(CLUSTERING_INPUT)

# Reference data for conservation
GENOME_CONSERVATION_URI = reference_df.loc[reference_df["ref_file_name"]=="conservation", "google_bucket_URI"].item()

# Reference data for centrifuge
CFUG_REF = reference_df.loc[reference_df["ref_file_name"]=="centrifuge", "google_bucket_URI"].item()

# Sample info
## List of samples to process
SAMID = utils.toList(sample_metadata_df['samid'])
## List of input files
FASTQ_1 = utils.toList(sample_metadata_df['fastq_file_1'])
FASTQ_2 = utils.toList(sample_metadata_df['fastq_file_2'])
BAM = utils.toList(sample_metadata_df['bam_file'])
## Adapter sequences
FP_ADAPTERS   = [x.strip() for x in utils.toList(sample_metadata_df['fivep_adapter_seq'])]
TP_ADAPTERS   = [x.strip() for x in utils.toList(sample_metadata_df['threep_adapter_seq'])]
## Create dataframe to hold 10X directory for each sample (samid)
TENX_DIR = sample_metadata_df[['samid', 'tenx_dir']].set_index('samid')

# Set workflow working (output) dir
workdir: PREDIR


##############################
#       SET GLOBAL VARS      #
##############################
# Workflow info
## number of cores dedicated to run
NCORES  = int(config["ncores"])
## initial sub folders
SUBDIRS  = 'benchmark log info progress ref_files input analysis analysis/data analysis/report'

## Set single or paired end
if (FASTQ_2[0] != '' or BAM[0] != ''):
    ENDS  = ['1','2']
else:
    ENDS  = ['1']
## Determine whether adapters should be trimmed or not
TRIM_FP = sum([x == ''  for x in FP_ADAPTERS]) == 0
TRIM_TP = sum([x == ''  for x in TP_ADAPTERS]) == 0
TRIM_ADAPTERS_OUTPUT = '.fastq.gz' if (TRIM_FP or TRIM_TP) else '.skipped'
## Set whether using FASTQ or BAM input
if (FASTQ_1 == [''] * len(SAMID)):
    BAM_INPUT = True
else:
    BAM_INPUT = False

# Preprocessing options
## Quality trimming option
QUAL_CUTOFF = config["quality_trim"]


# Cloud options retrieving files and archiving results
CLOUD  = config["cloud_prog"]
ARCHIVE = config["archive_bucket"]
DOARCHIVE = len(ARCHIVE) != 0



# Set up logging to log file
LOG_FILE  = config["log_file"]
_logging.basicConfig(level=_logging.INFO,
                    format='[pipeline_template] %(asctime)s - %(levelname)s - %(message)s',
                    datefmt='%m/%d/%Y %I:%M:%S %p',
                    handlers=[_logging.FileHandler(LOG_FILE)])



################################
#     DEFINE TARGET OUTPUT     #
################################
OUTPUT = [expand(paths.rseqc.bamqc_txt, sample=SAMID),
          expand(paths.rseqc.bamgc_txt, sample=SAMID),
          expand(paths.fastqc.targz, sample=SAMID),
          expand(paths.qc.vln, sample=SAMID),
          expand(paths.qc.scatter, sample=SAMID),
          expand(paths.qc.plot, sample=SAMID),
          expand(paths.qc.rds_qc, sample=SAMID),
          expand(paths.filter.rds, sample=SAMID),
          expand(paths.normalization.rds, sample=SAMID),
          expand(paths.dimensionality_reduction.rds, sample=SAMID),
          expand(paths.cell_cycle_scoring.rds, sample=SAMID),
          expand(paths.clustering.rds, sample=SAMID),
          expand(paths.report.html, sample=SAMID),
          paths.integration.rds,
          paths.integration.umap,
          paths.integration.percent,
          paths.integration.umap_split,
          paths.integration.percent_split,
          paths.integration.genes,
          paths.integration.heatmap,
          paths.integration.qc,
          paths.integration.targz
         ]

if config["doublet_detection"]["detect"] == 'TRUE':
    OUTPUT.append(expand(paths.doublet_detection.rds, sample=SAMID))

if config["cell_type_annotation"]["azimuth"] == 'TRUE':
    OUTPUT.append(expand(paths.cell_type_annotation.rds_azimuth, sample=SAMID))

if config["cell_type_annotation"]["ts"] == 'TRUE':
    OUTPUT.append(expand(paths.cell_type_annotation.rds_ts, sample=SAMID))

if config["cell_type_annotation"]["custom"] == 'TRUE':
    OUTPUT.append(expand(paths.cell_type_annotation.rds_custom, sample=SAMID))

if (config["cell_type_annotation"]["azimuth"] == 'TRUE' or
    config["cell_type_annotation"]["ts"] == 'TRUE' or
    config["cell_type_annotation"]["custom"] == 'TRUE'):
    OUTPUT.append(expand(paths.annotation_postprocessing.rds, sample=SAMID))

if (config["annotation_postprocessing"]["filter"] == 'TRUE'):
    OUTPUT.append(paths.integration.filter),

if (config["integration"]["markers_csv"] == 'FALSE'):
    OUTPUT.append(paths.integration.markers_csv)

## Output for the 10X workflow. This will skip the steps up to and including the STARsolo alignment.
## The input is the 10X output folder that contains the barcodes.tsv, features.tsv, and matrix.mtx
start_index = OUTPUT.index(expand(paths.qc.vln, sample=SAMID))
OUTPUT_10X = OUTPUT[start_index:]

#print(OUTPUT)
#print(OUTPUT_10X)

#########################################
#    Define any onstart or onsuccess    #
#########################################
onsuccess:
    ## Copy sample_metadata.csv to the PREDIR
    shell('cp '+SOURCEDIR+'/../'+config["sample_metadata"]+' '+PREDIR)
    shell('cp '+SOURCEDIR+'/../'+CONFIG_PATH+' '+PREDIR)

    if config["workflow"] != "10x":
        ## Merge sample rseqc results into single result files
        merged_results = utils.mergeRSEQC(SOURCEDIR)

        ## Copy some results to analysis data dir
        [shutil.copy2(x, DATADIR) for x in merged_results]

        ## knit rmarkdown html report
        #shell('Rscript --vanilla '+SOURCEDIR+'/r/run-report.r '+SOURCEDIR+'/r/cidc_atac-report-slidy.Rmd '+PREDIR+' '+DATADIR+'/../report')
        #merged_results.append('analysis/report/cidc_atac-report-slidy.html')

    ## Upload main results if needed
    if DOARCHIVE:
        [putfile.upload(file=x, destination=ARCHIVE, prog=CLOUD) for x in merged_results]

    shell("echo 'Pipeline complete!'")



################################
#   PASS OUTPUT TO all RULE    #
################################
rule all:
    input:
        OUTPUT_10X if config["workflow"] == "10x" else OUTPUT

################################
#        PIPELINE RULES        #
################################
include: "./rules/initialization.smk"
include: "./rules/ingest.smk"
include: "./rules/mapping.smk"
include: "./rules/qc.smk"
include: "./rules/filter.smk"
include: "./rules/normalization.smk"
include: "./rules/dimensionality_reduction.smk"
include: "./rules/doublet_detection.smk"
include: "./rules/cell_cycle_scoring.smk"
include: "./rules/cell_type_annotation.smk"
include: "./rules/annotation_postprocessing.smk"
include: "./rules/clustering.smk"
include: "./rules/integration.smk"
include: "./rules/report.smk"
