#######################################################################################
#######################################################################################
######                                                                           ######
######                   Microbial Ecology Group (AAFC-Harrow)                   ######
######                16S rRNA gene Amplicon Processing Pipeline                 ######
######                                                                           ######
###### ------------------------------------------------------------------------- ######
######                              Snakefile File                               ######
###### ------------------------------------------------------------------------- ######
######                                                                           ######
###### Author:        Brent Seuradge (brent.seuradge@agr.gc.ca)                  ######
######                                                                           ######
###### Contributors:  Lori Phillips (Current; lori.phillips@agr.gc.ca)           ######
######                Annette Lan (Jan-April 2019)                               ######
######                Noor Ahmad (Sep-Dec 2025)                                  ######
######                                                                           ######
###### Version:       0.2 (2025-11-24)                                           ######
######                                                                           ######
###### ------------------------------------------------------------------------- ######
######                                                                           ######
#######################################################################################
#######################################################################################

# >>> GLOBAL PARAMETERS >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

configfile: "config.yaml"
workdir: config["workdir"]
version = 0.2

import os
import os.path
from os.path import join
import multiprocessing
import psutil
from datetime import datetime

# FIGARO-based DADA2 parameter optimisation (16S)
dada2_opt_cfg_16S = config.get("dada2_param_optimization_16S", {})

# Grab information for helpful printing
today = datetime.now().strftime('%Y-%m-%d %H:%M:%S')
pcpus = multiprocessing.cpu_count()
pmem = round(((psutil.virtual_memory().total)/1024/1024/1024),1) 

# Pipeline notifications
onstart:
    print()
    print(f"[INFO] Microbiome Master 16S v.{version} [{pcpus} CPUs, {pmem} RAM] STARTED! ({today})")
    print(f"[INFO] Modules to complete: ")
    if(config["module_selection"]["grdi_legacy"]=="TRUE"):
        print(f"[INFO] ----> GRDI legacy")
    if(config["module_selection"]["qiime2_dada2_16S"]=="TRUE"):
        print(f"[INFO] ----> QIIME2-DADA2 [ASV table generation using qiime2 implemented version of dada2 and general analysis]")
    if(config["module_selection"]["custom_dada2_16S"]=="TRUE"):
        print(f"[INFO] ----> CUSTOM-DADA2 [ASV table generation using custom implementation of dada2 outside of qiime2 and general analysis (recommended for highly diverse environments such as soils)]")
    if(config["module_selection"]["qiime_picrust2"]=="TRUE"):
        print(f"[INFO] ----> QIIME2-PICRUST2 [Functional profiling using phylogenetic inference]")
    print()

onsuccess:
    print()
    print(f"[INFO] Microbiome Master 16S v.{version} [{pcpus} CPUs, {pmem} RAM] COMPLETED SUCCESSFULLY! ({today})")
    print(f"[INFO] Modules completed: ")
    if(config["module_selection"]["grdi_legacy"]=="TRUE"):
        print(f"[INFO] ----> GRDI legacy")
    if(config["module_selection"]["qiime2_dada2_16S"]=="TRUE"):
        print(f"[INFO] ----> QIIME2-DADA2 [ASV table generation using qiime2 implemented version of dada2 and general analysis]")
    if(config["module_selection"]["custom_dada2_16S"]=="TRUE"):
        print(f"[INFO] ----> CUSTOM-DADA2 [ASV table generation using custom implementation of dada2 outside of qiime2 and general analysis (recommended for highly diverse environments such as soils)]")
    if(config["module_selection"]["qiime_picrust2"]=="TRUE"):
        print(f"[INFO] ----> QIIME2-PICRUST2 [Functional profiling using phylogenetic inference]")
    print()

onerror:
    print()
    print(f"[ERROR] Microbiome Master 16S v.{version} FAILED! Check above error messages for troubleshooting ({today})")
    print(f"[INFO] Modules to complete: ")
    if(config["module_selection"]["grdi_legacy"]=="TRUE"):
        print(f"[INFO] ----> GRDI legacy")
    if(config["module_selection"]["qiime2_dada2_16S"]=="TRUE"):
        print(f"[INFO] ----> QIIME2-DADA2 [ASV table generation using qiime2 implemented version of dada2 and general analysis]")
    if(config["module_selection"]["custom_dada2_16S"]=="TRUE"):
        print(f"[INFO] ----> CUSTOM-DADA2 [ASV table generation using custom implementation of dada2 outside of qiime2 and general analysis (recommended for highly diverse environments such as soils)]")
    if(config["module_selection"]["qiime_picrust2"]=="TRUE"):
        print(f"[INFO] ----> QIIME2-PICRUST2 [Functional profiling using phylogenetic inference]")
    print()

postfix_length =  len(config["input_file_forward_postfix"])


# Dynamically set input directory
INPUTDIR = config["initial_input_dir"]
if not os.path.isabs(config["initial_input_dir"]):
    INPUTDIR=join(config["workdir"],config["initial_input_dir"])
    if not os.path.isabs(config["workdir"]):
        INPUTDIR=join(os.getcwd(),config["initial_input_dir"])

postfix_length =  len(config["input_file_forward_postfix"])
samples_prefix = {f[:-postfix_length] 
    for f in os.listdir(config["initial_input_dir"]) 
    if f.endswith(config["input_file_forward_postfix"])
    }

extension_length = len(config["input_file_extension"])
file_names = {f[:-extension_length] 
    for f in os.listdir(config["initial_input_dir"]) 
    if f.endswith(config["input_file_extension"])
    }

#Patterns for input files 
PATTERN_INITIAL = '{file_name}' + config["input_file_extension"]
#PATTERN_INIT_R1 = '{file_name}' + config["input_file_forward_postfix"]
#PATTERN_INIT_R2 = '{file_name}' + config["input_file_reverse_postfix"]

#PATTERN_TRIM1 = '{sample}' + config["input_file_forward_postfix"]
#PATTERN_TRIM2 = '{sample}' + config["input_file_reverse_postfix"]

file_ext = config["input_file_extension"]

# >>> MODULE SELECTION >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

#include: "workflow/rules/init.smk"

if (config["module_selection"]["grdi_legacy"]=="TRUE"):
    include: "workflow/rules/sm-grdi-legacy.smk"

if (config["module_selection"]["qiime2_dada2_16S"]=="TRUE"):
    include: "workflow/rules/sm-dada2_qiime2_v5.smk"

# If FIGARO optimisation is enabled and ANY DADA2 route is selected, include its rules
if dada2_opt_cfg_16S.get("enable", False) and (
    config["module_selection"]["custom_dada2_16S"] == "TRUE"
    or config["module_selection"]["qiime2_dada2_16S"] == "TRUE"
):
    include: "workflow/rules/sm-figaro_16s.smk"

if (config["module_selection"]["custom_dada2_16S"]=="TRUE"):
    include: "workflow/rules/sm-dada2_custom_v2.smk"

if (config["module_selection"]["qiime_picrust2"]=="TRUE"):
    include: "workflow/rules/sm-picrust2_v1.smk"

# >>> TARGET DEFINITIONS >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

# Ensure that user specifies a tree building method to avoid pipeline halting
#if(config["tree_method"] != "fasttree" or "raxml"):
#    print("")
#    print("'",config["tree_method"], "' is not a valid phylogenetic choice")
#    print("Please select either 'fasttree' or 'raxml' (case sensitive). Exiting.")
#    exit()

module_outputs = list()

if (config["module_selection"]["grdi_legacy"]=="TRUE"):
    module_outputs.append("data/process/grdi-legacy/step0_initial_data_quality/Read2/stdin_fastqc.html")

if(config["module_selection"]["qiime2_dada2_16S"]=="TRUE"):
    module_outputs.append("checkpoint/dada2-module/step1-complete_import.done")
    module_outputs.append("checkpoint/dada2-module/step2-complete_cutadapt.done")
    module_outputs.append("checkpoint/dada2-module/step3-complete_run-dada2.done")
    if(config["taxonomy"]["reference_db_type"]=="silva"):
        module_outputs.append("checkpoint/dada2-module/step4a-complete_silva_classifier.done")
    if(config["taxonomy"]["reference_db_type"]=="silva"):
        module_outputs.append("checkpoint/dada2-module/step4b-complete_assign-taxonomy-silva.done")
    if(config["taxonomy"]["reference_db_type"]=="greengenes"):
        module_outputs.append("checkpoint/dada2-module/step4a-complete_gg_classifier.done")
    if(config["taxonomy"]["reference_db_type"]=="greengenes"):
        module_outputs.append("checkpoint/dada2-module/step4b-complete_assign-taxonomy-greengenes.done")
    module_outputs.append("checkpoint/dada2-module/step5-complete_compile-feature-table.done")
    module_outputs.append("checkpoint/dada2-module/step6-complete_rarefy-feature-table.done")
    module_outputs.append("checkpoint/dada2-module/step7-complete_visualize-taxonomy.done")
    module_outputs.append("checkpoint/dada2-module/step8-complete_msa.done")
    if(config["tree_method"]=="raxml"):
        module_outputs.append("checkpoint/dada2-module/step9-complete_phylogeny-raxml.done")
    if(config["tree_method"]=="fasttree"):
        module_outputs.append("checkpoint/dada2-module/step9-complete_phylogeny-fasttree.done")
    module_outputs.append("checkpoint/dada2-module/step10-complete_alpha-rarefaction.done")
    module_outputs.append("checkpoint/dada2-module/step11-complete_alpha-diversity.done")
    module_outputs.append("checkpoint/16S-qiime-dada2-complete.done")

if(config["module_selection"]["custom_dada2_16S"]=="TRUE"):
    module_outputs.append("checkpoint/custom-dada2-module/step1-complete_dada2.done")
    if(config["taxonomy"]["reference_db_type"]=="silva"):
        module_outputs.append("checkpoint/custom-dada2-module/step2a-complete_silva_classifier.done")
    if(config["taxonomy"]["reference_db_type"]=="silva"):
        module_outputs.append("checkpoint/custom-dada2-module/step2b-complete_assign-taxonomy-silva.done")
    if(config["taxonomy"]["reference_db_type"]=="greengenes"):
        module_outputs.append("checkpoint/custom-dada2-module/step2a-complete_gg_classifier.done")
    if(config["taxonomy"]["reference_db_type"]=="greengenes"):
        module_outputs.append("checkpoint/custom-dada2-module/step2b-complete_assign-taxonomy-greengenes.done")
    module_outputs.append("checkpoint/custom-dada2-module/step3-complete_compile-feature-table.done")
    module_outputs.append("checkpoint/custom-dada2-module/step4-complete_rarefy-feature-table.done")
    module_outputs.append("checkpoint/custom-dada2-module/step5-complete_visualize-taxonomy.done")
    module_outputs.append("checkpoint/custom-dada2-module/step6-complete_msa.done")
    if(config["tree_method"]=="raxml"):
        module_outputs.append("checkpoint/custom-dada2-module/step7-complete_phylogeny-raxml.done")
    if(config["tree_method"]=="fasttree"):
        module_outputs.append("checkpoint/custom-dada2-module/step7-complete_phylogeny-fasttree.done")
    module_outputs.append("checkpoint/custom-dada2-module/step8-complete_alpha-rarefaction.done")
    module_outputs.append("checkpoint/custom-dada2-module/step9-complete_alpha-diversity.done")
    module_outputs.append("checkpoint/16S-custom-dada2-complete.done")

if (config["module_selection"]["qiime_picrust2"]=="TRUE"):
    module_outputs.append("checkpoint/picrust2-module/step1-complete_import.done")
    module_outputs.append("checkpoint/picrust2-module/step2-complete_cutadapt.done")
    module_outputs.append("checkpoint/picrust2-module/step3-complete_run-dada2.done")
    module_outputs.append("checkpoint/picrust2-module/step4-complete_run-picrust2.done")
    module_outputs.append("checkpoint/picrust2-module/step5-complete_add-descriptions.done")
    module_outputs.append("checkpoint/PICRUST2-pipeline-complete.done")

#print(module_outputs)

# >>> GLOBAL RULES >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

rule all:
    input:
        module_outputs, 
        #".check-points/init-complete",
        #".checkpoint/16S-dada2-complete"