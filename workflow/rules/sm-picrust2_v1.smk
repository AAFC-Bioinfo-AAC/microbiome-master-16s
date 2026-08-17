# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# >>>                                                                          >>>        
# >>> MICROBIOME MASTER [PHILLIPS AAFC-HARROW]                                 >>>
# >>> QIIME2-PICRUST2 SUBMODULE                                                >>>
# >>>                                                                          >>>
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

# >>> GLOBAL PARAMETERS >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>> 
# https://github.com/aomlomics/tourmaline/blob/master/Snakefile

configfile: "config.yaml"

# >>> GENERAL SET-UP >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

# Get working directory
workdir: config["workdir"]

# Unpack the input files:
import os
import os.path
from os.path import join

#Patterns for input files 
PATTERN_INITIAL = '{file_name}' + config["input_file_extension"]

file_ext = config["input_file_extension"]
default_qiime2_conda = config["qiime2_env"]
picrust2_qiime2_conda = config["picrust2"]["picrust2_env"]

# >>> CORE RULES >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

rule picrust2_import_artefact:
    input:
        mapping = {config["mapping_file_2"]},
    output:
        qza = "data/process/qiime-picrust2-module/step1_import/demux.qza",
        qzv = "data/process/qiime-picrust2-module/step1_import/demux.qzv",
        checkpoint = touch("checkpoint/picrust2-module/step1-complete_import.done"),
    conda: default_qiime2_conda
    message: ">>>>>> [QIIME2-PICRUST2 SUBMODULE] Step 1 - Importing demultiplexed forward and reverse raw reads and summarizing output"
    shell:
        """
        echo "[Process] Importing sequence files..."

        qiime tools import --type 'SampleData[PairedEndSequencesWithQuality]' \
            --input-path {input.mapping} \
            --input-format PairedEndFastqManifestPhred33V2 \
            --output-path {output.qza}

        echo "[Process] Done."
        
        echo "[Process] Summarizing import files..."
        
        qiime demux summarize \
            --i-data {output.qza}  \
            --o-visualization {output.qzv}
        
        touch {output.checkpoint}        

        echo "[Process] Done."
        """

rule picrust2_cutadapt: 
    input:
        qza = "data/process/qiime-picrust2-module/step1_import/demux.qza"
    output:
        qza = "data/process/qiime-picrust2-module/step2_cutadapt/demux-primer-trimmed.qza",
        qzv = "data/process/qiime-picrust2-module/step2_cutadapt/demux-primer-trimmed.qzv",
        checkpoint = touch("checkpoint/picrust2-module/step2-complete_cutadapt.done"),
    conda: default_qiime2_conda
    message: ">>>>>> [QIIME2-PICRUST2 SUBMODULE] Step 2 - Trimming primers using cutadapt [<User Params> | MinLength: {config[cutadapt][Minlength]} | Error Rate:  {config[cutadapt][errorrate]} | Cores: {config[cutadapt][cores]} | Discard Untrimmed: {config[cutadapt][discard_untrimmed]}]"
    shell:
        """
        echo "[Process] Trimming primers from input files using cutadapt"

        qiime cutadapt trim-paired \
	    --i-demultiplexed-sequences {input.qza} \
	    --p-cores {config[cutadapt][cores]} \
	    --p-front-f {config[cutadapt][Fprimer]} \
	    --p-front-r {config[cutadapt][Rprimer]} \
	    --p-minimum-length {config[cutadapt][Minlength]} \
	    --p-error-rate {config[cutadapt][errorrate]} \
	    --p-discard-untrimmed {config[cutadapt][discard_untrimmed]} \
            --p-no-indels \
	    --o-trimmed-sequences {output.qza} \
	    --verbose

        echo "[Process] Done."

        echo "[Process] Summarizing primer-trimmed sequence files..."
        
        qiime demux summarize \
            --i-data {output.qza}  \
            --o-visualization {output.qzv}

        touch {output.checkpoint} 

        echo "[Process] Done."
        """

rule picrust2_dada2: 
    input:
        qza = "data/process/qiime-picrust2-module/step2_cutadapt/demux-primer-trimmed.qza"
    output:
        asvtable = "data/process/qiime-picrust2-module/step3_dada2/dada2-asv-table.qza",
        repset = "data/process/qiime-picrust2-module/step3_dada2/dada2-asv-rep-seqs.qza",
        repset_o = "data/process/qiime-picrust2-module/step3_dada2/dada2-asv-rep-seqs.qzv",
        stats = "data/process/qiime-picrust2-module/step3_dada2/dada2-asv-stats.qza",
        stats_o = "data/process/qiime-picrust2-module/step3_dada2/dada2-asv-stats.qzv",
        report = "data/process/qiime-picrust2-module/step3_dada2/denoising_stats/dada2_report.html",
        checkpoint = touch("checkpoint/picrust2-module/step3-complete_run-dada2.done"),
    conda: default_qiime2_conda
    params:
        stats_fp = "data/process/qiime-picrust2-module/step3_dada2/denoising_stats",
    message: ">>>>>> [QIIME2-PICRUST2 SUBMODULE] Step 3 - Running DADA2 [<User Params> | Trunc. Quality: {config[dada2][trunc_q]} | FWD/REV Trunc. length: {config[dada2][trunc_len_f]} / {config[dada2][trunc_len_r]} | FWD/REV MaxEE: {config[dada2][maxee_f]} / {config[dada2][maxee_r]} | Read Number for models: {config[dada2][reads_learn]} | Chimera detection method: {config[dada2][chimera_method]}]"
    shell:
        """
        echo "[Process] Denoising primer-trimmed sequence files using DADA2..."  

        qiime dada2 denoise-paired \
            --i-demultiplexed-seqs {input.qza} \
            --p-pooling-method {config[dada2][pooling_method]} \
	    --p-n-threads {config[dada2][cores]} \
	    --p-trunc-q {config[dada2][trunc_q]} \
	    --p-trunc-len-f {config[dada2][trunc_len_f]} \
	    --p-trunc-len-r {config[dada2][trunc_len_r]} \
	    --p-max-ee-f {config[dada2][maxee_f]} \
	    --p-max-ee-r {config[dada2][maxee_r]} \
            --p-min-overlap {config[dada2][min_overlap]} \
	    --p-n-reads-learn {config[dada2][reads_learn]} \
	    --p-chimera-method {config[dada2][chimera_method]} \
            --p-min-fold-parent-over-abundance {config[dada2][min_fold_parent_over_abundance]} \
	    --o-table {output.asvtable} \
	    --o-representative-sequences {output.repset} \
	    --o-denoising-stats {output.stats}

        echo "[Process] Done."

        echo "[Process] Summarizing DADA2 denoised sequences"
        
        qiime metadata tabulate \
            --m-input-file {output.stats} \
            --o-visualization {output.stats_o}

        qiime tools export --input-path {output.stats} --output-path {params.stats_fp}
        Rscript -e "rmarkdown::render('workflow/scripts/denoising_report_picrust2.Rmd', 'html_document', output_file = '../../{output.report}')"

        echo "[Process] Done."

        echo "[Process] Exporting representative sequences of ASVs..."

        qiime feature-table tabulate-seqs \
            --i-data {output.repset}  \
            --o-visualization {output.repset_o}

        touch {output.checkpoint} 

        echo "[Process] Done."
        """

rule picrust2_run: 
    input:
        repset = "data/process/qiime-picrust2-module/step3_dada2/dada2-asv-rep-seqs.qza",
        asvtable = "data/process/qiime-picrust2-module/step3_dada2/dada2-asv-table.qza",
        mapping = {config["mapping_file_2"]},
    output:
        ec_metagenomes = "results/qiime-picrust2-module/ec_metagenome.qza",
        ko_metagenomes = "results/qiime-picrust2-module/ko_metagenome.qza",
        path_abundances = "results/qiime-picrust2-module/pathway_abundance.qza",
        ec_metagenomes_tsv = "results/qiime-picrust2-module/ec_metagenome.tsv",
        ko_metagenomes_tsv = "results/qiime-picrust2-module/ko_metagenome.tsv",
        path_abundances_tsv = "results/qiime-picrust2-module/pathway_abundance.tsv",
        ec_metagenomes_biom = "results/qiime-picrust2-module/ec_metagenome.biom",
        ko_metagenomes_biom = "results/qiime-picrust2-module/ko_metagenome.biom",
        path_abundances_biom = "results/qiime-picrust2-module/pathway_abundance.biom",
        ec_metagenomes_v = "results/qiime-picrust2-module/ec_metagenome.qzv",
        ko_metagenomes_v = "results/qiime-picrust2-module/ko_metagenome.qzv",
        path_abundances_v = "results/qiime-picrust2-module/pathway_abundance.qzv",
        checkpoint = touch("checkpoint/picrust2-module/step4-complete_run-picrust2.done"),
    conda: picrust2_qiime2_conda
    params:
        outdir = "results/qiime-picrust2-module",
        outdir_ec = "results/qiime-picrust2-module/beta-diversity/ec",
        outdir_ko = "results/qiime-picrust2-module/beta-diversity/ko",
        outdir_path = "results/qiime-picrust2-module/beta-diversity/pathways",
    message: ">>>>>> [QIIME2-PICRUST2 SUBMODULE] Step 4 - Running PICRUST2"
    shell:
        """
        echo "[Process] Running PICRUST2 full pipeline..."

        qiime picrust2 full-pipeline \
            --i-table {input.asvtable} \
            --i-seq {input.repset} \
            --o-ko-metagenome {output.ko_metagenomes} \
            --o-ec-metagenome {output.ec_metagenomes} \
            --o-pathway-abundance {output.path_abundances} \
            --p-placement-tool {config[picrust2][placement_tool]} \
            --p-threads {config[picrust2][threads]} \
            --p-hsp-method {config[picrust2][hiddenstate_method]} \
            --p-max-nsti {config[picrust2][max_nsti]} \
            --p-highly-verbose \
            --verbose
        
        echo "[Process] Done."

        echo "[Process] Exporting PICRUST2 outputs..."

        qiime tools export --input-path {output.ec_metagenomes} --output-path {params.outdir}
        mv {params.outdir}/feature-table.biom {output.ec_metagenomes_biom}

        qiime tools export --input-path {output.ko_metagenomes} --output-path {params.outdir}
        mv {params.outdir}/feature-table.biom {output.ko_metagenomes_biom}

        qiime tools export --input-path {output.path_abundances} --output-path {params.outdir}
        mv {params.outdir}/feature-table.biom {output.path_abundances_biom}

        biom convert -i {output.ec_metagenomes_biom} -o {output.ec_metagenomes_tsv} --to-tsv
        biom convert -i {output.ko_metagenomes_biom} -o {output.ko_metagenomes_tsv} --to-tsv
        biom convert -i {output.path_abundances_biom} -o {output.path_abundances_tsv} --to-tsv

        echo "[Process] Done."

        echo "[Process] Visualizing PICRUST2 outputs..."

        qiime feature-table summarize --i-table {output.ec_metagenomes} --o-visualization {output.ec_metagenomes_v}
        qiime feature-table summarize --i-table {output.ko_metagenomes} --o-visualization {output.ko_metagenomes_v}
        qiime feature-table summarize --i-table {output.path_abundances} --o-visualization {output.path_abundances_v}

        qiime diversity core-metrics --i-table {output.ec_metagenomes} --p-sampling-depth {config[picrust2][rarefaction_depth]} --m-metadata-file {input.mapping} --output-dir {params.outdir_ec} --p-n-jobs {config[picrust2][threads]}
        qiime diversity core-metrics --i-table {output.ko_metagenomes} --p-sampling-depth {config[picrust2][rarefaction_depth]} --m-metadata-file {input.mapping} --output-dir {params.outdir_ko} --p-n-jobs {config[picrust2][threads]}
        qiime diversity core-metrics --i-table {output.path_abundances} --p-sampling-depth {config[picrust2][rarefaction_depth]} --m-metadata-file {input.mapping} --output-dir {params.outdir_path} --p-n-jobs {config[picrust2][threads]}

        echo "[Process] Done."

        touch {output.checkpoint}
        """

rule picrust2_add_descriptions: 
    input:
        ec_metagenomes_tsv = "results/qiime-picrust2-module/ec_metagenome.tsv",
        ko_metagenomes_tsv = "results/qiime-picrust2-module/ko_metagenome.tsv",
        path_abundances_tsv = "results/qiime-picrust2-module/pathway_abundance.tsv",
    output:
        ec_metagenomes_tsv_f = "results/qiime-picrust2-module/ec_metagenome_formatted.tsv",
        ko_metagenomes_tsv_f = "results/qiime-picrust2-module/ko_metagenome_formatted.tsv",
        path_abundances_tsv_f = "results/qiime-picrust2-module/pathway_abundance_formatted.tsv",
        ec_metagenomes_tsv_d = "results/qiime-picrust2-module/ec_metagenome_w_descrip.tsv",
        ko_metagenomes_tsv_d = "results/qiime-picrust2-module/ko_metagenome_w_descrip.tsv",
        path_abundances_tsv_d = "results/qiime-picrust2-module/pathway_abundance_w_descrip.tsv",
        checkpoint = touch("checkpoint/picrust2-module/step5-complete_add-descriptions.done"),
        check_final = touch("checkpoint/PICRUST2-pipeline-complete.done"),
    conda: picrust2_qiime2_conda
    message: ">>>>>> [QIIME2-PICRUST2 SUBMODULE] Step 5 - Add descriptions to output tables"
    shell:
        """
        echo "[Process] Adding descirptions to final tables..."

        sed '1d' {input.ec_metagenomes_tsv} > {output.ec_metagenomes_tsv_f}
        add_descriptions.py -i {output.ec_metagenomes_tsv_f} -m EC -o {output.ec_metagenomes_tsv_d}

        sed '1d' {input.ko_metagenomes_tsv} > {output.ko_metagenomes_tsv_f}
        add_descriptions.py -i {output.ko_metagenomes_tsv_f} -m KO -o {output.ko_metagenomes_tsv_d}

        sed '1d' {input.path_abundances_tsv} > {output.path_abundances_tsv_f}
        add_descriptions.py -i {output.path_abundances_tsv_f} -m METACYC -o {output.path_abundances_tsv_d}

        echo "[Process] Done."

        touch {output.checkpoint}

        touch {output.check_final}
        """