# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# >>>                                                                          >>>        
# >>> MICROBIOME MASTER [PHILLIPS AAFC-HARROW]                                 >>>
# >>> CUSTOM-DADA2 SUBMODULE                                                   >>>
# >>>                                                                          >>>
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

# >>> GLOBAL PARAMETERS >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>> 
# https://github.com/aomlomics/tourmaline/blob/master/Snakefile

configfile: "config.yaml"

import os
import yaml

# --- FIGARO-based parameter optimisation (16S) -------------------------------
FIGARO_CFG_16S = config.get("dada2_param_optimization_16S", {})
FIGARO_16S_ENABLED = bool(FIGARO_CFG_16S.get("enable", False))
FIGARO_16S_YAML = FIGARO_CFG_16S.get(
    "figaro_params_yaml",
    "results/figaro/dada2_params.yaml"
)

_figaro_16s_cache = None

def load_figaro_16s():
    """
    Load FIGARO-derived parameters from YAML if optimisation is enabled
    and the file exists. Returns {} otherwise.
    """
    global _figaro_16s_cache
    if _figaro_16s_cache is not None:
        return _figaro_16s_cache

    if FIGARO_16S_ENABLED and os.path.exists(FIGARO_16S_YAML):
        with open(FIGARO_16S_YAML) as f:
            data = yaml.safe_load(f) or {}
        _figaro_16s_cache = data.get("figaro_16S", {})
    else:
        _figaro_16s_cache = {}
    return _figaro_16s_cache

def custom_dada2_param(name):
    """
    Get a custom DADA2 parameter, preferring FIGARO-derived values for 16S
    if present, otherwise falling back to config['custom_dada2'][name].
    """
    fig = load_figaro_16s()
    if name in fig:
        return fig[name]
    return config["custom_dada2"][name]

def figaro_16s_input_file(wildcards):
    """
    Input hook for the rule: returns the FIGARO params YAML when enabled,
    or [] (no dependency) when disabled.
    """
    if FIGARO_16S_ENABLED:
        return FIGARO_16S_YAML
    else:
        return []

# --- SILVA config + path helpers (drop-in, complete) ---
SILVA = config.get("databases", {}).get("silva", {})
SILVA_VERSION = str(SILVA.get("version", "latest"))
SILVA_DATASET = SILVA.get("dataset", "SSURef")
SILVA_CLUSTERING = str(SILVA.get("clustering", "NR99"))

def _major(v: str) -> int:
    """Return major version as int; treat 'latest' as very high."""
    if v == "latest":
        return 999
    return int(str(v).split(".")[0])

def _rep_from_cluster(c: str) -> str:
    """
    Normalize clustering token to legacy rep-set number.
    Accepts 90/94/97/99 or NR90/NR94/NR97/NR99; returns '90'/'94'/'97'/'99'.
    """
    c = c if c.startswith("NR") else f"NR{c}"
    return {"NR99": "99", "NR97": "97", "NR94": "94", "NR90": "90"}[c]

def silva_ref_fasta_path() -> str:
    """Compute the FASTA path produced by db_download_silva.sh for the chosen version/dataset/clustering."""
    v = SILVA_VERSION
    maj = _major(v)
    # Modern (>=138) and 129–137 attempt: Exports layout
    if maj >= 138 or v == "latest" or (129 <= maj <= 137):
        token = SILVA_DATASET if SILVA_CLUSTERING == "none" else f"{SILVA_DATASET}_{SILVA_CLUSTERING}"
        return f"ref/qiime2/{v}/SILVA_{v}_{token}_tax_silva.fasta.gz"
    # Legacy (132/128): QIIME bundle layout (SSU-only)
    elif maj in (132, 128):
        rep = _rep_from_cluster(SILVA_CLUSTERING)
        return f"ref/qiime2/{maj}/SILVA_{maj}_QIIME_release/rep_set/rep_set_16S_only/{rep}/silva_{maj}_{rep}_16S.fna"
    # Fallback: treat like modern Exports
    else:
        token = SILVA_DATASET if SILVA_CLUSTERING == "none" else f"{SILVA_DATASET}_{SILVA_CLUSTERING}"
        return f"ref/qiime2/{v}/SILVA_{v}_{token}_tax_silva.fasta.gz"

def silva_tag() -> str:
    """Clean tag for naming outputs."""
    v = SILVA_VERSION
    maj = _major(v)
    if maj in (132, 128):
        rep = _rep_from_cluster(SILVA_CLUSTERING)
        return f"silva_{maj}_{rep}_16S"
    else:
        suffix = "" if SILVA_CLUSTERING == "none" else f"_{SILVA_CLUSTERING}"
        return f"silva_{v}_{SILVA_DATASET}{suffix}"

# Precompute variables used inside shell: blocks (Snakemake formatting-safe)
SILVA_FASTA_PATH = silva_ref_fasta_path()
SILVA_TAG = silva_tag()
SILVA_MAJOR = _major(SILVA_VERSION)      
SILVA_MAJOR_STR = str(SILVA_MAJOR)          
SILVA_REPSET = _rep_from_cluster(SILVA_CLUSTERING) if SILVA_MAJOR in (132, 128) else ""

# Switch: for clustering='none' use vsearch (no training); else sklearn (train).
USE_VSEARCH = "1" if SILVA_CLUSTERING == "none" else "0"

if(config["tree_method"]=="fasttree"):
    ruleorder: custom_asv_dada2_construct_phylogeny_fasttree > custom_asv_dada2_construct_phylogeny_raxml

if(config["tree_method"]=="raxml"):
    ruleorder: custom_asv_dada2_construct_phylogeny_raxml > custom_asv_dada2_construct_phylogeny_fasttree 

if(config["taxonomy"]["reference_db_type"]=="silva"):
    ruleorder: custom_asv_dada2_train_silva_classifier > custom_asv_dada2_train_gg_classifier

if(config["taxonomy"]["reference_db_type"]=="silva"):
    ruleorder: custom_asv_dada2_taxonomy_silva > custom_asv_dada2_taxonomy_gg

if(config["taxonomy"]["reference_db_type"]=="greengenes"):
    ruleorder: custom_asv_dada2_train_gg_classifier > custom_asv_dada2_train_silva_classifier 

if(config["taxonomy"]["reference_db_type"]=="greengenes"):
    ruleorder: custom_asv_dada2_taxonomy_gg > custom_asv_dada2_taxonomy_silva

# >>> GENERAL SET-UP >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

# Get working directory
workdir: config["workdir"]

# Unpack the input files:
import os
import os.path
from os.path import join

# Patterns for input files 
PATTERN_INITIAL = '{file_name}' + config["input_file_extension"]

file_ext = config["input_file_extension"]
default_qiime2_conda = config["qiime2_env"]

# >>> CORE RULES >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

rule custom_asv_dada2_run_dada2:
    input:
        raw = config["initial_input_dir"],
        figaro_params = figaro_16s_input_file
    output:
        rep_set = "data/process/custom-dada2-module/step1_dada2/rep-set.fna",
        rep_set_qza = "data/process/custom-dada2-module/step1_dada2/dada2-custom-asv-rep-seqs.qza",
        rep_set_qzv = "data/process/custom-dada2-module/step1_dada2/dada2-custom-asv-rep-seqs.qzv",
        feature_table_hashed = "data/process/custom-dada2-module/step1_dada2/feature_table/feature-table-hashed.tsv",
        report = "data/process/custom-dada2-module/step1_dada2/denoising_stats/denoising_report_dada2_custom.html",
        checkpoint = touch("checkpoint/custom-dada2-module/step1-complete_dada2.done"),
    conda: default_qiime2_conda
    params:
        trimmed = "data/process/custom-dada2-module/step1_dada2/",
        feature_table = "data/process/custom-dada2-module/step1_dada2/feature_table/",
        forward_trunc = lambda wc: custom_dada2_param("trunc_len_f"),
        reverse_trunc = lambda wc: custom_dada2_param("trunc_len_r"),
        forward_maxee = lambda wc: custom_dada2_param("maxee_f"),
        reverse_maxee = lambda wc: custom_dada2_param("maxee_r"),
        trunc_quality = lambda wc: custom_dada2_param("trunc_q"),
    message: ">>>>>> [CUSTOM-DADA2 SUBMODULE] Step 1 - Denoising and merging input sequences using DADA2"
    shell:
        r"""
        echo "[Process] Running custom dada2 pipeline on input sequences..."
        echo ""
        
        Rscript workflow/scripts/run_custom_dada2_v5.R \
            --input_directory {input.raw} \
            --output_directory {params.trimmed} \
            --feat_output_directory {params.feature_table} \
            --forward_primer {config[cutadapt][Fprimer]} \
            --reverse_primer {config[cutadapt][Rprimer]}  \
            --forward_trunc {params.forward_trunc} \
            --reverse_trunc {params.reverse_trunc} \
            --forward_maxee {params.forward_maxee} \
            --reverse_maxee {params.reverse_maxee} \
            --trunc_quality {params.trunc_quality} \
            --nbases {config[custom_dada2][nbases]} \
            --maxConsists {config[custom_dada2][max_cosists]} \
            --randomize_order {config[custom_dada2][randomize_order]} \
            --detect_singletons {config[custom_dada2][detect_singletons]} \
            --pooling_method {config[custom_dada2][pooling_method]}  \
            --merge_overlap {config[custom_dada2][min_overlap]} \
            --merge_maxmismatch {config[custom_dada2][merge_mismatch]} \
            --chimera_pooling_method {config[custom_dada2][chimera_method]}
        
        Rscript -e "rmarkdown::render('workflow/scripts/denoising_report_dada2_custom.Rmd', 'html_document', output_file = '../../{output.report}')"  
           
        echo ""
        echo "[Process] Done."

        echo "[Process] Exporting representative sequences into artifacts for qiime2..."

        qiime tools import --input-path {output.rep_set} --output-path {output.rep_set_qza} --type 'FeatureData[Sequence]'

        qiime feature-table tabulate-seqs --i-data {output.rep_set_qza} --o-visualization {output.rep_set_qzv}

        touch {output.checkpoint}
        """

rule custom_asv_dada2_train_gg_classifier: 
    input:
        repset = "data/process/custom-dada2-module/step1_dada2/dada2-custom-asv-rep-seqs.qza",
    output:
        greengenes_fasta = "data/process/custom-dada2-module/step2_taxonomy/extracted_gg_2022.10.seqs.fna.qza",
        greengenes_classifier = "data/process/custom-dada2-module/step2_taxonomy/extracted_gg_2022.10.seqs_classifier.qza",
        checkpoint = touch("checkpoint/custom-dada2-module/step2a-complete_gg_classifier.done"),
    conda: default_qiime2_conda
    message: ">>>>>> [CUSTOM-DADA2 SUBMODULE] Step 2a - Training classifier using the GreenGenes database"
    shell:
        """
        echo "[Process] Checking if reference files are present..."

        bash workflow/scripts/db_download_gg.sh

        echo "[Process] Done."

        echo "[Process] Extracting gene region before training classifier..."

        qiime feature-classifier extract-reads \
            --i-sequences ref/qiime2/greengenes/v2/2024.09.seqs.fna.qza  \
            --p-f-primer {config[cutadapt][Fprimer]} \
            --p-r-primer {config[cutadapt][Rprimer]} \
            --p-min-length 100 \
            --p-max-length 400 \
            --p-n-jobs {config[dada2][cores]} \
            --p-batch-size auto \
            --o-reads {output.greengenes_fasta}

        echo "[Process] Done."

        echo "[Process] Training naive Bayes classifier using GreenGenes reference data..."

        qiime feature-classifier fit-classifier-naive-bayes \
            --i-reference-reads {output.greengenes_fasta} \
            --i-reference-taxonomy ref/qiime2/greengenes/v2/2024.09.taxonomy.asv.tsv.qza \
            --o-classifier {output.greengenes_classifier} \
            --p-verbose

        touch {output.checkpoint}

        echo "[Process] Done."
        """

rule custom_asv_dada2_taxonomy_gg: 
    input:
        repset = "data/process/custom-dada2-module/step1_dada2/dada2-custom-asv-rep-seqs.qza",
        greengenes_classifier = "data/process/custom-dada2-module/step2_taxonomy/extracted_gg_2022.10.seqs_classifier.qza",
    output:
        sklearn = "data/process/custom-dada2-module/step2_taxonomy/taxonomy.qza",
        sklearn_o = "data/process/custom-dada2-module/step2_taxonomy/taxonomy.qzv",
        repset_tabulate = "data/process/custom-dada2-module/step2_taxonomy/repset_tabulated.qzv",
        sklearn_tsv_o = "data/process/custom-dada2-module/step2_taxonomy/taxonomy.tsv",
        sklearn_tsv_f = "data/process/custom-dada2-module/step2_taxonomy/taxonomy_formatted.tsv",
        checkpoint = touch("checkpoint/custom-dada2-module/step2b-complete_assign-taxonomy-greengenes.done"),
    conda: default_qiime2_conda
    message: ">>>>>> [CUSTOM-DADA2 SUBMODULE] Step 2b - Assigning taxonomy using the GreenGenes database"
    shell:
        """
        echo "[Process] Classifying sequences..."

        qiime feature-classifier classify-sklearn \
            --i-classifier {input.greengenes_classifier} \
            --i-reads {input.repset} \
            --p-n-jobs {config[taxonomy][cores]} \
            --p-confidence {config[taxonomy][confidence_threshold]} \
            --p-pre-dispatch {config[taxonomy][dispatch]} \
            --o-classification {output.sklearn}

        echo "[Process] Done."

        echo "[Process] Summarizing taxonomic assignments and generating outputs..."

        qiime metadata tabulate \
            --m-input-file {output.sklearn} \
            --o-visualization {output.sklearn_o}

        qiime metadata tabulate \
            --m-input-file {input.repset} \
            --m-input-file {output.sklearn} \
            --o-visualization {output.repset_tabulate}

        echo "[Process] Done."

        qiime tools export \
            --input-path {output.sklearn} \
            --output-path {output.sklearn_tsv_o} \
            --output-format TSVTaxonomyFormat

        Rscript workflow/scripts/format_taxonomy_v2.R -i {output.sklearn_tsv_o} -o {output.sklearn_tsv_f}
        
        touch {output.checkpoint}

        echo "[Process] Done."
        """

rule custom_asv_dada2_train_silva_classifier: 
    input:
        repset = "data/process/custom-dada2-module/step1_dada2/dada2-custom-asv-rep-seqs.qza",
    output:
        silva_fasta_qza = f"data/process/custom-dada2-module/step2_taxonomy/{SILVA_TAG}.fna.qza",
        silva_taxonomy_qza = "data/process/custom-dada2-module/step2_taxonomy/consensus_taxonomy_7_levels.txt.qza",
        silva_fasta = f"data/process/custom-dada2-module/step2_taxonomy/extracted_{SILVA_TAG}.fna.qza",
        silva_classifier = f"data/process/custom-dada2-module/step2_taxonomy/extracted_{SILVA_TAG}_classifier.qza",
        checkpoint = touch("checkpoint/custom-dada2-module/step2a-complete_silva_classifier.done"),
    conda: default_qiime2_conda
    params:
        silva_version = SILVA_VERSION,
        silva_dataset = SILVA_DATASET,    
        silva_clustering = SILVA_CLUSTERING,
        use_vsearch = USE_VSEARCH,
    message: ">>>>>> [CUSTOM-DADA2 SUBMODULE] Step 2a - Training classifier using the SILVA database"
    shell:
        """
        set -euo pipefail

        echo "[Process] Checking if reference files are present..."

        # Force the downloader to use the same settings this rule is using:
        SILVA_VERSION="{params.silva_version}" \
        SILVA_DATASET="{params.silva_dataset}" \
        SILVA_CLUSTERING="{params.silva_clustering}" \
        bash workflow/scripts/db_download_silva.sh

        # Resolve effective version (string, e.g. 138.2 or 132)
        if [ -f ref/qiime2/.silva_version ]; then
          EFFECTIVE_VER="$(cat ref/qiime2/.silva_version)"
        else
          EFFECTIVE_VER="$(ls -1 ref/qiime2 | grep -E '^[0-9]+' | sort -V | tail -n1)"
        fi
        if [ -z "$EFFECTIVE_VER" ]; then
          echo "[ERROR] Could not resolve effective SILVA version in ref/qiime2"; exit 2
        fi
        MAJOR="$(printf '%s' "$EFFECTIVE_VER" | cut -d. -f1)"

        # Normalize dataset -> SSURef | LSURef, and choose gene subfolder for legacy
        DATASET="{params.silva_dataset}"
        case "$DATASET" in
          SSURef) GENE_SUBFOLDER="16S_only"; TOKEN_PREFIX="SSURef" ;;
          LSURef) GENE_SUBFOLDER="28S_only"; TOKEN_PREFIX="LSURef" ;;
          *) echo "[ERROR] Unsupported dataset: $DATASET (expected SSURef or LSURef)"; exit 2 ;;
        esac

        # Validate clustering by major version
        CLUSTER="{params.silva_clustering}"
        if [ "$MAJOR" -ge 138 ]; then
          if [ "$CLUSTER" != "none" ] && [ "$CLUSTER" != "NR99" ]; then
            echo "[ERROR] For SILVA >=138, clustering must be 'none' or 'NR99', got '$CLUSTER'."; exit 2
          fi
        fi

        # Build SEQ_PATH and TOKEN (and auto-detect legacy filename)
        SEQ_PATH=""
        TOKEN=""
        if [ "$MAJOR" -ge 138 ]; then
          TOKEN="$DATASET"
          if [ "$CLUSTER" != "none" ]; then
            TOKEN="$(printf '%s_%s' "$TOKEN" "$CLUSTER")"
          fi
          SEQ_PATH="$(printf 'ref/qiime2/%s/SILVA_%s_%s_tax_silva.fasta.gz' "$EFFECTIVE_VER" "$EFFECTIVE_VER" "$TOKEN")"
          if [ ! -s "$SEQ_PATH" ]; then
            echo "[ERROR] Expected FASTA not found: $SEQ_PATH"; exit 2
          fi
        else
          REPSET="$(echo "$CLUSTER" | sed 's/^NR//')"   # NR99->99; 90/94/97/99 ok
          TOKEN="$(printf '%s_%s' "$TOKEN_PREFIX" "$REPSET")"
          LEG_DIR="$(printf 'ref/qiime2/%s/SILVA_%s_QIIME_release/rep_set/rep_set_%s/%s' "$EFFECTIVE_VER" "$EFFECTIVE_VER" "$GENE_SUBFOLDER" "$REPSET")"

          CAND1="$(printf '%s/silva_%s_%s_16S.fna' "$LEG_DIR" "$EFFECTIVE_VER" "$REPSET")"
          CAND2="$(printf '%s/silva_%s_%s_LSU.fna' "$LEG_DIR" "$EFFECTIVE_VER" "$REPSET")"

          # SILVA 128 SSURef uses <REPSET>_otus_16S.fasta, e.g. 99_otus_16S.fasta
          CAND3=""
          if [ "$MAJOR" -eq 128 ] && [ "$DATASET" = "SSURef" ]; then
            CAND3="$(printf '%s/%s_otus_16S.fasta' "$LEG_DIR" "$REPSET")"
          fi

          if   [ -s "$CAND1" ]; then
            SEQ_PATH="$CAND1"
          elif [ -s "$CAND2" ]; then
            SEQ_PATH="$CAND2"
          elif [ -n "$CAND3" ] && [ -s "$CAND3" ]; then
            SEQ_PATH="$CAND3"
          else
            echo "[ERROR] Neither legacy sequence file found:"
            echo "        $CAND1"
            echo "        $CAND2"
            [ -n "$CAND3" ] && echo "        $CAND3"
            echo "        Check that your downloader populated legacy QIIME bundle paths."
            exit 2
          fi
        fi

        echo "[Process] Done."
        echo "[Process] Importing reference files..."

        # Prepare FASTA for QIIME (handle .gz and U->T)
        SEQ_FOR_IMPORT_RAW="$SEQ_PATH"
        if [[ "$SEQ_PATH" == *.gz ]]; then
          mkdir -p "$(printf 'ref/qiime2/%s' "$EFFECTIVE_VER")"
          SEQ_FOR_IMPORT_RAW="$(printf 'ref/qiime2/%s/SILVA_%s_%s_tax_silva.raw.fasta' "$EFFECTIVE_VER" "$EFFECTIVE_VER" "$TOKEN")"
          if [[ ! -s "$SEQ_FOR_IMPORT_RAW" ]]; then
            gunzip -c "$SEQ_PATH" > "$SEQ_FOR_IMPORT_RAW"
          fi
        fi

        # Convert RNA U -> DNA T only on sequence lines
        SEQ_FOR_IMPORT="$(printf 'ref/qiime2/%s/SILVA_%s_%s_tax_silva.DNA.fasta' "$EFFECTIVE_VER" "$EFFECTIVE_VER" "$TOKEN")"
        if [[ ! -s "$SEQ_FOR_IMPORT" ]]; then
          sed -E '/^>/! s/U/T/g' "$SEQ_FOR_IMPORT_RAW" > "$SEQ_FOR_IMPORT"
        fi

        # Sanity checks
        if ! head -n1 "$SEQ_FOR_IMPORT" | grep -q '^>'; then
          echo "[ERROR] $SEQ_FOR_IMPORT does not look like FASTA (first line must start with '>')."
          echo "        Original file: $SEQ_PATH"
          exit 1
        fi
        if grep -n '^[^>].*U' "$SEQ_FOR_IMPORT" | head -n1 >/dev/null; then
          echo "[ERROR] Found U in sequence lines after U->T sanitization."
          exit 1
        fi

        # Import sequences
        qiime tools import \
          --type 'FeatureData[Sequence]' \
          --input-path "$SEQ_FOR_IMPORT" \
          --output-path {output.silva_fasta_qza}

        # Import taxonomy
        if [ "$MAJOR" -eq 132 ] || [ "$MAJOR" -eq 128 ]; then
          REPSET="$(echo "$CLUSTER" | sed 's/^NR//')"
          TAX_TSV_PATH="$(printf 'ref/qiime2/%s/SILVA_%s_QIIME_release/taxonomy/%s/%s/consensus_taxonomy_7_levels.txt' "$MAJOR" "$MAJOR" "$GENE_SUBFOLDER" "$REPSET")"
          if [ ! -s "$TAX_TSV_PATH" ]; then
            echo "[ERROR] Legacy taxonomy file not found: $TAX_TSV_PATH"; exit 2
          fi
          qiime tools import \
            --type 'FeatureData[Taxonomy]' \
            --input-format HeaderlessTSVTaxonomyFormat \
            --input-path "$TAX_TSV_PATH" \
            --output-path {output.silva_taxonomy_qza}
        else
          mkdir -p "data/process/custom-dada2-module/step2_taxonomy"
          TAX_TSV="$(printf 'data/process/custom-dada2-module/step2_taxonomy/silva_%s_%s.taxonomy.tsv' "$EFFECTIVE_VER" "$TOKEN")"
          # Extract "FeatureID<TAB>taxonomy" from FASTA headers (no braces anywhere)
          perl -ne '
            next unless /^>/;
            s/^>//;
            my $line = $_;                    # header minus leading ">"
            my ($id) = split(/\s/, $line, 2); # ID is first token
            $line =~ s/^\S+\s*//;             # drop first token; keep rest as taxonomy
            $id =~ s/\s.*$//;                 # just in case
            print "$id\t$line";
          ' "$SEQ_FOR_IMPORT" > "$TAX_TSV"

          if [[ ! -s "$TAX_TSV" ]]; then
            echo "[ERROR] Failed to derive taxonomy from FASTA headers into $TAX_TSV"
            echo "        Example header: "; head -n1 "$SEQ_FOR_IMPORT"
            exit 1
          fi

          qiime tools import \
            --type 'FeatureData[Taxonomy]' \
            --input-format HeaderlessTSVTaxonomyFormat \
            --input-path "$TAX_TSV" \
            --output-path {output.silva_taxonomy_qza}
        fi

        echo "[Process] Done."
        echo "[Process] Extracting gene region before training classifier..."

        qiime feature-classifier extract-reads \
          --i-sequences {output.silva_fasta_qza} \
          --p-f-primer {config[cutadapt][Fprimer]} \
          --p-r-primer {config[cutadapt][Rprimer]} \
          --p-min-length 100 \
          --p-max-length 400 \
          --p-n-jobs {config[dada2][cores]} \
          --p-batch-size 5 \
          --o-reads {output.silva_fasta}

        echo "[Process] Done."
        echo "[Process] Training naive Bayes classifier using SILVA reference data..."

        if [ "{params.use_vsearch}" = "1" ]; then
          echo "[Process] clustering='none' -> skip sklearn training (taxonomy will use vsearch)."
          : > {output.silva_classifier}
        else
          qiime feature-classifier fit-classifier-naive-bayes \
            --i-reference-reads {output.silva_fasta} \
            --i-reference-taxonomy {output.silva_taxonomy_qza} \
            --o-classifier {output.silva_classifier} \
            --p-verbose
        fi

        touch {output.checkpoint}
        echo "[Process] Done."
        """

rule custom_asv_dada2_taxonomy_silva: 
    input:
        repset = "data/process/custom-dada2-module/step1_dada2/dada2-custom-asv-rep-seqs.qza",
        silva_classifier = f"data/process/custom-dada2-module/step2_taxonomy/extracted_{SILVA_TAG}_classifier.qza",
        silva_ref_reads = f"data/process/custom-dada2-module/step2_taxonomy/extracted_{SILVA_TAG}.fna.qza",
        silva_ref_tax = "data/process/custom-dada2-module/step2_taxonomy/consensus_taxonomy_7_levels.txt.qza",
    output:
        sklearn = "data/process/custom-dada2-module/step2_taxonomy/taxonomy.qza",
        sklearn_o = "data/process/custom-dada2-module/step2_taxonomy/taxonomy.qzv",
        repset_tabulate = "data/process/custom-dada2-module/step2_taxonomy/repset_tabulated.qzv",
        sklearn_tsv_o = "data/process/custom-dada2-module/step2_taxonomy/taxonomy.tsv",
        sklearn_tsv_f = "data/process/custom-dada2-module/step2_taxonomy/taxonomy_formatted.tsv",
        checkpoint = touch("checkpoint/custom-dada2-module/step2b-complete_assign-taxonomy-silva.done"),
        vsearch_hits = temp(f"data/process/custom-dada2-module/step2_taxonomy/{SILVA_TAG}_vsearch_hits.qza"),
    conda: default_qiime2_conda
    params:
        use_vsearch = USE_VSEARCH,
    message: ">>>>>> [CUSTOM-DADA2 SUBMODULE] Step 2b - Assigning taxonomy using the SILVA database"
    shell:
        """
        echo "[Process] Classifying sequences..."

        if [ "{params.use_vsearch}" = "1" ]; then
            # Memory-friendly path for clustering='none'
            qiime feature-classifier classify-consensus-vsearch \
                --i-query {input.repset} \
                --i-reference-reads {input.silva_ref_reads} \
                --i-reference-taxonomy {input.silva_ref_tax} \
                --p-threads {config[taxonomy][cores]} \
                --p-maxaccepts 10 \
                --p-perc-identity 0.97 \
                --p-query-cov 0.8 \
                --o-classification {output.sklearn} \
                --o-search-results {output.vsearch_hits}
        else
            # Original sklearn path for clustered releases (e.g., NR99)
            qiime feature-classifier classify-sklearn \
                --i-classifier {input.silva_classifier} \
                --i-reads {input.repset} \
                --p-n-jobs {config[taxonomy][cores]} \
                --p-confidence {config[taxonomy][confidence_threshold]} \
                --p-pre-dispatch {config[taxonomy][dispatch]} \
                --o-classification {output.sklearn}
            : > {output.vsearch_hits}
        fi

        echo "[Process] Done."

        echo "[Process] Summarizing taxonomic assignments and generating outputs..."

        qiime metadata tabulate \
            --m-input-file {output.sklearn} \
            --o-visualization {output.sklearn_o}

        qiime metadata tabulate \
            --m-input-file {input.repset} \
            --m-input-file {output.sklearn} \
            --o-visualization {output.repset_tabulate}

        echo "[Process] Done."

        qiime tools export \
            --input-path {output.sklearn} \
            --output-path {output.sklearn_tsv_o} \
            --output-format TSVTaxonomyFormat

        Rscript workflow/scripts/format_taxonomy_v2.R -i {output.sklearn_tsv_o} -o {output.sklearn_tsv_f}
        
        touch {output.checkpoint}

        echo "[Process] Done."
        """

rule custom_asv_dada2_create_feature_table: 
    input:
        feature_table_hashed = "data/process/custom-dada2-module/step1_dada2/feature_table/feature-table-hashed.tsv",
        mapping = {config["mapping_file_1"]},
        taxonomy = "data/process/custom-dada2-module/step2_taxonomy/taxonomy.qza",
        sklearn_tsv_f = "data/process/custom-dada2-module/step2_taxonomy/taxonomy_formatted.tsv",
    output:
        feature_table_hashed_biom = "results/custom-dada2-module/feature_table/reformat/feature-table-hashed.biom",
        feature_table_hashed_qza = "results/custom-dada2-module/feature_table/reformat/feature-table-hashed.qza",
        feature_table_final = "results/custom-dada2-module/feature_table/feature-table-final.qza",
        feature_table_final_biom = "results/custom-dada2-module/feature_table/feature-table-final.biom",
        feature_table_final_biom_tax = "results/custom-dada2-module/feature_table/feature-table-final_w_taxa.biom",
        feature_table_final_tsv_tax = "results/custom-dada2-module/feature_table/feature-table-final_w_taxa.tsv",
        feature_table_final_qza_tax = "results/custom-dada2-module/feature_table/feature-table-final_w_taxa.qza",
        feature_table_final_filtered_qza = "results/custom-dada2-module/feature_table/feature-table-final_filtered.qza",
        feature_table_final_filtered_biom = "results/custom-dada2-module/feature_table/feature-table-final_filtered.biom",
        feature_table_final_filtered_biom_tax = "results/custom-dada2-module/feature_table/feature-table-final_w_taxa_filtered.biom",
        feature_table_final_filtered_tsv_tax = "results/custom-dada2-module/feature_table/feature-table-final_w_taxa_filtered.tsv",
        summary = touch("results/custom-dada2-module/feature_table/feature-table-summary.tsv"),
        checkpoint = touch("checkpoint/custom-dada2-module/step3-complete_compile-feature-table.done"),
    priority: 2
    conda: default_qiime2_conda
    message: ">>>>>> [CUSTOM-DADA2 SUBMODULE] Step 3 - Compiling Feature Tables"
    shell:
        """
        echo "[Process] Importing hashed feature table to artifact file for qiime2..."
 
        # Re-map names to easier sample IDs from manifest files
        biom convert -i {input.feature_table_hashed} -o {output.feature_table_hashed_biom} --table-type="OTU table" --to-hdf5
        qiime tools import --input-path {output.feature_table_hashed_biom} --type 'FeatureTable[Frequency]' --input-format BIOMV210Format --output-path {output.feature_table_hashed_qza}
        qiime feature-table group --i-table {output.feature_table_hashed_qza} --m-metadata-file {input.mapping} --m-metadata-column SampleName --p-mode sum --p-axis sample --o-grouped-table {output.feature_table_final}
        qiime tools export --input-path {output.feature_table_final} --output-path results/custom-dada2-module/feature_table
        mv results/custom-dada2-module/feature_table/feature-table.biom {output.feature_table_final_biom} 
        biom add-metadata -i {output.feature_table_final_biom} -o {output.feature_table_final_biom_tax} --observation-metadata-fp {input.sklearn_tsv_f} --sc-separated taxonomy
        biom convert -i {output.feature_table_final_biom_tax} -o {output.feature_table_final_tsv_tax} --to-tsv --header-key taxonomy   
    
        # Re-import into qiime2 for further processing
        qiime tools import --input-path {output.feature_table_final_biom_tax} --type 'FeatureTable[Frequency]' --input-format BIOMV210Format --output-path {output.feature_table_final_qza_tax}

        echo "[Process] Done."

        echo "[Process] Filtering mitochondria and chloroplast hits from data before conversion..." 
        
        qiime taxa filter-table --i-table {output.feature_table_final_qza_tax} --i-taxonomy {input.taxonomy} --p-exclude mitochondria,chloroplast --o-filtered-table {output.feature_table_final_filtered_qza}

        #if(config["taxonomy"]["reference_db_type"]=="silva"):
        #    qiime taxa filter-table --i-table {output.feature_table_final_qza_tax} --i-taxonomy {input.taxonomy} --p-exclude D_4__Mitochondria,D_3__Chloroplast --o-filtered-table {output.feature_table_final_filtered_qza}
        #if(config["taxonomy"]["reference_db_type"]=="silva"):
        #    qiime taxa filter-table --i-table {output.feature_table_final_qza_tax} --i-taxonomy {input.taxonomy} --p-exclude f__mitochondria,chloroplast --o-filtered-table {output.feature_table_final_filtered_qza}

        echo "[Process] Generating ASV feature table and converting output to biom and tsv files..."

        qiime tools export --input-path {output.feature_table_final_filtered_qza} --output-path results/custom-dada2-module/feature_table

        mv results/custom-dada2-module/feature_table/feature-table.biom {output.feature_table_final_filtered_biom}
        biom add-metadata -i {output.feature_table_final_filtered_biom} -o {output.feature_table_final_filtered_biom_tax} --observation-metadata-fp {input.sklearn_tsv_f} --sc-separated taxonomy
        biom convert -i {output.feature_table_final_filtered_biom_tax} -o {output.feature_table_final_filtered_tsv_tax} --to-tsv --header-key taxonomy
        biom summarize-table -i {output.feature_table_final_filtered_biom_tax} -o {output.summary}

        touch {output.checkpoint}

        echo "[Process] Done."
        """

rule custom_asv_dada2_rarefy_feature_table: 
    input:
        table = "results/custom-dada2-module/feature_table/feature-table-final_filtered.qza",
        sklearn_tsv_f = "data/process/custom-dada2-module/step2_taxonomy/taxonomy_formatted.tsv",
    output:
        rarefy = "results/custom-dada2-module/feature_table/rarefied/rarefied-feature-table-final-filtered.qza",
        rarefy_biom = "results/custom-dada2-module/feature_table/rarefied/rarefied-feature-table-final-filtered.biom",
        rarefy_tsv = "results/custom-dada2-module/feature_table/rarefied/rarefied-feature-table-final-filtered.tsv", 
        rarefy_biom_tax = "results/custom-dada2-module/feature_table/rarefied/rarefied-feature-table-final-w-taxa-filtered.biom",
        rarefy_tsv_tax = "results/custom-dada2-module/feature_table/rarefied/rarefied-feature-table-final-w-taxa-filtered.tsv",
        summary = "results/custom-dada2-module/feature_table/rarefied/rarefied_feature-table-summary.tsv",
        checkpoint = touch("checkpoint/custom-dada2-module/step4-complete_rarefy-feature-table.done"),
    conda: default_qiime2_conda
    message: ">>>>>> [QIIME2-DADA2 SUBMODULE] Step 4 - Rarefying Feature Tables"
    shell:
        """
        echo "[Process] Rarefying ASV feature table and converting output to biom and tsv files..."

        qiime feature-table rarefy --i-table {input.table} --p-sampling-depth {config[rarefaction_depth]} --o-rarefied-table {output.rarefy}

        qiime tools export --input-path {output.rarefy} --output-path results/custom-dada2-module/feature_table/rarefied/

        mv results/custom-dada2-module/feature_table/rarefied/feature-table.biom {output.rarefy_biom} 

        biom convert -i {output.rarefy_biom}  -o {output.rarefy_tsv} --to-tsv
        biom add-metadata -i {output.rarefy_biom} -o {output.rarefy_biom_tax} --observation-metadata-fp {input.sklearn_tsv_f} --sc-separated taxonomy
        biom convert -i {output.rarefy_biom_tax} -o {output.rarefy_tsv_tax} --to-tsv --header-key taxonomy
        biom summarize-table -i {output.rarefy_biom_tax} -o {output.summary}

        touch {output.checkpoint}

        echo "[Process] Done."
        """

rule custom_asv_dada2_visualize_taxonomy: 
    input:
        feature_table = "results/custom-dada2-module/feature_table/feature-table-final_filtered.qza",
        feature_table_rarefied = "results/custom-dada2-module/feature_table/rarefied/rarefied-feature-table-final-filtered.qza",
        taxonomy = "data/process/custom-dada2-module/step2_taxonomy/taxonomy.qza",
    output:
        taxa_plot = "results/custom-dada2-module/taxa_plots/taxa-bar-nr.qzv",
        taxa_plot_r = "results/custom-dada2-module/taxa_plots/taxa-bar-r.qzv",
        checkpoint = touch("checkpoint/custom-dada2-module/step5-complete_visualize-taxonomy.done"),
    conda: default_qiime2_conda
    message: ">>>>>> [QIIME2-DADA2 SUBMODULE] Step 5 - Generating taxa plot outputs"
    shell:
        """
        echo "[Process] Generating non-rarefied taxa plots..."

        qiime taxa barplot \
            --i-table {input.feature_table} \
            --i-taxonomy {input.taxonomy} \
            --m-metadata-file {config[mapping_file_2]} \
            --o-visualization {output.taxa_plot}

        echo "[Process] Done."

        echo "[Process] Generating rarefied taxa plots..."

        qiime taxa barplot \
            --i-table {input.feature_table_rarefied} \
            --i-taxonomy {input.taxonomy} \
            --m-metadata-file {config[mapping_file_2]} \
            --o-visualization {output.taxa_plot_r}

        touch {output.checkpoint}

        echo "[Process] Done."
        """

rule custom_asv_dada2_multiple_seq_alignment: 
    input:
        rep_set = "data/process/custom-dada2-module/step1_dada2/dada2-custom-asv-rep-seqs.qza",
    output:
        aligned = "results/custom-dada2-module/phylogeny/aligned-rep-seqs.qza",
        checkpoint = "checkpoint/custom-dada2-module/step6-complete_msa.done",
    conda: default_qiime2_conda
    message: ">>>>>> [QIIME2-DADA2 SUBMODULE] Step 6 - Generating multiple sequence alignment"
    shell:
        """
        echo "[Process] Generating multiple sequence alignment..."
        
        qiime alignment mafft \
            --i-sequences {input.rep_set} \
            --p-n-threads "auto" \
            --o-alignment {output.aligned}

        touch {output.checkpoint}

        echo "[Process] Done."
        """

rule custom_asv_dada2_construct_phylogeny_raxml: 
    input:
        aligned = "results/custom-dada2-module/phylogeny/aligned-rep-seqs.qza",
    output:
        aligned_masked = "results/custom-dada2-module/phylogeny/masked-aligned-rep-seqs.qza",
        phylogeny_unrooted = "results/custom-dada2-module/phylogeny/tree_unrooted.qza",
        phylogeny_rooted = "results/custom-dada2-module/phylogeny/tree_rooted.qza",
        checkpoint = touch("checkpoint/custom-dada2-module/step7-complete_phylogeny-raxml.done"),
    conda: default_qiime2_conda
    message: ">>>>>> [QIIME2-DADA2 SUBMODULE] Step 7 - Constructing phylogeny"
    shell:
        """
        echo "[Process] Masking phylogenetically uniformative columns before phylogenetic reconstruction..."
        
        qiime alignment mask \
            --i-alignment {input.aligned} \
            --p-max-gap-frequency {config[masking][gap_frequency]} \
            --p-min-conservation {config[masking][min_conservation]} \
            --o-masked-alignment {output.aligned_masked}

        echo "[Process] Done."

        echo "[Process] Generating phylogeny using RAxML..."

        qiime phylogeny raxml-rapid-bootstrap \
            --p-seed {config[raxml][seed]} \
            --p-rapid-bootstrap-seed {config[raxml][rbs_seed]} \
            --i-alignment {output.aligned_masked} \
            --p-substitution-model {config[raxml][model]} \
            --p-bootstrap-replicates {config[raxml][n_bootstraps]} \
            --p-raxml-version {config[raxml][raxml_version]} \
            --p-n-threads {config[raxml][threads]} \
            --o-tree {output.phylogeny_unrooted} \
            --verbose

        echo "[Process] Done."

        echo "[Process] Rooting tree..."   

        qiime phylogeny midpoint-root \
            --i-tree {output.phylogeny_unrooted} \
            --o-rooted-tree {output.phylogeny_rooted} 

        echo "[Process] Done."  

        echo "[Process] Exporting tree..."  

        qiime tools export \
            --input-path {output.phylogeny_rooted} \
            --output-path results/custom-dada2-module/phylogeny/

        touch {output.checkpoint}

        echo "[Process] Done."
        """

rule custom_asv_dada2_construct_phylogeny_fasttree: 
    input:
        aligned = "results/custom-dada2-module/phylogeny/aligned-rep-seqs.qza",
    output:
        aligned_masked = "results/custom-dada2-module/phylogeny/masked-aligned-rep-seqs.qza",
        phylogeny_unrooted = "results/custom-dada2-module/phylogeny/tree_unrooted.qza",
        phylogeny_rooted = "results/custom-dada2-module/phylogeny/tree_rooted.qza",
        checkpoint = touch("checkpoint/custom-dada2-module/step7-complete_phylogeny-fasttree.done"),
    conda: default_qiime2_conda
    message: ">>>>>> [QIIME2-DADA2 SUBMODULE] Step 7 - Constructing phylogeny"
    shell:
        """
        echo "[Process] Masking phylogenetically uniformative columns before phylogenetic reconstruction..."
        
        qiime alignment mask \
            --i-alignment {input.aligned} \
            --p-max-gap-frequency {config[masking][gap_frequency]} \
            --p-min-conservation {config[masking][min_conservation]} \
            --o-masked-alignment {output.aligned_masked}

        echo "[Process] Done."

        echo "[Process] Generating phylogeny using Fasttree..."

        qiime phylogeny fasttree \
            --i-alignment {output.aligned_masked} \
            --o-tree {output.phylogeny_unrooted} \
            --p-n-threads {config[fasttree][threads]} \
            --verbose

        echo "[Process] Done."

        echo "[Process] Rooting tree..."   

        qiime phylogeny midpoint-root \
            --i-tree {output.phylogeny_unrooted} \
            --o-rooted-tree {output.phylogeny_rooted} 

        echo "[Process] Done."  

        echo "[Process] Exporting tree..."  

        qiime tools export \
            --input-path {output.phylogeny_rooted} \
            --output-path results/custom-dada2-module/phylogeny/

        touch {output.checkpoint}

        echo "[Process] Done."
        """

rule custom_asv_dada2_alpha_rarefaction: 
    input:
        feature_table = "results/custom-dada2-module/feature_table/feature-table-final_filtered.qza",
        phylogeny_rooted = "results/custom-dada2-module/phylogeny/tree_rooted.qza",
        mapping = {config["mapping_file_2"]},
        #checkpoint = "checkpoint/custom-dada2-module/step5-complete_visualize-taxonomy",
    output:
        rarefaction = "results/custom-dada2-module/alpha_rarefaction/alpha-rarefaction.qzv",
        checkpoint = touch("checkpoint/custom-dada2-module/step8-complete_alpha-rarefaction.done"),
    conda: default_qiime2_conda
    message: ">>>>>> [QIIME2-DADA2 SUBMODULE] Step 8 - Generating alpha rarefaction plots"
    shell:
        """
        echo "[Process] Generating alpha rarefaction plots..."   

        qiime diversity alpha-rarefaction \
            --i-table {input.feature_table} \
            --i-phylogeny {input.phylogeny_rooted} \
            --p-max-depth {config[rarefaction_depth]} \
            --p-min-depth {config[alpha_min_depth]} \
            --p-steps {config[alpha_steps]} \
            --p-iterations {config[alpha_interations]} \
            --m-metadata-file {input.mapping} \
            --o-visualization {output.rarefaction} \
            --verbose
        
        touch {output.checkpoint}

        echo "[Process] Done."
        """

rule custom_asv_dada2_alpha_diversity: 
    input:
        feature_table = "results/custom-dada2-module/feature_table/feature-table-final_filtered.qza",
        phylogeny_rooted = "results/custom-dada2-module/phylogeny/tree_rooted.qza",
        mapping = {config["mapping_file_2"]},
    output:
        faith = "results/custom-dada2-module/alpha_diversity/kruskal-wallis/faith-pd-group-significance.qzv",
        shannon = "results/custom-dada2-module/alpha_diversity/kruskal-wallis/shannon-group-significance.qzv",
        observed = "results/custom-dada2-module/alpha_diversity/kruskal-wallis/observed-group-significance.qzv",
        evenness = "results/custom-dada2-module/alpha_diversity/kruskal-wallis/evenness-group-significance.qzv",
        faith_c = "results/custom-dada2-module/alpha_diversity/correlations/faith-pd-correlations.qzv",
        shannon_c = "results/custom-dada2-module/alpha_diversity/correlations/shannon-correlation.qzv",
        observed_c = "results/custom-dada2-module/alpha_diversity/correlations/observed-correlation.qzv",
        evenness_c = "results/custom-dada2-module/alpha_diversity/correlations/evenness-correlation.qzv",
        checkpoint = touch("checkpoint/custom-dada2-module/step9-complete_alpha-diversity.done"),
    params:
        outdir = "results/custom-dada2-module/alpha_diversity/core_metrics",
    conda: default_qiime2_conda
    message: ">>>>>> [QIIME2-DADA2 SUBMODULE] Step 9 - Running alpha diversity analyses"
    shell:
        """
        echo "[Process] Calculating core alpha diversity..."
        
        qiime diversity core-metrics-phylogenetic \
            --i-phylogeny {input.phylogeny_rooted} \
            --i-table {input.feature_table} \
            --p-sampling-depth {config[rarefaction_depth]} \
            --m-metadata-file {input.mapping} \
            --output-dir {params.outdir}

        echo "[Process] Done."

        echo "[Process] Conducting KW Tests between metadata and diversity metrics..."

        qiime diversity alpha-group-significance --i-alpha-diversity {params.outdir}/faith_pd_vector.qza --m-metadata-file {input.mapping} --o-visualization {output.faith}
        qiime diversity alpha-group-significance --i-alpha-diversity {params.outdir}/shannon_vector.qza --m-metadata-file {input.mapping} --o-visualization {output.shannon}
        qiime diversity alpha-group-significance --i-alpha-diversity {params.outdir}/observed_features_vector.qza --m-metadata-file {input.mapping} --o-visualization {output.observed}
        qiime diversity alpha-group-significance --i-alpha-diversity {params.outdir}/evenness_vector.qza --m-metadata-file {input.mapping} --o-visualization {output.evenness}

        echo "[Process] Done."

        echo "[Process] Conducting correlation tests between metadata and diversity metrics..."

        qiime diversity alpha-correlation --i-alpha-diversity {params.outdir}/faith_pd_vector.qza --m-metadata-file {input.mapping} --o-visualization {output.faith_c}
        qiime diversity alpha-correlation --i-alpha-diversity {params.outdir}/shannon_vector.qza --m-metadata-file {input.mapping} --o-visualization {output.shannon_c}
        qiime diversity alpha-correlation --i-alpha-diversity {params.outdir}/observed_features_vector.qza --m-metadata-file {input.mapping} --o-visualization {output.observed_c}
        qiime diversity alpha-correlation --i-alpha-diversity {params.outdir}/evenness_vector.qza --m-metadata-file {input.mapping} --o-visualization {output.evenness_c}

        touch {output.checkpoint}

        echo "[Process] Done."
        """

rule custom_asv_dada2_beta_diversity: 
    input:
        feature_table_rarefied = "results/custom-dada2-module/feature_table/rarefied/rarefied-feature-table-final-filtered.qza",
        taxonomy = "data/process/custom-dada2-module/step2_taxonomy/taxonomy.qza",
        phylogeny_rooted = "results/custom-dada2-module/phylogeny/tree_rooted.qza",
        mapping = {config["mapping_file_2"]},
        rep_set = "data/process/custom-dada2-module/step1_dada2/dada2-custom-asv-rep-seqs.qza",
    output:
        bray = "results/custom-dada2-module/beta_diversity/bray_curtis.qza",
        bray_pcoa = "results/custom-dada2-module/beta_diversity/bray_curtis_pcoa.qza",
        bray_pcoa_biplot = "results/custom-dada2-module/beta_diversity/bray_curtis_pcoa_biplot.qza",
        bray_pcoa_emp = "results/custom-dada2-module/beta_diversity/bray_curtis_pcoa_emperor.qzv",
        unweighted_unifrac = "results/custom-dada2-module/beta_diversity/unweighted_unifrac.qza",
        unweighted_unifrac_pcoa = "results/custom-dada2-module/beta_diversity/unweighted_unifrac_pcoa.qza",
        unweighted_unifrac_pcoa_biplot = "results/custom-dada2-module/beta_diversity/unweighted_unifrac_pcoa_biplot.qza",
        unweighted_unifrac_pcoa_emp = "results/custom-dada2-module/beta_diversity/unweighted_unifrac_pcoa_emperor.qzv",
        weighted_unifrac = "results/custom-dada2-module/beta_diversity/weighted_unifrac.qza",
        weighted_unifrac_pcoa = "results/custom-dada2-module/beta_diversity/weighted_unifrac_pcoa.qza",
        weighted_unifrac_pcoa_biplot = "results/custom-dada2-module/beta_diversity/weighted_unifrac_pcoa_biplot.qza",
        weighted_unifrac_pcoa_emp = "results/custom-dada2-module/beta_diversity/weighted_unifrac_pcoa_emperor.qzv",
        feature_table_rarefied_rf = "results/custom-dada2-module/feature_table/rarefied/rarefied-dada2-asv-table_rf.qza",
        check_final = "checkpoint/16S-custom-dada2-complete.done",
    conda: default_qiime2_conda
    message: ">>>>>> [QIIME2-DADA2 SUBMODULE] Step 10 - Generating beta-diversity outputs"
    shell:
        """
        echo "[Process] Calculating Bray-Curtis (dis)similarities..."

        qiime diversity beta \
            --i-table {input.feature_table_rarefied} \
            --p-metric braycurtis \
            --p-n-jobs auto \
            --o-distance-matrix {output.bray}

        echo "[Process] Done."

        echo "[Process] Calculating unweighted and weighted UniFrac distances..."

        qiime diversity beta-phylogenetic \
            --i-table {input.feature_table_rarefied} \
            --i-phylogeny {input.phylogeny_rooted} \
            --p-metric unweighted_unifrac \
            --p-threads auto \
            --o-distance-matrix {output.unweighted_unifrac}

        qiime diversity beta-phylogenetic \
            --i-table {input.feature_table_rarefied} \
            --i-phylogeny {input.phylogeny_rooted} \
            --p-metric weighted_unifrac \
            --p-threads auto \
            --o-distance-matrix {output.weighted_unifrac}

        echo "[Process] Done."

        echo "[Process] Conducting Principal Coordinate Analysis on pair-wise distance matrices..."

        qiime diversity pcoa --i-distance-matrix {output.bray} --o-pcoa {output.bray_pcoa}
        qiime diversity pcoa --i-distance-matrix {output.unweighted_unifrac} --o-pcoa {output.unweighted_unifrac_pcoa}
        qiime diversity pcoa --i-distance-matrix {output.weighted_unifrac} --o-pcoa {output.weighted_unifrac_pcoa}

        echo "[Process] Done."

        echo "[Process] Generating Emperor PCoA biplots..."

        qiime feature-table relative-frequency --i-table {input.feature_table_rarefied} --o-relative-frequency-table {output.feature_table_rarefied_rf}

        qiime diversity pcoa-biplot --i-pcoa {output.bray_pcoa} --i-features {output.feature_table_rarefied_rf} --o-biplot {output.bray_pcoa_biplot}
        qiime emperor biplot --i-biplot {output.bray_pcoa_biplot} --m-sample-metadata-file {input.mapping} --m-feature-metadata-file {input.rep_set} --o-visualization {output.bray_pcoa_emp}

        qiime diversity pcoa-biplot --i-pcoa {output.unweighted_unifrac_pcoa} --i-features {output.feature_table_rarefied_rf} --o-biplot {output.unweighted_unifrac_pcoa_biplot}
        qiime emperor biplot --i-biplot {output.unweighted_unifrac_pcoa_biplot} --m-sample-metadata-file {input.mapping} --m-feature-metadata-file {input.rep_set} --o-visualization {output.unweighted_unifrac_pcoa_emp}

        qiime diversity pcoa-biplot --i-pcoa {output.weighted_unifrac_pcoa} --i-features {output.feature_table_rarefied_rf} --o-biplot {output.weighted_unifrac_pcoa_biplot}
        qiime emperor biplot --i-biplot {output.weighted_unifrac_pcoa_biplot} --m-sample-metadata-file {input.mapping} --m-feature-metadata-file {input.rep_set} --o-visualization {output.weighted_unifrac_pcoa_emp}

        echo "[Process] Done."

        touch {output.check_final}
        """
