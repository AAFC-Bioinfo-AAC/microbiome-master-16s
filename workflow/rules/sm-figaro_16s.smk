import os

# Convenience handles for config sections
FIGARO_CFG_16S = config.get("dada2_param_optimization_16S", {})
FIGARO_TOOL    = config.get("figaro", {})

# Where FIGARO is installed (from config.yaml)
FIGARO_REPO   = FIGARO_TOOL.get(
    "repo_dir",
    "/gpfs/fs7/aafc/labs/phillipsl_lab/workspace/tools/figaro"
)
FIGARO_PYTHON = FIGARO_TOOL.get("python", "python3")

# Full path to figaro.py
FIGARO_SCRIPT = os.path.join(FIGARO_REPO, "figaro", "figaro.py")

rule figaro_16S:
    """
    Run FIGARO on 16S FASTQs to compute optimal trimming / maxEE parameters.
    Uses the command-line Python version of FIGARO (figaro.py).
    """
    input:
        fq_dir = lambda wc: FIGARO_CFG_16S["input_dir"]
    output:
        json = FIGARO_CFG_16S["figaro_output_json"]
    params:
        amplicon    = lambda wc: FIGARO_CFG_16S["amplicon_length"],
        fprimer     = lambda wc: FIGARO_CFG_16S["forward_primer_length"],
        rprimer     = lambda wc: FIGARO_CFG_16S["reverse_primer_length"],
        min_ovl     = lambda wc: FIGARO_CFG_16S["min_overlap"],
        outdir      = lambda wc: FIGARO_CFG_16S["figaro_output_dir"],
        figaro_py   = FIGARO_PYTHON,
        figaro_script = FIGARO_SCRIPT
    threads: 4
    log:
        "results/figaro/logs/figaro.log"
    shell:
        r"""
        mkdir -p {params.outdir}

        # Run FIGARO via its Python script
        {params.figaro_py} {params.figaro_script} \
          -i {input.fq_dir} \
          -o {params.outdir} \
          -a {params.amplicon} \
          -f {params.fprimer} \
          -r {params.rprimer} \
          -m {params.min_ovl} &> {log}
        """

rule figaro_16S_to_yaml:
    """
    Convert FIGARO JSON output to a tiny YAML with DADA2 parameters for 16S.
    """
    input:
        json = FIGARO_CFG_16S["figaro_output_json"]
    output:
        yaml = FIGARO_CFG_16S["figaro_params_yaml"]
    params:
        min_ret = lambda wc: FIGARO_CFG_16S["min_read_retention"]
    log:
        "results/figaro/logs/figaro_to_yaml.log"
    shell:
        r"""
        mkdir -p $(dirname {output.yaml})
        python workflow/scripts/figaro_to_yaml_16s.py \
            {input.json} {output.yaml} {params.min_ret} &> {log}
        """
