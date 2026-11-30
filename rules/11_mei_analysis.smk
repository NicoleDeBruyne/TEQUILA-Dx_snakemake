# step 11 - mobile element insertions (MEIs), separate from the rest of the pipeline (mei_analysis: true to run it).
# 11A, per sample: every insertion (CIGAR I) and soft clip of at least
# mei_min_len bases in the panel genes is aligned with minimap2 to the mobile-element consensus library
# (mei_library, built by setup.sh with scripts/make_mei_library.py); those with >= mei_min_identity identity over
# >= mei_min_aln bases are MEI reads, grouped into sites by breakpoint, kind and family. 11B, per sample type: sites
# that other
# samples of the type also have are flagged (unique = False), and the candidates are the unique sites with enough
# support (mei_min_reads, mei_min_fraction). Record-keeping columns (priming next to the alignment, far-end poly(A),
# supplementary alignments) are kept for choosing filters later.


def _mei_genes_arg(wc):
    """mei_genes: only these panel genes ([] = every panel gene)"""
    genes = config.get("mei_genes") or []
    if isinstance(genes, str):
        genes = [g for g in re.split(r"[,;\s]+", genes) if g]
    return ("--genes " + " ".join(shlex.quote(str(g)) for g in genes)) if genes else ""


def _mei_group_samples(wc):
    return GROUPS[_group_id_from_ids(wc.cohort_id, wc.bed_id, wc.sample_type)]


rule _11A_find_mei_reads:
    input:
        bam = lambda wc: SAMPLES[wc.sample]["bam"],
        bed = lambda wc: SAMPLES[wc.sample]["bed"],
        library = config["mei_library"],
    output:
        sites  = "{outdir}/mei_analysis/{sample}_mei_sites.tsv",
        reads  = "{outdir}/mei_analysis/{sample}_mei_reads.tsv",
        timing = "{outdir}/mei_analysis/{sample}_mei_timing.tsv",
    params:
        genes_arg = _mei_genes_arg,
        min_len   = config.get("mei_min_len", 50),
        min_ident = config.get("mei_min_identity", 0.8),
        min_aln   = config.get("mei_min_aln", 50),
        prim_win  = config.get("mei_priming_window", 50),
        site_min  = config.get("mei_min_site_reads", 3),
        site_bin  = config.get("mei_site_bin", 10),
        site_max  = config.get("mei_max_reads_per_site", 200),
        # the pipeline's conda env has minimap2 (as for phasing); minimap2_exec overrides
        minimap2  = config.get("minimap2_exec") or (str(config["conda_env"]) + "/bin/minimap2"),
        script    = workflow.basedir + "/scripts/_11A_find_mei_reads.py",
    threads: 8
    resources:
        mem_mb  = lambda wc, attempt: attempt * 16384,
        runtime = config["time"],
    log:
        "{outdir}/../logs/{sample}_11A_find_mei_reads.log"
    shell:
        """
        mkdir -p $(dirname {output.sites}) $(dirname {log})
        python -u {params.script} \\
            --sample        {wildcards.sample} \\
            --bam           {input.bam} \\
            --bed           {input.bed} \\
            {params.genes_arg} \\
            --library       {input.library} \\
            --min-len       {params.min_len} \\
            --min-identity  {params.min_ident} \\
            --min-aln       {params.min_aln} \\
            --priming-window {params.prim_win} \\
            --min-site-reads {params.site_min} \\
            --site-bin      {params.site_bin} \\
            --max-reads-per-site {params.site_max} \\
            --minimap2      {params.minimap2} \\
            --threads       {threads} \\
            --sites-outfile  {output.sites} \\
            --reads-outfile  {output.reads} \\
            --timing-outfile {output.timing} \\
        > {log} 2>&1
        """


def _mei_sample_files(samples, kind):
    return [str(SAMPLES[s]["outdir"]) + "/mei_analysis/" + str(s) + "_mei_" + kind + ".tsv" for s in samples]


_mei_group_dir = (config["output_dir"] + "/{cohort_id}/{bed_id}/output/sample_types/{sample_type}/output/"
                  "mei_analysis")


rule _11B_merge_mei_sites:
    input:
        sites   = lambda wc: _mei_sample_files(_mei_group_samples(wc), "sites"),
        timings = lambda wc: _mei_sample_files(_mei_group_samples(wc), "timing"),
    output:
        sites   = _mei_group_dir + "/{sample_type}_mei_sites_all.tsv",
        summary = _mei_group_dir + "/{sample_type}_mei_summary.tsv",
        candidates = _mei_group_dir + "/{sample_type}_mei_candidates.tsv",
    params:
        max_frac = config.get("mei_sample_fraction", 0),
        pres_n   = config.get("mei_present_min_reads", 1),
        pres_win = config.get("mei_present_window", 20),
        min_reads = config.get("mei_min_reads", 10),
        min_frac  = config.get("mei_min_fraction", 0.2),
        max_prim  = config.get("mei_max_priming_fraction", 1.0),
        script   = workflow.basedir + "/scripts/_11B_merge_mei_sites.py",
    threads: 1
    resources:
        mem_mb  = 4096,
        runtime = 30,
    log:
        config["output_dir"] + "/{cohort_id}/{bed_id}/output/sample_types/{sample_type}/logs/{sample_type}_11B_merge_mei_sites.log"
    shell:
        """
        mkdir -p $(dirname {log})
        python -u {params.script} --sites {input.sites} --timings {input.timings} \\
            --max-sample-fraction {params.max_frac} \\
            --present-min-reads {params.pres_n} \\
            --present-window {params.pres_win} \\
            --min-reads {params.min_reads} --min-fraction {params.min_frac} \\
            --max-priming-fraction {params.max_prim} \\
            --sites-outfile {output.sites} --summary-outfile {output.summary} \\
            --candidates-outfile {output.candidates} 2>&1 | tee {log}
        """
