# step 11 - recurrent soft clips: positions where >= softclip_min_reads reads are clipped (>= softclip_min_clip bp,
# not oligo(dT)/TSO priming next to the alignment) at the same base, make up >= softclip_min_fraction of the reads
# covering it, and share a sequence (median identity to the medoid clip >= softclip_min_identity). 11B then keeps the
# sites that fewer than softclip_sample_fraction of the other samples of the same type have.

def _softclip_genes_arg(wc):
    genes = config.get("softclip_genes") or []
    if isinstance(genes, str):
        genes = [g for g in re.split(r"[,;\s]+", genes) if g]
    return ("--genes " + " ".join(shlex.quote(str(g)) for g in genes)) if genes else ""


# 11A per sample
rule _11A_find_softclip_sites:
    input:
        bam = lambda wc: SAMPLES[wc.sample]["bam"],
        bed = lambda wc: SAMPLES[wc.sample]["bed"],
    output:
        sites  = "{outdir}/softclip_analysis/{sample}_softclip_sites.tsv",
        present = "{outdir}/softclip_analysis/{sample}_softclip_present.tsv",
        timing = "{outdir}/softclip_analysis/{sample}_softclip_timing.tsv",
    params:
        genes_arg = _softclip_genes_arg,
        min_clip  = config.get("softclip_min_clip", 100),
        adapt_win = config.get("softclip_adapter_window", 50),
        min_term  = config.get("softclip_min_terminating_fraction", 0.9),
        min_reads = config.get("softclip_min_reads", 15),
        min_frac  = config.get("softclip_min_fraction", 0.3),
        min_ident = config.get("softclip_min_identity", 0.75),
        pres_frac = config.get("softclip_present_fraction", 0.05),
        pres_n    = config.get("softclip_present_min_reads", 2),
        rep_score = config.get("softclip_repeat_score", 0.75),
        script    = workflow.basedir + "/scripts/_11A_find_softclip_sites.py",
    threads: 1
    resources:
        mem_mb  = lambda wc, attempt: attempt * 8192,
        runtime = config["time"],
    log:
        "{outdir}/../logs/{sample}_11A_find_softclip_sites.log"
    shell:
        """
        mkdir -p $(dirname {output.sites}) $(dirname {log})
        python -u {params.script} \\
            --sample         {wildcards.sample} \\
            --bam            {input.bam} \\
            --bed            {input.bed} \\
            {params.genes_arg} \\
            --min-clip       {params.min_clip} \\
            --adapter-window {params.adapt_win} \\
            --min-terminating-fraction {params.min_term} \\
            --min-reads      {params.min_reads} \\
            --min-fraction   {params.min_frac} \\
            --min-identity   {params.min_ident} \\
            --present-fraction   {params.pres_frac} \\
            --present-min-reads  {params.pres_n} \\
            --present-outfile    {output.present} \\
            --repeat-score       {params.rep_score} \\
            --sites-outfile  {output.sites} \\
            --timing-outfile {output.timing} \\
        > {log} 2>&1
        """


def _softclip_sample_files(samples, kind):
    return [str(SAMPLES[s]["outdir"]) + "/softclip_analysis/" + str(s) + "_softclip_" + kind + ".tsv" for s in samples]


_softclip_group_dir = (config["output_dir"] + "/{cohort_id}/{bed_id}/output/sample_types/{sample_type}/output/"
                       "softclip_analysis")


# 11B merge per sample-type group (with softclip_samples set, only those samples of the group), and keep the
# sites present in fewer than softclip_sample_fraction of the other samples merged together
rule _11B_merge_softclip_sites:
    input:
        sites   = lambda wc: _softclip_sample_files(softclip_group_samples(_group_id_from_ids(wc.cohort_id, wc.bed_id, wc.sample_type)), "sites"),
        present = lambda wc: _softclip_sample_files(softclip_group_samples(_group_id_from_ids(wc.cohort_id, wc.bed_id, wc.sample_type)), "present"),
        timings = lambda wc: _softclip_sample_files(softclip_group_samples(_group_id_from_ids(wc.cohort_id, wc.bed_id, wc.sample_type)), "timing"),
    output:
        sites   = _softclip_group_dir + "/{sample_type}_softclip_sites_all.tsv",
        summary = _softclip_group_dir + "/{sample_type}_softclip_summary.tsv",
    params:
        max_frac = config.get("softclip_sample_fraction", 0),
        qc_mad   = config.get("softclip_qc_mad_multiplier", 5),
        max_local = config.get("softclip_max_local_fraction", 0.5),
        script   = workflow.basedir + "/scripts/_11B_merge_softclip_sites.py",
    threads: 1
    resources:
        mem_mb  = 4096,
        runtime = 30,
    log:
        config["output_dir"] + "/{cohort_id}/{bed_id}/output/sample_types/{sample_type}/logs/{sample_type}_11B_merge_softclip_sites.log"
    shell:
        """
        mkdir -p $(dirname {log})
        python -u {params.script} --sites {input.sites} --present {input.present} --timings {input.timings} \\
            --max-sample-fraction {params.max_frac} \\
            --qc-mad-multiplier {params.qc_mad} \\
            --max-local-fraction {params.max_local} \\
            --sites-outfile {output.sites} --summary-outfile {output.summary} 2>&1 | tee {log}
        """
