# step 11 - mobile element insertions, off by default (mei_analysis: true to run it)
# 11A finds MEI reads per sample, 11B merges each sample group and calls unique candidates


def _mei_genes_arg(wc):
    # mei_genes: only look at these panel genes ([] = all of them)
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
        genes_arg   = _mei_genes_arg,
        min_len     = config.get("mei_min_len", 100),
        site_min    = config.get("mei_min_site_reads", 3),
        site_window = config.get("mei_site_window", 5),
        adapter     = config.get("mei_adapter_seq", "AAGCAGTGGTATCAACGCAGAGTAC"),
        adapter_k   = config.get("mei_adapter_k", 12),
        adapter_mm  = config.get("mei_adapter_mismatches", 1),
        adapter_win = config.get("mei_adapter_window", 50),
        min_ident   = config.get("mei_min_identity", 0.8),
        min_aln     = config.get("mei_min_aln", 50),
        # minimap2 from the pipeline's conda env unless minimap2_exec is set
        minimap2    = config.get("minimap2_exec") or (str(config["conda_env"]) + "/bin/minimap2"),
        script      = workflow.basedir + "/scripts/_11A_find_mei_reads.py",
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
            --sample             {wildcards.sample} \\
            --bam                {input.bam} \\
            --bed                {input.bed} \\
            {params.genes_arg} \\
            --library            {input.library} \\
            --min-len            {params.min_len} \\
            --min-site-reads     {params.site_min} \\
            --site-window        {params.site_window} \\
            --adapter            {params.adapter} \\
            --adapter-k          {params.adapter_k} \\
            --adapter-mismatches {params.adapter_mm} \\
            --adapter-window     {params.adapter_win} \\
            --min-identity       {params.min_ident} \\
            --min-aln            {params.min_aln} \\
            --minimap2           {params.minimap2} \\
            --threads            {threads} \\
            --sites-outfile      {output.sites} \\
            --reads-outfile      {output.reads} \\
            --timing-outfile     {output.timing} \\
        > {log} 2>&1
        """


def _mei_sample_files(samples, kind):
    return [str(SAMPLES[s]["outdir"]) + "/mei_analysis/" + str(s) + "_mei_" + kind + ".tsv" for s in samples]


_mei_group_dir = (config["output_dir"] + "/{cohort_id}/{bed_id}/output/sample_types/{sample_type}/output/"
                  "merged_mei_analysis")


rule _11B_merge_mei_sites:
    input:
        sites   = lambda wc: _mei_sample_files(_mei_group_samples(wc), "sites"),
        reads   = lambda wc: _mei_sample_files(_mei_group_samples(wc), "reads"),
        timings = lambda wc: _mei_sample_files(_mei_group_samples(wc), "timing"),
    output:
        sites      = _mei_group_dir + "/{sample_type}_mei_sites_all.tsv",
        candidates = _mei_group_dir + "/{sample_type}_mei_candidates.tsv",
        summary    = _mei_group_dir + "/{sample_type}_mei_summary.tsv",
    params:
        pres_n    = config.get("mei_present_min_reads", 3),
        pres_win  = config.get("mei_present_window", 20),
        min_reads = config.get("mei_min_reads", 10),
        min_frac  = config.get("mei_min_fraction", 0.2),
        merge_d   = config.get("mei_merge_distance", 5),
        script    = workflow.basedir + "/scripts/_11B_merge_mei_sites.py",
    threads: 1
    resources:
        mem_mb  = lambda wc, attempt: attempt * 8192,
        runtime = 60,
    log:
        config["output_dir"] + "/{cohort_id}/{bed_id}/output/sample_types/{sample_type}/logs/{sample_type}_11B_merge_mei_sites.log"
    shell:
        """
        mkdir -p $(dirname {output.sites}) $(dirname {log})
        python -u {params.script} --sites {input.sites} --reads {input.reads} --timings {input.timings} \\
            --present-min-reads {params.pres_n} \\
            --present-window    {params.pres_win} \\
            --min-reads         {params.min_reads} \\
            --min-fraction      {params.min_frac} \\
            --merge-distance    {params.merge_d} \\
            --sites-outfile      {output.sites} \\
            --candidates-outfile {output.candidates} \\
            --summary-outfile    {output.summary} 2>&1 | tee {log}
        """
