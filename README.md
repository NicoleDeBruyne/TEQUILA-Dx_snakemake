# TEQUILA-Dx Snakemake Pipeline

Snakemake pipeline for diagnostic analysis of long-read RNA-seq. It calls variants, phases reads, looks for ASE,
splice junction and isoform usage outliers, and can look for mobile element insertions. Results from all samples
get merged into one hit list per gene panel.

## Steps

Per sample (one long-read RNA-seq BAM each):

1. `1_call_variants` - variant calling with [longcallR](https://github.com/huangnengCSU/longcallR), [NanoTS](https://github.com/Xinglab/NanoTS), [Clair3-RNA](https://github.com/HKU-BAL/Clair3-RNA) and [DeepVariant](https://github.com/google/deepvariant). If a sample has a `wgs_vcf`, the WGS variants are prepared and phased too.
2. `2_compile_variants` - combines the four VCFs, annotates with gnomAD, ClinVar, ANNOVAR, CADD and SpliceAI, and keeps rare, possibly damaging variants.
3. `3_phase_reads` - haplotype BAMs per gene where possible, plus a table of which BAMs go with which gene. WGS samples are also phased from RNA alone and checked against the WGS phasing.
4. `4_ase_analysis` - binomial test per gene on the haplotype read counts.
5. `5_junction_analysis` - junction usage compared to GTEx tissue(s) with a beta-binomial test.
6. `6_sample_qc` - on-target rate, read lengths, full-length ratio and coverage over each gene's canonical transcript. Samples with HPO terms also get an AMELIE gene ranking.
7. `7_sample_gene_quantification` - gene expression by read count, coverage and splice-site assignment, and a StringTie assembly for AMALGAM.

Per group of samples (same cohort, BED panel and `sample_type`):

8. `8_cohort_junction_analysis` - junction usage compared to the rest of the group instead of GTEx. Needs at least `cohort_jxn_zscore_n_threshold` samples. Uses a modified z-score in smaller groups and beta-binomial once there are `cohort_jxn_beta_min_samples`.
9. `9_cohort_transcript_analysis` - AMALGAM merges the StringTie assemblies into a group transcriptome, annotates ORFs and quantifies each sample (9A-9E). Groups with at least `cohort_jxn_beta_min_samples` samples are also tested for isoform usage outliers, leave-one-out, beta-binomial per isoform and Dirichlet-multinomial for the whole gene (9F-9G).
10. `10_merge_results` - merges everything: per-group variant, ASE and junction tables, `merged_all_hits.tsv` per BED panel (`default` and `with_ss_IR` versions), cohort QC, gene expression matrices and box plots, WGS concordance, and a PDF report plus an HTML review page per sample. This step never reads a BAM, so rerunning it (e.g. after adding a sample or an alias) is quick.
11. `11_mei_analysis` - off by default (`mei_analysis: true`). Long soft clips and insertions are aligned to Alu/L1/SVA/HERV-K consensus sequences (11A, per sample), and sites that no other sample in the group has are listed as candidates (11B, per group). Not part of the hit list.

## Repository structure

```
TEQUILA-Dx_snakemake/
├── Snakefile
├── config/
│   └── config.yaml                     # default paths, thresholds, and which steps run
├── profile/                            # SLURM profile (Snakemake 7)
│   ├── config.yaml
│   ├── slurm-submit.py
│   ├── slurm-status.py
│   ├── slurm-jobscript.sh
│   └── slurm_utils.py
├── rules/
│   ├── 1_call_variants.smk
│   ├── 2_compile_variants.smk
│   ├── 3_phase_reads.smk
│   ├── 4_ase_analysis.smk
│   ├── 5_junction_analysis.smk
│   ├── 6_sample_qc.smk
│   ├── 7_sample_gene_quantification.smk
│   ├── 8_cohort_junction_analysis.smk
│   ├── 9_cohort_transcript_analysis.smk
│   ├── 10_merge_results.smk
│   └── 11_mei_analysis.smk
├── scripts/                             # named after the rule that runs them, e.g. _11A_...
├── resources/
│   └── omim_data/OMIM.tsv               # everything else in resources/ comes from setup.sh
├── environment.yaml                     # main env (Snakemake 7)
├── environment_compile_variants.yaml    # only for compile_variants, since CADD needs Snakemake >= 8.25.2
└── setup.sh
```

## Requirements

- Linux with SLURM (the profile is written for SLURM)
- conda or mamba (setup.sh uses mamba if it's there)
- Singularity/Apptainer for NanoTS, Clair3-RNA and DeepVariant
- Lots of disk space for reference data: gnomAD ~600GB, CADD ~460GB, SpliceAI ~90GB
- ANNOVAR and the SpliceAI precomputed scores need free registrations, so setup.sh can't download them. It tells you what to do.

## Setup

```bash
git clone <this-repo>
cd TEQUILA-Dx_snakemake
./setup.sh
```

It's fine to rerun setup.sh, it skips whatever is already there. It sets up:
- the `envs/conda_env` and `envs/conda_env_compile_variants` conda envs
- GENCODE v44 GRCh38 genome and annotation
- NanoTS, and checks longcallR
- GTEx (v11) junction count matrices per sample type
- gnomAD v4.1 and ClinVar
- CADD-scripts v1.7.1 and `CADD_wrapper.sh`
- AMALGAM
- the MEI library for step 11 (`resources/mei_consensus.fa`, from Dfam)
- checks for ANNOVAR, the SpliceAI scores and `resources/omim_data/OMIM.tsv`

Paths in config.yaml are relative to the pipeline folder by default (`resources/`, `envs/`), but absolute paths work
too. `gnomad_base`, `clinvar_vcf` and `cadd_script` can be set to `"remote"` to use the public files online instead
of local copies.

## Configuration

`config/config.yaml` has the defaults (reference paths, thresholds, which steps run). The Snakefile loads it.

Each run also needs a run config listing the samples, passed with `--config run=<path>`. Any other setting can go
at the top of the run config too (e.g. `mei_analysis: true`), and it wins over config.yaml and the command line.

```yaml
output_dir: "/path/to/output"   # or --config output_dir=<path>

samples:
  sample1:
    bam: "/path/to/sample1.bam"
    bed: "/path/to/panel.bed"
    tissues: ["fibroblasts", "wholeblood"]   # GTEx tissue(s) to compare against
    sample_type: "fibroblasts"
    # outdir: "/path/to/sample1_output"      # optional, default is {output_dir}/samples/sample1/output
    # alias: "PT01"                          # optional, used in the _alias outputs (see below)
```

Samples with the same `bed` and `sample_type` are analyzed as a group.

Aliases: if any sample in a group or panel has an `alias`, the cohort-level outputs (steps 8-10) that show sample
IDs also get an `_alias` copy (e.g. `merged_all_hits_simplified_alias.tsv`) with the IDs swapped for aliases.
Samples without an alias keep their real ID. Outputs that don't show sample IDs don't get an alias copy.

## Usage

Dry run:
```bash
conda activate envs/conda_env
snakemake -n --config run=/path/to/run_config.yaml
```

On SLURM:
```bash
snakemake --profile profile/ --config run=/path/to/run_config.yaml
```

Settings can also be changed on the command line, as long as the run config doesn't set them:
```bash
snakemake --profile profile/ --config run=/path/to/run_config.yaml merge_results=False
snakemake --profile profile/ --config run=/path/to/run_config.yaml mei_analysis=True
```

## Output

Everything goes under `output_dir`. `{cohort_id}` is `cohort_all` or one of the cohorts defined under `cohorts:`.

```
{output_dir}/
  samples/{sample}/output/        each sample's results (variant_calling, phased_reads, phasing_vs_wgs,
                                  ase_analysis, junction_analysis, qc, gene_quantification, phenotype,
                                  mei_analysis)
  samples/{sample}/logs/
  gtex_beta_distributions/        GTEx fits, shared by samples of the same tissue
  {cohort_id}/{bed_id}/
    output/
      default/, with_ss_IR/       final results for the panel ('default' leaves out the in-house
                                  5ss_IR/3ss_IR calls):
        merged_all_hits.tsv       every panel gene x sample, with hit calls and coverage
        hits_upset_density.pdf
        final_reports/            per-sample PDF report and HTML review page
      cohort_qc/                  QC across the whole panel (on-target rate, read lengths, coverage,
                                  full-length ratio, sample type check, expression box plots, WGS concordance)
      sample_types/{sample_type}/
        output/                   results for the group: merged_variant_calling, merged_ase_analysis,
                                  merged_junction_analysis, merged_hits, cohort_junction_analysis,
                                  cohort_transcript_analysis, gene_quantification, merged_mei_analysis
        logs/
    logs/
```

Each output folder has a `logs/` folder next to it.