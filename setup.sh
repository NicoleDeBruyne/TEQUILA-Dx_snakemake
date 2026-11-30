#!/usr/bin/env bash
#
# sets up the conda envs and downloads what config.yaml expects under resources/

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RESOURCES_DIR="$SCRIPT_DIR/resources"

mkdir -p "$RESOURCES_DIR"

log()  { echo -e "\n=== $* ==="; }
skip() { echo "  [skip] $1 already exists"; }
error() {
    echo -e "\n  ERROR: $*. See above (or the log file) for details. Moving on to the next step.\n" >&2
}

if command -v mamba >/dev/null 2>&1; then
    CONDA_BIN=mamba
else
    CONDA_BIN=conda
fi
echo "Using '$CONDA_BIN' for this script's own environment creation."

export CONDA_CHANNEL_PRIORITY=flexible

fetch() {
    local url="$1" target="$2"
    if [ -s "$target" ]; then
        skip "$target"
        return
    fi
    echo "  Downloading $target"
    mkdir -p "$(dirname "$target")"
    wget -q --progress=dot:giga -O "$target.partial" "$url"
    mv "$target.partial" "$target"
}
export -f fetch skip

##############################################################################
log "Conda environments"
##############################################################################
# skipped if the envs already exist
CONDA_ENV_LOG="$RESOURCES_DIR/.setup_logs/conda_envs.log"
mkdir -p "$RESOURCES_DIR/.setup_logs"
echo "  Progress: tail -f $CONDA_ENV_LOG"
(
    env_create_or_hint() {
        if ! "$CONDA_BIN" env create "$@"; then
            cat <<'EOF'

  Environment creation failed.
EOF
            return 1
        fi
    }

    CONDA_ENV_DIR="$SCRIPT_DIR/envs/conda_env"
    if [ -x "$CONDA_ENV_DIR/bin/python" ]; then
        skip "$CONDA_ENV_DIR (main env)"
    else
        echo "  Creating the main environment at $CONDA_ENV_DIR from environment.yaml..."
        env_create_or_hint -p "$CONDA_ENV_DIR" -f "$SCRIPT_DIR/environment.yaml"
    fi

    COMPILE_VARIANTS_ENV_DIR="$SCRIPT_DIR/envs/conda_env_compile_variants"
    if [ -x "$COMPILE_VARIANTS_ENV_DIR/bin/snakemake" ]; then
        skip "$COMPILE_VARIANTS_ENV_DIR (compile_variants env)"
    else
        echo "  Creating the compile_variants environment at $COMPILE_VARIANTS_ENV_DIR"
        echo "  from environment_compile_variants.yaml..."
        env_create_or_hint -p "$COMPILE_VARIANTS_ENV_DIR" -f "$SCRIPT_DIR/environment_compile_variants.yaml"
    fi
) > "$CONDA_ENV_LOG" 2>&1 || error "Conda environments step failed (see $CONDA_ENV_LOG)"

##############################################################################
log "Genome (GENCODE release 44)"
##############################################################################
(
    GENOME_FA="$RESOURCES_DIR/gencode_data/GRCh38.primary_assembly.genome.fa"
    if [ -s "$GENOME_FA" ]; then
        skip "$GENOME_FA"
    else
        fetch "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/GRCh38.primary_assembly.genome.fa.gz" \
            "$GENOME_FA.gz"
        echo "  Decompressing..."
        gunzip "$GENOME_FA.gz"
    fi
    if [ ! -s "$GENOME_FA.fai" ]; then
        if command -v samtools >/dev/null 2>&1; then
            echo "  Indexing genome (samtools faidx)..."
            samtools faidx "$GENOME_FA"
        else
            echo "  WARNING: samtools not found on PATH, run 'samtools faidx $GENOME_FA' yourself."
        fi
    fi
) || error "Genome step failed"

##############################################################################
log "Annotation (GENCODE v44 GTF)"
##############################################################################
(
    ANNOTATION_GTF="$RESOURCES_DIR/gencode_data/gencode.v44.primary_assembly.annotation.gtf"
    if [ -s "$ANNOTATION_GTF" ]; then
        skip "$ANNOTATION_GTF"
    else
        fetch "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.primary_assembly.annotation.gtf.gz" \
            "$ANNOTATION_GTF.gz"
        echo "  Decompressing..."
        gunzip "$ANNOTATION_GTF.gz"
    fi
) || error "Annotation step failed"

##############################################################################
log "NanoTS"
##############################################################################
(
    NANOTS_DIR="$RESOURCES_DIR/NanoTS"
    if [ -d "$NANOTS_DIR/.git" ] || [ -d "$NANOTS_DIR/model" ]; then
        skip "$NANOTS_DIR"
    else
        echo "  Cloning NanoTS..."
        git clone https://github.com/Xinglab/NanoTS.git "$NANOTS_DIR" \
            || git clone git@github.com:Xinglab/NanoTS.git "$NANOTS_DIR"
    fi
) || error "NanoTS step failed"

##############################################################################
log "Container images (NanoTS, Clair3-RNA, DeepVariant)"
##############################################################################
# pulled once to local .sif files so jobs don't need internet
CONTAINER_LOG="$RESOURCES_DIR/.setup_logs/containers.log"
echo "  Progress: tail -f $CONTAINER_LOG"
(
    CONTAINER_DIR="$RESOURCES_DIR/containers"
    mkdir -p "$CONTAINER_DIR"
    if command -v apptainer >/dev/null 2>&1; then
        SING=apptainer
    elif command -v singularity >/dev/null 2>&1; then
        SING=singularity
    else
        echo "  ERROR: neither apptainer nor singularity is on PATH, load the module and rerun."
        exit 1
    fi
    echo "  Using '$SING'."
    pull_image() {
        local uri="$1" target="$2"
        if [ -s "$target" ]; then
            skip "$target"
            return
        fi
        echo "  Pulling $uri -> $target"
        rm -f "$target.partial"
        local lib_args=()
        if [[ "$uri" == library://* ]]; then
            if [ -n "${SING_LIBRARY:-}" ]; then
                lib_args=(--library "$SING_LIBRARY")
            elif [ "$SING" = apptainer ]; then
                lib_args=(--library https://library.sylabs.io)
            fi
        fi
        if "$SING" pull ${lib_args[@]+"${lib_args[@]}"} "$target.partial" "$uri"; then
            mv "$target.partial" "$target"
        else
            rm -f "$target.partial"
            echo "  FAILED: $uri. If an earlier run already used this image, copy the cached .sif to $target instead."
            return 1
        fi
    }
    status=0
    pull_image "library://zelinliu/nanots/nanots:1.0.0" "$CONTAINER_DIR/nanots_1.0.0.sif" || status=1
    pull_image "docker://hkubal/clair3-rna:v0.2.2" "$CONTAINER_DIR/clair3-rna_v0.2.2.sif" || status=1
    pull_image "docker://google/deepvariant:1.6.1" "$CONTAINER_DIR/deepvariant_1.6.1.sif" || status=1
    exit $status
) > "$CONTAINER_LOG" 2>&1 || error "Container image step failed (see $CONTAINER_LOG; run setup.sh on a node with internet access)"

##############################################################################
log "longcallR v1.12.0"
##############################################################################
(
    CONDA_ENV_DIR="$SCRIPT_DIR/envs/conda_env"
    LONGCALLR_BIN="$CONDA_ENV_DIR/bin/longcallR"
    if [ -x "$LONGCALLR_BIN" ]; then
        skip "$LONGCALLR_BIN"
    else
        cat <<EOF
  MISSING: $LONGCALLR_BIN

  longcallR should have been installed via bioconda as part of the main conda_env build.
EOF
    fi
) || error "longcallR check failed"

CADD_DIR="$RESOURCES_DIR/CADD-scripts-1.7.1"
CLINVAR_DIR="$RESOURCES_DIR/clinvar_data"
mkdir -p "$RESOURCES_DIR/.setup_logs"

##############################################################################
log "GTEx junction count matrices (v11, filtered per sample_type)"
##############################################################################
GTEX_LOG="$RESOURCES_DIR/.setup_logs/gtex.log"
echo "  Progress: tail -f $GTEX_LOG"
(
declare -A GTEX_TISSUE_MAP=(
    ["brain"]="Brain - Amygdala,Brain - Anterior cingulate cortex (BA24),Brain - Caudate (basal ganglia),Brain - Cerebellar Hemisphere,Brain - Cerebellum,Brain - Cortex,Brain - Frontal Cortex (BA9),Brain - Hippocampus,Brain - Hypothalamus,Brain - Nucleus accumbens (basal ganglia),Brain - Putamen (basal ganglia),Brain - Spinal cord (cervical c-1),Brain - Substantia Nigra"
    ["fibroblasts"]="Cells - Cultured fibroblasts"
    ["wholeblood"]="Whole Blood"
    ["lymphocytes"]="Cells - EBV-transformed lymphocytes"
    ["muscle"]="Muscle - Skeletal"
)

GTEX_DIR="$RESOURCES_DIR/gtex_data"
GTEX_RAW_DIR="$GTEX_DIR/raw"
mkdir -p "$GTEX_RAW_DIR"

JUNCTIONS_GZ="$GTEX_RAW_DIR/GTEx_Analysis_2025-08-22_v11_STARv2.7.11b_junctions.gct.gz"
SAMPLE_ATTRIBUTES="$GTEX_RAW_DIR/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt"

fetch "https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/GTEx_Analysis_2025-08-22_v11_STARv2.7.11b_junctions.gct.gz" "$JUNCTIONS_GZ"
fetch "https://storage.googleapis.com/adult-gtex/annotations/v11/metadata-files/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt" "$SAMPLE_ATTRIBUTES"

# sample IDs per tissue
COMBINED_MAP="$GTEX_RAW_DIR/combined_sample_tissue_map.txt"
: > "$COMBINED_MAP"
tissues_to_filter=()
for tissue in "${!GTEX_TISSUE_MAP[@]}"; do
    smtsd_list="${GTEX_TISSUE_MAP[$tissue]}"
    outfile="$GTEX_DIR/gtex_${tissue}_jxn_counts.txt"

    if [ -s "$outfile" ]; then
        skip "$outfile"
        continue
    fi

    echo "  Identifying $tissue sample IDs (SMTSD: $smtsd_list)..."
    sampids_file="$GTEX_RAW_DIR/${tissue}_SAMPIDs.txt"
    : > "$sampids_file"
    echo "$smtsd_list" | tr ',' '\n' | while read -r smtsd; do
        awk -F'\t' -v smtsd="$smtsd" '
            NR==1 {
                for (i=1; i<=NF; i++) {
                    if ($i == "SAMPID")  sampid_col  = i
                    if ($i == "SMTSD")   smtsd_col   = i
                    if ($i == "SMAFRZE") smafrze_col = i
                }
                if (!sampid_col || !smtsd_col || !smafrze_col) {
                    print "ERROR: could not find SAMPID/SMTSD/SMAFRZE columns in sample attributes header" > "/dev/stderr"
                    exit 1
                }
                next
            }
            $smtsd_col == smtsd && $smafrze_col == "RNASEQ" { print $sampid_col }
        ' "$SAMPLE_ATTRIBUTES"
    done | sort -u > "$sampids_file"

    n_samples=$(wc -l < "$sampids_file")
    if [ "$n_samples" -eq 0 ]; then
        echo "  WARNING: no samples found for $tissue (SMTSD: $smtsd_list), skipping." >&2
        continue
    fi
    echo "  Found $n_samples samples for $tissue."

    awk -v t="$tissue" '{print $0 "\t" t}' "$sampids_file" >> "$COMBINED_MAP"
    tissues_to_filter+=("$tissue")
done

if [ "${#tissues_to_filter[@]}" -eq 0 ]; then
    echo "  all tissue matrices already there, nothing to filter."
else
    echo "  Filtering junction count matrix for ${#tissues_to_filter[@]} tissue(s) in a single pass: ${tissues_to_filter[*]}..."

    # each tissue's columns go to their own temp file
    zcat "$JUNCTIONS_GZ" | tail -n +3 | awk -F'\t' -v OFS='\t' -v idx_name='Name' -v outdir="$GTEX_RAW_DIR" '
        NR==FNR { tissue_of[$1] = $2; next }
        FNR==1 {
            idx_col = 0
            ntissues = 0
            for (i = 1; i <= NF; i++) {
                if ($i == idx_name) idx_col = i
                if ($i in tissue_of) {
                    t = tissue_of[$i]
                    if (!(t in tfile)) {
                        ntissues++
                        tissue_list[ntissues] = t
                        tfile[t] = outdir "/gtex_" t "_jxn_counts.txt.tmp"
                    }
                    n[t]++
                    cols[t, n[t]] = i
                }
            }
            if (!idx_col) {
                print "ERROR: index column \"" idx_name "\" not found in junctions file header" > "/dev/stderr"
                exit 1
            }
            for (k = 1; k <= ntissues; k++) {
                t = tissue_list[k]
                line = $idx_col
                for (j = 1; j <= n[t]; j++) line = line OFS $(cols[t, j])
                print line > tfile[t]
            }
            next
        }
        {
            for (k = 1; k <= ntissues; k++) {
                t = tissue_list[k]
                line = $idx_col
                for (j = 1; j <= n[t]; j++) line = line OFS $(cols[t, j])
                print line > tfile[t]
            }
        }
    ' "$COMBINED_MAP" -

    for tissue in "${tissues_to_filter[@]}"; do
        outfile="$GTEX_DIR/gtex_${tissue}_jxn_counts.txt"
        tmpfile="$GTEX_RAW_DIR/gtex_${tissue}_jxn_counts.txt.tmp"

        # the GTEx matrix has some duplicate rows for whatever reason, drop them
        num_dup_rows=$(sort "$tmpfile" | uniq -d | wc -l)
        if [ "$num_dup_rows" -gt 0 ]; then
            echo "  Removing $num_dup_rows duplicate rows from $tissue junction count matrix..."
            head -n 1 "$tmpfile" > "$outfile"
            tail -n +2 "$tmpfile" | sort -u >> "$outfile"
        else
            mv "$tmpfile" "$outfile"
        fi
        num_dup_idx=$(awk -F'\t' 'NR>1{print $1}' "$outfile" | sort | uniq -d | wc -l)
        if [ "$num_dup_idx" -gt 0 ]; then
            echo "  WARNING: $tissue still has $num_dup_idx duplicate junction IDs after dedup." >&2
        fi
        rm -f "$tmpfile"
    done
fi
echo "  Done. Raw downloads are kept in $GTEX_RAW_DIR in case you add a sample_type to"
echo "  GTEX_TISSUE_MAP later. You can delete them if you need the space."
) > "$GTEX_LOG" 2>&1 || error "GTEx step failed (see $GTEX_LOG)"

##############################################################################
log "gnomAD"
##############################################################################
# gnomAD v4.1 genomes + chrM from v3.1, ~600G. to use the remote files instead, set SKIP_GNOMAD=y
# and point gnomad_base / gnomad_mito_vcf at their https:// URLs in config.yaml
GNOMAD_LOG="$RESOURCES_DIR/.setup_logs/gnomad.log"
echo "  Progress: tail -f $GNOMAD_LOG"
GNOMAD_CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 \
               chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)
GNOMAD_DIR="$RESOURCES_DIR/gnomad_data"
GNOMAD_PARALLEL="${GNOMAD_PARALLEL:-6}"

(
    if [ "${SKIP_GNOMAD:-n}" = "y" ]; then
        echo "  SKIP_GNOMAD=y, skipping. Remember to point gnomad_base/"
        echo "  gnomad_mito_vcf back at their https:// values in config.yaml."
    else
        echo "  Downloading gnomAD v4.1 (${#GNOMAD_CHROMS[@]} autosome/X/Y VCFs) + chrM"
        echo "  (v3.1), $GNOMAD_PARALLEL files at a time..."
        {
            for chrom in "${GNOMAD_CHROMS[@]}"; do
                fname="gnomad.genomes.v4.1.sites.${chrom}.vcf.bgz"
                printf '%s\t%s\n' "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/$fname" "$GNOMAD_DIR/$fname"
                printf '%s\t%s\n' "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/$fname.tbi" "$GNOMAD_DIR/$fname.tbi"
            done
            printf '%s\t%s\n' "https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1/vcf/genomes/gnomad.genomes.v3.1.sites.chrM.vcf.bgz" "$GNOMAD_DIR/gnomad.genomes.v3.1.sites.chrM.vcf.bgz"
            printf '%s\t%s\n' "https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1/vcf/genomes/gnomad.genomes.v3.1.sites.chrM.vcf.bgz.tbi" "$GNOMAD_DIR/gnomad.genomes.v3.1.sites.chrM.vcf.bgz.tbi"
        } | xargs -P "$GNOMAD_PARALLEL" -n 2 bash -c 'fetch "$1" "$2"' _
        echo "  gnomAD done."
    fi
) > "$GNOMAD_LOG" 2>&1 || error "gnomAD step failed (see $GNOMAD_LOG)"

##############################################################################
log "ClinVar"
##############################################################################
# GRCh38 VCF, ~200MB. SKIP_CLINVAR=y skips it (then set clinvar_vcf to the https:// URL in config.yaml)
CLINVAR_LOG="$RESOURCES_DIR/.setup_logs/clinvar.log"
echo "  Progress: tail -f $CLINVAR_LOG"
(
    if [ "${SKIP_CLINVAR:-n}" = "y" ]; then
        echo "  SKIP_CLINVAR=y, skipping. Remember to point clinvar_vcf back"
        echo "  at its https:// value in config.yaml."
    else
        echo "  Downloading ClinVar..."
        fetch "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz" \
            "$CLINVAR_DIR/clinvar.vcf.gz"
        fetch "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi" \
            "$CLINVAR_DIR/clinvar.vcf.gz.tbi"
        echo "  ClinVar done."
    fi
) > "$CLINVAR_LOG" 2>&1 || error "ClinVar step failed (see $CLINVAR_LOG)"

##############################################################################
log "CADD-scripts v1.7.1"
##############################################################################
# CADD.sh -m needs snakemake >= 8.25.2 on PATH (our main env has 7.x)
COMPILE_VARIANTS_ENV_DIR="$SCRIPT_DIR/envs/conda_env_compile_variants"
CADD_SNAKEMAKE_SHIM_DIR="$RESOURCES_DIR/.cadd_snakemake_shim"
mkdir -p "$CADD_SNAKEMAKE_SHIM_DIR"
ln -sf "$COMPILE_VARIANTS_ENV_DIR/bin/snakemake" "$CADD_SNAKEMAKE_SHIM_DIR/snakemake"
CADD_LOG="$RESOURCES_DIR/.setup_logs/cadd_install.log"
echo "  Progress: tail -f $CADD_LOG"

RUN_CADD_TEST=y
if [ -t 0 ] && [ -t 1 ]; then
    echo ""
    echo "  Optionally run CADD on its test VCF. This builds all of CADD's conda envs and checks"
    echo "  that scoring works, but it's slow the first time (several envs, several GB each)."
    read -r -p "  Run the CADD test-scoring pass now? [Y/n] " _cadd_test_answer
    case "$_cadd_test_answer" in
        [nN]*) RUN_CADD_TEST=n ;;
        *)     RUN_CADD_TEST=y ;;
    esac
    if [ "$RUN_CADD_TEST" = n ]; then
        echo "  Skipping. The envs will get built the first time a sample runs CADD instead"
        echo "  (slower, and several samples at once can trip over each other)."
    fi
fi

(
    export PATH="$CADD_SNAKEMAKE_SHIM_DIR:$PATH"

    export CONDA_CHANNEL_PRIORITY=flexible

    count_complete_cadd_envs() {
        n=0
        for envdir in "$CADD_DIR"/envs/conda/*/; do
            [ -d "$envdir" ] || continue
            h="${envdir%/}"
            [ -f "${h}.yaml" ] && [ -f "${h}.env_setup_done" ] && n=$((n + 1))
        done
        echo "$n"
    }
    dir_nonempty() { [ -d "$1" ] && [ -n "$(ls -A "$1" 2>/dev/null)" ]; }

    if [ ! -f "$CADD_DIR/CADD.sh" ]; then
        echo "  Cloning CADD-scripts v1.7.1..."
        git clone --branch v1.7.1 --depth 1 https://github.com/kircherlab/CADD-scripts.git "$CADD_DIR"
    else
        skip "$CADD_DIR/CADD.sh (repo already cloned)"
    fi

    # CADD's regulatory-sequence env pins an old TensorFlow that breaks with newer protobuf, so pin protobuf
    REGSEQ_YML="$CADD_DIR/envs/regulatorySequence.yml"
    if [ ! -f "$REGSEQ_YML" ]; then
        echo "  WARNING: couldn't find $REGSEQ_YML, so protobuf isn't pinned. If annotate_regseq"
        echo "  fails with a protobuf error later, pin protobuf<3.20 in that yaml and rebuild the env."
    elif grep -q "protobuf" "$REGSEQ_YML"; then
        skip "protobuf pin in $REGSEQ_YML (already present)"
    else
        echo "  Pinning protobuf<3.20 in $REGSEQ_YML"
        cp "$REGSEQ_YML" "$REGSEQ_YML.orig"
        if python3 -c "import yaml" 2>/dev/null; then
            python3 - "$REGSEQ_YML" <<'PYEOF'
import sys, yaml
path = sys.argv[1]
with open(path) as f:
    spec = yaml.safe_load(f)
deps = spec.setdefault('dependencies', [])
# add it to the pip: list if there is one, otherwise as a normal dependency
pip_list = None
for d in deps:
    if isinstance(d, dict) and 'pip' in d:
        pip_list = d['pip']
        break
if pip_list is not None:
    pip_list.append('protobuf<3.20')
else:
    deps.append('protobuf<3.20')
with open(path, 'w') as f:
    yaml.safe_dump(spec, f, default_flow_style=False, sort_keys=False)
PYEOF
        else
            echo "  WARNING: no python yaml module, appending as plain text. Check $REGSEQ_YML looks right."
            printf '\n# pinned by setup.sh (TensorFlow/protobuf mismatch)\n  - protobuf<3.20\n' >> "$REGSEQ_YML"
        fi
    fi

    if dir_nonempty "$CADD_DIR/data/annotations/GRCh38_v1.7"; then
        skip "CADD annotations (data/annotations/GRCh38_v1.7 already present)"
        ann_answer=n
    else
        ann_answer=y
    fi

    if dir_nonempty "$CADD_DIR/data/prescored/GRCh38_v1.7/no_anno"; then
        skip "CADD prescored variants (data/prescored/GRCh38_v1.7/no_anno already present)"
        pre_answer=n
    else
        pre_answer=y
    fi

    echo "  Running CADD's installer with these answers:"
    echo "    1. Install conda/mamba environments?"
    echo "    2. Install CADD for GRCh37/hg19?       -> n"
    echo "    3. Install CADD for GRCh38/hg38?       -> y"
    echo "    4. Load annotations?                   -> \$ann_answer (~336GB if needed)"
    echo "    5. Load prescored variants?             -> \$pre_answer (~81GB if needed, makes SNV scoring much faster)"
    echo "    6-8. (only asked if #5 is y) with-anno / without-anno / InDels"
    echo "       prescored -> n / \$pre_answer / \$pre_answer"
    echo "    9. Ready to continue?                   -> y"
    if [ "$pre_answer" = "y" ]; then
        printf 'y\nn\ny\n%s\ny\nn\ny\ny\ny\n' "$ann_answer" | \
            ( cd "$CADD_DIR" && bash install.sh )
    else
        printf 'y\nn\ny\n%s\nn\ny\n' "$ann_answer" | \
            ( cd "$CADD_DIR" && bash install.sh )
    fi
    echo "  CADD-scripts install.sh step done."
    chmod +x "$CADD_DIR/CADD.sh"

    REGSEQ_YML_FOR_MATCH="$REGSEQ_YML"
    [ -f "$REGSEQ_YML.orig" ] && REGSEQ_YML_FOR_MATCH="$REGSEQ_YML.orig"

    BUILT_REGSEQ_YAML=""
    if [ -f "$REGSEQ_YML_FOR_MATCH" ]; then
        for candidate in "$CADD_DIR"/envs/conda/*.yaml; do
            [ -f "$candidate" ] || continue
            if diff -q <(grep -v '^prefix:' "$REGSEQ_YML_FOR_MATCH") <(grep -v '^prefix:' "$candidate") >/dev/null 2>&1; then
                BUILT_REGSEQ_YAML="$candidate"
                break
            fi
        done
    fi
    if [ -n "$BUILT_REGSEQ_YAML" ]; then
        BUILT_REGSEQ_ENV_DIR="${BUILT_REGSEQ_YAML%.yaml}"
        if [ -x "$BUILT_REGSEQ_ENV_DIR/bin/pip" ]; then
            CURRENT_PROTOBUF="$("$BUILT_REGSEQ_ENV_DIR/bin/pip" show protobuf 2>/dev/null | awk '/^Version:/{print $2}')"
            # 3.20 is the first bad release
            case "$CURRENT_PROTOBUF" in
                ""|3.19.*|3.1[0-8].*|3.[0-9].*|2.*)
                    ;;
                *)
                    echo "  Downgrading protobuf ($CURRENT_PROTOBUF -> <3.20) in the already-built"
                    echo "  regulatory-sequence env ($BUILT_REGSEQ_ENV_DIR)."
                    "$BUILT_REGSEQ_ENV_DIR/bin/pip" install "protobuf<3.20" --quiet
                    ;;
            esac
        fi
    fi

    # CADD_wrapper.sh is what cadd_script should point at. it drops the compile_variants env from PATH so its
    # perl doesn't get picked up inside CADD's own conda envs
    CADD_WRAPPER="$CADD_DIR/CADD_wrapper.sh"
    cat > "$CADD_WRAPPER" <<WRAPPER_EOF
#!/bin/bash
# made by setup.sh, rerun setup.sh to regenerate
set -euo pipefail
SHIM_DIR="$CADD_SNAKEMAKE_SHIM_DIR"
STRIP_DIR="$COMPILE_VARIANTS_ENV_DIR/bin"
CLEAN_PATH=""
IFS=':' read -ra _PARTS <<< "\$PATH"
for _p in "\${_PARTS[@]}"; do
    if [ "\$_p" != "\$STRIP_DIR" ]; then
        CLEAN_PATH="\${CLEAN_PATH:+\$CLEAN_PATH:}\$_p"
    fi
done
export PATH="\$SHIM_DIR:\$CLEAN_PATH"
exec "$CADD_DIR/CADD.sh" "\$@"
WRAPPER_EOF
    chmod +x "$CADD_WRAPPER"
    echo "  Generated $CADD_WRAPPER (point config.yaml's cadd_script here, not at CADD.sh)."

    # score CADD's test VCF once so all its envs get built now, not by several samples at the same time later
    if [ "$RUN_CADD_TEST" = "n" ]; then
        echo "  Skipping the test run, envs will get built on first use."
    else
        n_envs="$(count_complete_cadd_envs)"
        echo "  Scoring CADD's test VCF to build its envs ($n_envs/5 done so far). Slow the first time."
        ( cd "$CADD_DIR" && ./CADD_wrapper.sh -m -c 1 -o /tmp/cadd_setup_test_output.tsv.gz -g GRCh38 test/input.vcf.gz )
        rm -f /tmp/cadd_setup_test_output.tsv.gz
        n_envs="$(count_complete_cadd_envs)"
        echo "  CADD test run done, $n_envs/5 envs built."
    fi
) > "$CADD_LOG" 2>&1 || error "CADD-scripts step failed (see $CADD_LOG)"

##############################################################################
log "ANNOVAR (needs a free registration, can't be downloaded automatically)"
##############################################################################
(
    ANNOVAR_DIR="$RESOURCES_DIR/annovar"
    ANNOVAR_REFGENE_TXT="$ANNOVAR_DIR/humandb/hg38_refGene.txt"
    ANNOVAR_REFGENE_MRNA="$ANNOVAR_DIR/humandb/hg38_refGeneMrna.fa"
    if [ -s "$ANNOVAR_REFGENE_TXT" ] && [ -s "$ANNOVAR_REFGENE_MRNA" ]; then
        skip "$ANNOVAR_DIR"
    else
        cat <<EOF
  MISSING: $ANNOVAR_REFGENE_TXT (or $ANNOVAR_REFGENE_MRNA)

  ANNOVAR requires a free academic registration before download:
    1. Register at https://www.openbioinformatics.org/annovar/annovar_download_form.php
    2. Download the annovar.latest.tar.gz link emailed to you
    3. Extract it so that its contents land directly in:
         $ANNOVAR_DIR
       (i.e. $ANNOVAR_DIR/annotate_variation.pl etc., not a nested subfolder)
    4. Download the refGene annotation database this pipeline uses:
         cd $ANNOVAR_DIR
         perl annotate_variation.pl -downdb -webfrom annovar -buildver hg38 refGene humandb/
       This should produce humandb/hg38_refGene.txt and humandb/hg38_refGeneMrna.fa.
EOF
    fi
) || error "ANNOVAR check failed"

##############################################################################
log "SpliceAI precomputed scores (needs a free BaseSpace account, can't be downloaded automatically)"
##############################################################################
(
    SPLICEAI_DIR="$RESOURCES_DIR/spliceai_data"
    SPLICEAI_SNV="$SPLICEAI_DIR/spliceai_scores.masked.snv.hg38.vcf.gz"
    SPLICEAI_INDEL="$SPLICEAI_DIR/spliceai_scores.masked.indel.hg38.vcf.gz"
    if [ -s "$SPLICEAI_SNV" ] && [ -s "$SPLICEAI_SNV.tbi" ] && \
       [ -s "$SPLICEAI_INDEL" ] && [ -s "$SPLICEAI_INDEL.tbi" ]; then
        skip "$SPLICEAI_DIR"
    else
        cat <<EOF
  MISSING: $SPLICEAI_SNV (+.tbi)
           $SPLICEAI_INDEL (+.tbi)

  SpliceAI's precomputed scores are only on Illumina BaseSpace (free account needed).
    1. Create a free BaseSpace account (if you don't already have one):
         https://basespace.illumina.com
    2. Go to the SpliceAI precomputed scores project:
         https://basespace.illumina.com/s/otSPW8hnhaZR
    3. Download the GRCh38, MASKED SNV and INDEL files:
         spliceai_scores.masked.snv.hg38.vcf.gz (+ .tbi)
         spliceai_scores.masked.indel.hg38.vcf.gz (+ .tbi)
    4. Place all four files directly in:
         $SPLICEAI_DIR
       (i.e. $SPLICEAI_SNV etc., not a nested subfolder)

  They're free for academic/non-profit use, otherwise you need a license from Illumina.
EOF
    fi
) || error "SpliceAI precomputed scores check failed"

##############################################################################
log "OMIM (comes with the repo)"
##############################################################################
# just checks OMIM.tsv is there
(
    OMIM_FILE="$RESOURCES_DIR/omim_data/OMIM.tsv"
    if [ -s "$OMIM_FILE" ]; then
        skip "$OMIM_FILE (bundled with this repo)"
    else
        cat <<EOF
  MISSING: $OMIM_FILE

  OMIM.tsv comes with the repo, so something went wrong when it was copied.

  To use a newer OMIM release (needs an institutional license, https://omim.org/downloads),
  replace $OMIM_FILE with a tab-separated file that has at least these columns:
    approved_gene_symbol    Gene symbol
    phenotypes              Associated disease phenotype(s)
    inheritance_patterns    Associated inheritance pattern(s)
    haploinsufficient       TRUE/FALSE, only used for tiering AD/XLD genes (empty = FALSE)
EOF
    fi
) || error "OMIM check failed"

##############################################################################
log "AMALGAM (used by rules/9_merge_results.smk)"
##############################################################################
# AMALGAM (github.com/RNA-ROB/amalgam), in its own env so its pins don't clash with ours
AMALGAM_LOG="$RESOURCES_DIR/.setup_logs/amalgam.log"
(
    AMALGAM_DIR="$RESOURCES_DIR/amalgam"
    if [ -d "$AMALGAM_DIR/.git" ] || [ -d "$AMALGAM_DIR/scripts" ]; then
        skip "$AMALGAM_DIR (repo)"
    else
        echo "  Cloning AMALGAM..."
        git clone https://github.com/RNA-ROB/amalgam.git "$AMALGAM_DIR" \
            || git clone git@github.com:RNA-ROB/amalgam.git "$AMALGAM_DIR"
    fi

    # AMALGAM's conda_requirements.txt doesn't solve with python 3.11, so use our own pins
    AMALGAM_REQ_CUSTOM="$AMALGAM_DIR/conda_requirements_custom.txt"
    cat > "$AMALGAM_REQ_CUSTOM" <<'REQEOF'
biopython>=1.79,<2
cvxpy=1.5.3
gffcompare=0.12.6
htslib=1.21
networkx=2.6.3
numpy=1.24.4
pandas=2.0.3
pysam>=0.22,<0.23
pytabix=0.1
python=3.11.*
samtools=1.21
stringtie=3.0.0
REQEOF

    AMALGAM_ENV_DIR="$AMALGAM_DIR/conda_env"
    if [ -x "$AMALGAM_ENV_DIR/bin/python" ]; then
        skip "$AMALGAM_ENV_DIR (conda env)"
    else
        echo "  Creating AMALGAM's own conda env at $AMALGAM_ENV_DIR"
        echo "  from $AMALGAM_REQ_CUSTOM..."
        "$CONDA_BIN" create --yes --prefix "$AMALGAM_ENV_DIR"
        "$CONDA_BIN" install --yes --prefix "$AMALGAM_ENV_DIR" \
            -c conda-forge -c bioconda --file "$AMALGAM_REQ_CUSTOM"
    fi
) > "$AMALGAM_LOG" 2>&1 || error "AMALGAM step failed (see $AMALGAM_LOG)"

##############################################################################
log "Mobile-element library for step 11 (Dfam consensus sequences)"
##############################################################################
# Alu/L1/SVA/HERV-K consensus sequences from Dfam (needs internet), only used by step 11.
# delete resources/mei_consensus.fa and rerun to refresh it
MEI_LOG="$RESOURCES_DIR/.setup_logs/mei_library.log"
(
    MEI_LIB="$RESOURCES_DIR/mei_consensus.fa"
    if [ -s "$MEI_LIB" ]; then
        skip "$MEI_LIB"
    else
        echo "  Building $MEI_LIB from Dfam"
        "$SCRIPT_DIR/envs/conda_env/bin/python" "$SCRIPT_DIR/scripts/make_mei_library.py" --out "$MEI_LIB"
    fi
) > "$MEI_LOG" 2>&1 || error "MEI library step failed (see $MEI_LOG)"
cat "$MEI_LOG"

##############################################################################
log "Done. Review any MISSING sections above before running the pipeline."
##############################################################################