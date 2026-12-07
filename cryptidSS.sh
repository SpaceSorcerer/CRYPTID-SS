#!/bin/bash

# Get path to the scripts 
SCRIPT_DIR=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )

# add help arguments 
show_help() {
    echo "Usage: $(basename "$0") [OPTIONS]"
    echo ""
    echo "Options:"
    echo "  -h, --help               Show this help message and exit"
    echo "  --sample STR             Sample name"
    echo "  --input_fastq PATH       Path to the input FASTQ file"
    echo "  --threads INT            Number of computing threads to use"
    echo "  --star_index PATH        Path to STAR genome index directory"
    echo "  --gtf PATH               Path to the genome annotation GTF file"
    echo "  --genome PATH            Path to the reference genome FASTA file"
    echo "  --phylop_file PATH       Path to the PhyloP conservation score file"
    echo "  --maxent_dir PATH        Directory containing MaxEntScan scripts"
    echo "  --maxent_models PATH     Directory containing MaxEntScan models"
    echo "  --maxent_mex25 PATH      Path to MaxEntScan mex25 matrix"
    echo "  --repeats PATH           Path to repeats genomic interval file"
    echo "  --variants PATH          Path to input variants VCF file"
    echo ""
    exit 0
}

# check if arguments empty
if [[ $# -eq 0 ]]; then
    show_help
fi

# Parsing arguments 
while [[ $# -gt 0 ]]; do
    case "$1" in
        -h|--help)
            show_help
            ;;
        -*sample)
            sample="$2"
            shift 2
            ;;
        -*input_fastq)
            input_fastq="$2"
            shift 2
            ;;
        -*threads)
            threads="$2"
            shift 2
            ;;
        -*star_index)
            star_index="$2"
            shift 2
            ;;
        -*gtf)
            gtf="$2"
            shift 2
            ;;
        -*genome)
            genome="$2"
            shift 2
            ;;
        -*phylop_file)
            phylop_file="$2"
            shift 2
            ;;
        -*maxent_dir)
            maxent_dir="$2"
            shift 2
            ;;
        -*maxent_models)
            maxent_models="$2"
            shift 2
            ;;
        -*maxent_mex25)
            maxent_mex25="$2"
            shift 2
            ;;
        -*repeats)
            repeats="$2"
            shift 2
            ;;
        -*variants)
            variants="$2"
            shift 2
            ;;
        -*supp_juncs)
            supp_juncs="$2"
            shift 2
            ;;
        -*supp_exons)
            supp_exons="$2"
            shift 2
            ;;
        -*skip_star)
            skip_star="1"
            shift 1
            ;;
        *)
            echo "Error: Unknown option '$1'"
            echo "Use --help to see available options."
            exit 1
            ;;
    esac
done

# verifying arguments input 
missing_arg=0

# List of all mandatory variables that MUST be passed and populated
mandatory_vars=(
    "sample" "input_fastq" "threads" "star_index" "gtf" 
    "genome" "phylop_file" "maxent_dir" "maxent_models" 
    "maxent_mex25" "repeats" "variants"
)

# Phase 1: Strict Presence & Emptiness Verification
for var in "${mandatory_vars[@]}"; do
    # Check if the variable is completely empty, unset, or captured another flag
    if [[ -z "${!var}" || "${!var}" == -* ]]; then
        echo "ERROR: Mandatory parameter '--$var' is missing or unassigned!"
        missing_arg=1
    fi
done

if [[ $missing_arg -eq 1 ]]; then
    echo ""
    echo "Pipeline execution aborted: Incomplete argument profile."
    echo "Run '$(basename "$0") --help' to verify parameter names."
    exit 1
fi

for file_var in "$input_fastq" "$gtf" "$genome" "$phylop_file" "$variants" "$repeats"; do
    if [[ ! -f "$file_var" ]]; then
        echo "ERROR: Data file not found -> $file_var"
        missing_arg=1
    fi
done

for dir_var in "$star_index" "$maxent_dir" "$maxent_models"; do
    if [[ ! -d "$dir_var" ]]; then
        echo "ERROR: Analytics directory not found -> $dir_var"
        missing_arg=1
    fi
done

if [[ $missing_arg -eq 1 ]]; then
    echo ""
    echo "Pipeline execution aborted: Invalid filesystem paths."
    exit 1
fi
echo "All variables mapped and paths verified"
#
####################################################################################
    echo "name: $sample";
    echo "Input: $input_fastq";
    echo "thread_no: $threads";
    echo "star_index: $star_index";
    echo "gtf: $gtf";
    echo "genome: $genome";
    echo "phyloP: $phylop_file";
    echo "maxent_directory: $maxent_dir";
    echo "maxent_models: $maxent_models";
    echo "maxent_mex25: $maxent_mex25";
    echo "repeats: $repeats";
    echo "variants: $variants";

   
sample_name=$sample
input_file=$input_fastq
threads=$threads

if [[ "${skip_star:-0}" != "1" ]]; then
    echo "modifying fastq file"
    ### modify the fastq files to concatenate two parts of the read names
    zcat "${input_file}" | sed '1~4s/ /_/' > "${sample_name}_mod.fastq"
    echo "file modified"
    echo "zipping file"
    pigz -f -p "${threads}" "${sample_name}_mod.fastq"
    echo "zipping done"

    ### mapping
    echo "mapping"
    file1="${sample_name}_mod.fastq.gz"
    mkdir -p star_output
    cd star_output
    STAR --runThreadN "${threads}" --genomeDir "${star_index}" --readFilesIn "../${file1}" --readFilesCommand zcat --outFileNamePrefix "${sample_name}_" --outSAMtype BAM SortedByCoordinate --outSAMstrandField None --outSAMattributes All --outSJfilterOverhangMin 40 12 12 12 --outSJfilterCountUniqueMin 1 1 1 1 --alignIntronMin 100 --alignIntronMax 250000 --limitOutSJcollapsed 2000000 --outSJfilterDistToOtherSJmin 20 0 10 10 --alignSJstitchMismatchNmax 2 2 2 2

    ### filter the bam file to get uniquely mapped junction-supporting reads (tag-name-aware, STAR-version safe)
    if command -v module >/dev/null 2>&1; then
        module add samtools/1.9 || true
    fi
    samtools view -H "${sample_name}_Aligned.sortedByCoord.out.bam" > "${sample_name}_unique.sam"
    samtools view "${sample_name}_Aligned.sortedByCoord.out.bam" | awk '{
        has_nh1=0; is_nojunc=0;
        for(i=12;i<=NF;i++){
            if($i=="NH:i:1") has_nh1=1;
            if($i=="jM:B:c,-1") is_nojunc=1;
        }
        if(has_nh1 && !is_nojunc) print $0;
    }' >> "${sample_name}_unique.sam"
    samtools sort -@ "${threads}" "${sample_name}_unique.sam" | samtools view -b > "${sample_name}_unique.bam"
    samtools index "${sample_name}_unique.bam"
    rm -f "${sample_name}_unique.sam"
else
    cd star_output
fi

work_dir=$(pwd)
### run splicejunxchx on files
echo "running splicejunxchx"
mkdir -p "${work_dir}/splicejunxchx"
cd "${work_dir}/splicejunxchx"
filepath="${work_dir}/splicejunxchx"
h="${sample_name}_SJ.out.tab"

for x in $(seq 0 "$((threads-1))")
do
    mkdir -p "${filepath}/jnc_df_${x}"
    cp -r "${maxent_models}" "${filepath}/jnc_df_${x}/"
    cp -r "${maxent_mex25}" "${filepath}/jnc_df_${x}/"
done
cd "${filepath}"
supp_args=()
if [[ -n "${supp_juncs:-}" && -n "${supp_exons:-}" ]]; then
    supp_args=(-supp "${supp_juncs}" "${supp_exons}")
fi
splicejunxchx "${gtf}" "../${h}" "./${sample_name}_splicejnxchx.csv" "${supp_args[@]}" -seqs "${genome}" -phyloP "${phylop_file}" 20 -maxEnt -maxent_dir "${maxent_dir}" -threads "${threads}"

echo "running strand correction"
bam="${work_dir}/${sample_name}_unique.bam"
splicejunxchx_csv="${work_dir}/splicejunxchx/${sample_name}_splicejnxchx.csv"
out_path="${work_dir}"
cd "${work_dir}"
python3 "${SCRIPT_DIR}/cryptidSS_strandAssign.py" "${sample_name}" "${bam}" "${splicejunxchx_csv}" "${out_path}"

### filter the splice sites and assign strand values
echo "filtering splice sites"
raw_file="${work_dir}/${sample_name}_splicejunchx_strand_assign.csv"
out_path=$(dirname "$work_dir")
final="${sample_name}_splice_junctions.csv"
python3 "${SCRIPT_DIR}/cryptidSS_filterSites.py" "${raw_file}" "${repeats}" "${variants}" "${out_path}" "${final}"































