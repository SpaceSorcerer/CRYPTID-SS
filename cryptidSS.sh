#!/bin/bash

# Get path to the scripts 
SCRIPT_DIR=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )

# add help arguments 
show_help() {
    echo "Usage: $(basename "$0") [OPTIONS]"
    echo ""
    echo "Options (Can be passed in ANY order):"
    echo "  -h, --help               Show this help message and exit"
    echo "  --sample STR             Sample name/ID"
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
echo "All variables mapped and paths verified. Commencing tool initialization..."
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

echo "modifying fastq file"
### modify the fastq files to concatenate two parts of the read names 
zcat ${input_file} | sed '1~4s/ /_/' > ${sample_name}_mod.fastq
echo "file modified"
echo "zipping file"
pigz -p ${threads} ${sample_name}_mod.fastq
echo "zipping done"

### mapping 
echo "mapping"
file1=${sample_name}_mod.fastq.gz
mkdir star_output
cd star_output
STAR --runThreadN ${threads} --genomeDir ${star_index} --readFilesIn ../${file1} --readFilesCommand zcat --outFileNamePrefix ${sample_name}_ --outSAMtype BAM SortedByCoordinate --outSAMstrandField None --outSAMattributes All --outSJfilterOverhangMin 40 12 12 12 --outSJfilterCountUniqueMin 1 1 1 1 --alignIntronMin 100 --alignIntronMax 250000 --limitOutSJcollapsed 2000000 --outSJfilterDistToOtherSJmin 20 0 10 10 --alignSJstitchMismatchNmax 2 2 2 2

### filter the bam file to get uniquely mapped reads 
module add samtools/1.9
samtools view -H ${sample_name}_Aligned.sortedByCoord.out.bam > ${sample_name}_unique.sam
samtools view ${sample_name}_Aligned.sortedByCoord.out.bam | awk '$18 != "jM:B:c,-1" && $12 == "NH:i:1" {print $0}' >> ${sample_name}_unique.sam
samtools sort ${sample_name}_unique.sam | samtools view -b > ${sample_name}_unique.bam
samtools index ${sample_name}_unique.bam
rm ${sample_name}_unique.sam 

work_dir=$(pwd)
### run splicejunchx on files 
echo "running splicejunxchx"


mkdir ${work_dir}/${star_output}/splicejunxchx
cd ${work_dir}/${star_output}/splicejunxchx
filepath=${work_dir}/${star_output}/splicejunxchx
h=${sample}_SJ.out.tab
#h=test200_SJ.out.tab
cons_file1=/pi/athma.pai-umw/analyses/eraj/K562_IDU_4SU/K562_4SU_rep1/trimmed_adapter_only_fastq/pear/subsample/strand_mod/star_align_hg38/splicejunxchx/jnc_df_26/all_spl_junc_Homo_sapiens.GRCh38.95.csv
cons_file2=/pi/athma.pai-umw/analyses/eraj/K562_IDU_4SU/K562_4SU_rep1/trimmed_adapter_only_fastq/pear/subsample/strand_mod/star_align_hg38/splicejunxchx/jnc_df_26/cons_exons_Homo_sapiens.GRCh38.95.csv
for x in $(seq 0 "$((threads-1))")
do
echo $x
cd ${filepath}
mkdir jnc_df_${x}
cd jnc_df_${x}
cp -r ${maxent_models} .
cp -r ${maxent_mex25} .
done
cd ${filepath}
splicejunxchx ${gtf} ../${h} ./${sample_name}_splicejnxchx.csv -seqs ${genome} -phyloP ${phylop_file} 20 -supp ${cons_file1} ${cons_file2} -maxEnt -maxent_dir ${maxent_dir} -threads ${threads}

echo "running strand correction"
sample=test
bam=${work_dir}/${star_output}/${sample_name}_unique.bam
splicejunxchx=${work_dir}/${star_output}/splicejunxchx/${sample_name}_splicejnxchx.csv
out_path=${work_dir}/
cd ${work_dir}/
python3 ${SCRIPT_DIR}/cryptidSS_strandAssign.py "${sample}" "${bam}" "${splicejunxchx}" "${out_path}"



### filter the splice sites and assign strand values 
echo "filtering splice sites"
#cd ${work_dir}
raw_file=${work_dir}/${sample_name}_splicejunchx_strand_assign.csv
out_path=$(dirname "$work_dir")
#out_path=${work_dir}
final=splice_junctions.csv
python3 ${SCRIPT_DIR}/cryptidSS_filterSites.py "${raw_file}" "${repeats}" "${variants}" "${out_path}" "${final}"































