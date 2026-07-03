#!/bin/bash

# Get path to the scripts 
SCRIPT_DIR=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )

while getopts "N:I:T:S:A:G:P:M:X:Y:R:V:" flag
    do
             case "${flag}" in
             		N) sample=${OPTARG};;
                    I) input_fastq=${OPTARG};;
                    T) threads=${OPTARG};;
                    S) star_index=${OPTARG};;
                    A) gtf=${OPTARG};;
                    G) genome=${OPTARG};;
                    P) phylop_file=${OPTARG};;
                    M) maxent_dir=${OPTARG};;
                    X) maxent_models=${OPTARG};;
                    Y) maxent_mex25=${OPTARG};;
                    R) repeats=${OPTARG};;
                    V) variants=${OPTARG};;
                    
             esac
    done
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
cd /pi/athma.pai-umw/analyses/eraj/pipeline_cryptic
raw_file=${work_dir}/${sample_name}_splicejunchx_strand_assign.csv
out_path=${work_dir}
final=splice_junctions.csv
python3 ${SCRIPT_DIR}/cryptidSS_filterSites.py ${raw_file} ${repeats} ${variants} ${out_path} ${final}































