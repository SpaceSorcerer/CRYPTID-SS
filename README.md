# CRYPTID-SS
# Overview
CRYPTID-SS (CRYPTic IDentification of Splice Sites) is a pipeline which detects and annotates splice junctions from high-throughput RNA sequencing datasets using FASTQ files as input by following these steps:
- Modifies FASTQ files for downstream analysis
- Map reads with STAR
- Identify gene-centric and genomic context-associated properties associated with each splice junction
- Assign strand information for non-canonical and unannotated splice junctions
- Filter splice junctions due to potential technical artifacts

# Prerequisites
- STAR 2.7.0e
- Bedtools 2.28.0
- Pysam 0.20.0
- Pyranges 0.1.2
- splicejunxchx (PyPi)

# Installation
Download cryptidSS_main.sh, cryptidSS_filterSites.py and cryptidSS_strandAssign.py in same directory
Download and install the prerequisite packages

# Usage 
```
cryptidSS_main.sh -N sample -I input_fastq -T threads -S star_index -A gtf -G genome -P phylop_file -M maxent_dir -X maxent_models -Y maxent_mex25 -R repeats -V variants

Arguments:
-N _sample name assigned to output file_
-I *path to input fastq*
-T *number of available threads*
-S *path to star index*
-A *path to annotation gtf file*
-G *path to the genome fasta file*
-P *path phyloP conservation file (.bw)*
-M *path to directory containing maxent files*
-X *path to maxent models file*
-Y *path to maxent_mex25 file*
-R *path to repeat regions file*
-V *path to genomic variants file*
```

