# CRYPTID-SS
# Overview
CRYPTID-SS (CRYPTic IDentification of Splice Sites) is a python pipeline to detect and annotate cryptic splice junctions from high-throughput RNA sequencing datasets, using raw FASTQ files as input. Specifically, the workflow follows these steps:
- modifies reads in FASTQ files for downstream analysis
- map reads with STAR
- identify gene-specific and genomic features associated with each splice junction
- assign strand for non-canonical and unannotated splice junctions
- filter splice junctions for potential technical artifacts in the data

# Prerequisites (versions used for development)
- STAR (v2.7.0e)
- bedtools (v2.28.0)
- pysam (v0.20.0)
- pyranges (v0.1.2)
- splicejunxchx (PyPi)

# Installation
Download and install the prerequisite packages
Download cryptidSS_main.sh, cryptidSS_filterSites.py and cryptidSS_strandAssign.py to the same directory

# Usage 
```
cryptidSS_main.sh -N sample -I input_fastq -T threads -S star_index -A gtf -G genome -P phylop_file -M maxent_dir -X maxent_models -Y maxent_mex25 -R repeats -V variants

Arguments:
-N sample name assigned to output file
-I path to input fastq
-T number of available threads
-S path to star index
-A path to annotation gtf file
-G path to the genome fasta file
-P path phyloP conservation file (.bw)
-M path to directory containing maxent files
-X path to maxent models file
-Y path to maxent_mex25 file
-R path to repeat regions file
-V path to genomic variants file

```

