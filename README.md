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
-N <em>sample name assigned to output file<em>
-I) <em>path to input fastq<em>
-T) <em>number of available threads<em>
-S) <em>path to star index<em>
-A) <em>path to annotation gtf file<em>
-G) <em>path to the genome fasta file<em>
-P) <em>path phyloP conservation file (.bw)<em>
-M) <em>path to directory containing maxent files<em>
-X) <em>path to maxent models file<em>
-Y) <em>path to maxent_mex25 file<em>
-R) <em>path to repeat regions file<em>
-V) <em>path to genomic variants file<em>
```

