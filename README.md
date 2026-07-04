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
- bedtools (v2.26.0)
- pysam (v0.20.0)
- pyranges (v0.1.2)
- splicejunxchx (PyPi)

# Installation
(1) Download and install the prerequisite packages (make sure they are available on the system). 

(2) Download cryptidSS.sh, cryptidSS_filterSites.py, and cryptidSS_strandAssign.py into one directory.

# Usage 
```
cryptidSS.sh 
Arguments:
-h, --help               Show this help message and exit
  --sample STR             Sample name
  --input_fastq PATH       Path to the input FASTQ file
  --threads INT            Number of computing threads to use
  --star_index PATH        Path to STAR genome index directory
  --gtf PATH               Path to the genome annotation GTF file
  --genome PATH            Path to the reference genome FASTA file
  --phylop_file PATH       Path to the PhyloP conservation score file
  --maxent_dir PATH        Directory containing MaxEntScan scripts
  --maxent_models PATH     Directory containing MaxEntScan models
  --maxent_mex25 PATH      Path to MaxEntScan mex25 matrix
  --repeats PATH           Path to repeats genomic interval file
  --variants PATH          Path to input variants VCF file
```

