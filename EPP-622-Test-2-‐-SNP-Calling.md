Welcome to the EPP622-Test2 wiki!

EPP 622 Test 2 – SNP Calling

Project Overview

This project uses a short-read SNP-calling pipeline to identify engineered SNPs in the Test 2 sequencing dataset.

Workflow

1. Project setup and data organization
2. Pre-trimming FastQC and MultiQC
3. Read trimming with fastp
4. Post-trimming FastQC and MultiQC
5. Read alignment with bwa-mem2
6. Alignment assessment with samtools
7. SNP calling with bcftools
8. SNP filtering
9. SNP evaluation
10. Results and interpretation

## 1. Project Setup

### Data

The Test 2 dataset contains paired-end sequencing reads for four samples: A, B, C, and D.

### Working Directory

Commands used to create the Test 2 working directory:

    cd /lustre/isaac24/proj/UTK0505/jsomani
    mkdir test2
    cd test2
    mkdir raw_data analyses