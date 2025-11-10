# Genome-wide Association Studies on Simulated Bacterial Genomes

Bachelor's Thesis by Basile Rommes (October 2016)
Supervisor: Professor Dr. Tobias Marschall
Saarland University, Center for Bioinformatics

## Overview

This project benchmarks genome-wide association studies (GWAS) for identifying relevant SNPs in bacterial genomes, with a focus on *Staphylococcus aureus* and antibiotic resistance phenotypes.

## Key Components

### Genome Simulation
- Uses **ALF (Artificial Life Framework)** to simulate bacterial genome evolution from a *S. aureus* root genome
- Generates populations of descendant genomes with realistic evolutionary processes:
  - Point mutations (CPAM model for coding sequences, TN93 for non-coding)
  - Gene duplication/loss
  - Horizontal gene transfer
  - Insertions/deletions

### Phenotype Assignment
- User-defined binary phenotypes based on specific SNPs
- Allows verification of GWAS results against known genotype-phenotype relationships
- Enables testing of different parameter configurations

### Association Analysis
- Implements **FaST-LMM** (Factored Spectrally Transformed Linear Mixed Models)
- Corrects for population structure, a critical consideration for bacterial GWAS
- Handles both bi-allelic and multi-allelic SNPs
- Linear runtime and memory scaling with cohort size

## Pipeline Structure

The analysis pipeline consists of five main steps:

1. **fasta2darwin**: Convert FASTA genome to Darwin database format
2. **alfsim**: Simulate evolved genomes using ALF
3. **concatDNA**: Concatenate gene alignments into full genome MSAs
4. **findSNPs_assignPheno**: Identify SNPs and assign phenotypes
5. **FaSTLMM**: Perform genome-wide association analysis

## Key Findings

- Successfully identified user-defined phenotype-associated SNPs in cohorts of 100-500 individuals
- FaST-LMM consistently ranked true positive SNPs with high significance (p < 10⁻⁶⁰)
- Larger cohorts (>600) presented challenges due to gap accumulation in MSAs
- Bacterial genomes showed higher SNP diversity than human genomes (tri- and quadra-allelic SNPs common)

## Technical Details

### Bacterial vs. Human GWAS Challenges

- **Higher linkage disequilibrium** in bacteria due to asexual reproduction
- **Greater genome variability** between strains (as low as 65% similarity)
- **Multi-allelic SNPs** more common due to higher mutation rates
- **Pan-genome structure** with core and accessory genes

### S. aureus Specifics

- 2.3 million bp root genome
- SNP density: 1.66 × 10³ per site in core genome region
- Relevant for studying antibiotic resistance mechanisms (MRSA)

## Technologies Used

- **ALF** (genome simulation)
- **Python 2.7** (pipeline scripts)
- **FaST-LMM** (association analysis)
- **PLINK** (file format conversion)
- **AliView** (MSA visualization)

## Usage

```bash
python2 pipeline.py all <in_subfolder> <out_subfolder>
```

See Chapter 3 of the thesis for detailed pipeline documentation.

## Performance

ALF simulation runtimes scale linearly with cohort size:
- 100 individuals: ~4 hours
- 500 individuals: ~24 hours
- 900 individuals: ~2.5 days

FaST-LMM analysis completes in seconds due to optimized linear scaling.

## Applications

This tool enables:
- Benchmarking GWAS methods on bacterial genomes
- Testing parameter sensitivity for association studies
- Validating SNP detection algorithms
- Understanding optimal cohort sizes for bacterial GWAS
- Studying antibiotic resistance genetics

## References

Full thesis available in [thesis.pdf](thesis.pdf)

Key citations:
- Lippert et al. (2011) - FaST-LMM algorithm
- Dalquen et al. (2012) - ALF simulation framework
- Read & Massey (2014) - Bacterial GWAS review
