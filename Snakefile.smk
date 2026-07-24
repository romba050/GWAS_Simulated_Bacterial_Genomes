"""
Snakemake workflow for GWAS simulation pipeline
Reproduces the steps originally executed via pipeline/pipeline.py

This workflow implements the 5-step GWAS simulation pipeline:
1. FASTA to Darwin DB (fasta2darwin)
2. Genome simulation (alfsim)
3. Sequence concatenation (concatDNA.py)
4. SNP identification and phenotype assignment (findSNPs_assignPheno.py)
5. Association analysis (FaST-LMM via single_snp_at.py)
"""

configfile: "config.yaml"

# Sample size wildcard: N100, N250, N500, etc.
NSAMPLES = config.get("sample_sizes", ["100", "250", "500", "600", "700", "750", "800", "900", "1000", "2000"])

# Target rule: generate all association analysis results
rule all:
    input:
        expand("output/output_N{n}/results.ods", n=NSAMPLES),
        expand("output/output_N{n}/manhattan_plot.png", n=NSAMPLES)


# Step 1: Convert FASTA to Darwin database format
rule fasta2darwin_genome:
    input:
        fa="pipeline/input/input_N{n}/s_aureus_EnsemblBacteria.fa"
    output:
        db="output/output_N{n}/s_aureus_EnsemblBacteria.db"
    params:
        outdir="output/output_N{n}"
    conda:
        "envs/alf.yaml"
    shell:
        """
        mkdir -p {params.outdir}
        cp {input.fa} {params.outdir}/
        fasta2darwin {params.outdir}/s_aureus_EnsemblBacteria.fa -d > {output.db}
        """


# Step 2: Simulate genomes using ALF
rule alfsim:
    input:
        drw="pipeline/input/input_N{n}/s_aureus_EnsemblBacteria.drw",
        db="output/output_N{n}/s_aureus_EnsemblBacteria.db"
    output:
        sim="output/output_N{n}/s_aureus_EnsemblBacteria/s_aureus_EnsemblBacteria",
        msa="output/output_N{n}/s_aureus_EnsemblBacteria/MSA/MSA_all_dna.phy"
    params:
        outdir="output/output_N{n}"
    conda:
        "envs/alf.yaml"
    shell:
        """
        cp {input.drw} {params.outdir}/
        cd {params.outdir} && alfsim s_aureus_EnsemblBacteria.drw
        """


# Step 3: Concatenate sequences from multi-block phylip alignment
rule concatDNA:
    input:
        msa="output/output_N{n}/s_aureus_EnsemblBacteria/MSA/MSA_all_dna.phy"
    output:
        iids="output/output_N{n}/concatDNA/IIDS_and_sequences",
        phy="output/output_N{n}/concatDNA/concatDNA.phy"
    params:
        outdir="output/output_N{n}/concatDNA"
    conda:
        "envs/python2.yaml"
    shell:
        """
        python2 pipeline/concatDNA.py {input.msa} {params.outdir}
        """


# Step 4: Find SNPs and assign phenotypes
rule findSNPs_assignPheno:
    input:
        iids="output/output_N{n}/concatDNA/IIDS_and_sequences",
        dictionary="pipeline/input/input_N{n}/dictionary.txt"
    output:
        ped="output/output_N{n}/pheno_assigned/SNPs.ped",
        map="output/output_N{n}/pheno_assigned/SNPs.map",
        pheno="output/output_N{n}/pheno_assigned/pheno.txt",
        bed="output/output_N{n}/pheno_assigned/SNPs.bed",
        bim="output/output_N{n}/pheno_assigned/SNPs.bim",
        fam="output/output_N{n}/pheno_assigned/SNPs.fam",
        info="output/output_N{n}/pheno_assigned/info.txt"
    params:
        indir="output/output_N{n}/concatDNA",
        outdir="output/output_N{n}/pheno_assigned"
    conda:
        "envs/python2_gwas.yaml"
    shell:
        """
        phenotype_dict=$(cat {input.dictionary})
        python2 pipeline/findSNPs_assignPheno.py {params.indir} {params.outdir} "$phenotype_dict"
        """


# Step 5: Run FaST-LMM association analysis
rule fastlmm:
    input:
        bed="output/output_N{n}/pheno_assigned/SNPs.bed",
        bim="output/output_N{n}/pheno_assigned/SNPs.bim",
        fam="output/output_N{n}/pheno_assigned/SNPs.fam",
        pheno="output/output_N{n}/pheno_assigned/pheno.txt"
    output:
        results="output/output_N{n}/results.ods",
        manhattan="output/output_N{n}/manhattan_plot.png",
        top10="output/output_N{n}/results_top10.txt"
    params:
        outdir="output/output_N{n}"
    conda:
        "envs/python2_gwas.yaml"
    shell:
        """
        python2 pipeline/single_snp_at.py {params.outdir}
        """
