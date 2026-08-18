################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Data preparation
# Step: Download all Candida representativate genomes from NCBI RefSeq
#
# Dependent on:
#
# Alex Hübner
################################################################################

import os

import pandas as pd

if not os.path.isdir("snakemake_tmp"):
    os.makedirs("snakemake_tmp")

#### Auxilliary functions ######################################################

def return_genome_fnas(wildcards):
    flist = pd.read_csv(checkpoints.extract_fungal_species.get(**wildcards).output[0],
                        sep="\t")
    return [f"03-data/refgenomes/refseq/{genome}.fna.gz" for genome in flist['assembly_accession']]

def return_genome_url(wildcards):
    flist = pd.read_csv(checkpoints.extract_fungal_species.get(**wildcards).output[0],
                        sep="\t", index_col=['assembly_accession'])
    url = flist.at[wildcards.genome, 'ftp_path']
    return f"{url}/{os.path.basename(url)}_genomic.fna.gz"

################################################################################

rule all:
    input:
        lambda wildcards: return_genome_fnas(wildcards)

rule download_refseq_genomelist:
    output:
        "03-data/refgenomes/refseq/assembly_summary_refseq.txt.gz"
    message: "Download list of RefSeq genomes from NCBI"
    resources:
        mem = 4,
        cores = 1
    params: 
        url = "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/assembly_summary_refseq.txt",
        prefix = "03-data/refgenomes/refseq/assembly_summary_refseq.txt"
    threads: 1
    shell:
        """
        wget -O {params.prefix} {params.url} && gzip {params.prefix}
        """

checkpoint extract_fungal_species:
    input:
        "03-data/refgenomes/refseq/assembly_summary_refseq.txt.gz"
    output:
        "01-resources/refgenomes_genus_Candida.tsv"
    message: "Extract the fungal species from RefSeq table"
    run:
        (pd.read_csv(input[0],
                     sep="\t", skiprows=1,
                     usecols=['# assembly_accession', 'organism_name', 'ftp_path'])
         .query('organism_name.str.contains("Candida ")')
         .rename({'# assembly_accession': 'assembly_accession'}, axis=1)
         .to_csv(output[0], sep="\t", index=False)
        )

rule download_genome:
    input:
        "03-data/refgenomes/refseq/fungal_genomes.txt"
    output:
        "03-data/refgenomes/refseq/{genome}.fna.gz"
    message: "Download genome: {wildcards.genome}"
    params:
        url = lambda wildcards: return_genome_url(wildcards)
    shell:
        "wget -O {output} {params.url}"

################################################################################
