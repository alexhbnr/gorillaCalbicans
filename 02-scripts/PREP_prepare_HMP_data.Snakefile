################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Prepare Human Microbiome Project data for screening
# Step: Download HMP data, which has paired data for stool, saliva, and plaque
#       from the same individual
#
# In order to get an idea in which tissues Candida albicans can be detected, I
# will download the Human Microbiome Project sequencing data from individuals
# that have samples from stools, saliva, and plaque.
#
# Alex Hübner
################################################################################

import gzip
import os

import pandas as pd

#### Samples ###################################################################
hmp_samples = (pd.read_csv("01-resources/hmp_pairedSamples.tsv", sep="\t")
    .rename({'MRN (Subject ID)': 'subject_id',
             'Sequence Read Archive ID': 'sra_id'}, axis=1)
)
# Rename tissue for better filenames
hmp_samples.loc[hmp_samples['tissue'] == "Stool", 'tissue'] = 'stool'
hmp_samples.loc[hmp_samples['tissue'] == "Supragingival plaque", 'tissue'] = 'plaque'
hmp_samples.loc[hmp_samples['tissue'] == "Tongue dorsum", 'tissue'] = 'tongue'
# Generate sample dict
sample_ids = {}
for s in hmp_samples.itertuples():
    if s.tissue == "stool":
        sample_ids[f"{s.subject_id}-{s.tissue}"] = s.sra_id
################################################################################

#### Auxilliary functions ######################################################

def get_runs(wildcards):
    urls = pd.read_csv(checkpoints.extract_sra_urls.get(**wildcards).output[0], sep="\t")
    return " ".join(urls['run'].tolist())

################################################################################

rule all:
    input:
        expand("03-data/HMP_pairedSamples/{sample}_{i}.fastq.gz", sample=sample_ids, i=[1,2]),
        "05-results/PREP_pairedHMPdata_nReads.tsv"


#### Download SRA data of selected individuals #################################
# I will query the NCBI SRA database for the SRS ids of the select samples and
# download the Illumina sequencing data from NCBI SRA.

wildcard_constraints:
    sample = "[0-9]+-[a-z]+"

localrules: search_for_SRR_id, extract_sra_urls

rule search_for_SRR_id:
    # Uses a Python script that implements the look-up of SRA data from
    # http://bioinfo.umassmed.edu/bootstrappers/guides/main/python_get_sra_run_ids.html
    output:
        info = temp("tmp/fastqdump/{sample}_info.tab.txt"),
        urls = temp("tmp/fastqdump/{sample}_urls.tab.txt")
    message: "Extract SRR ids of Illumina sequencing runs of sample {wildcards.sample}"
    conda: "ENVS_Python_v2.7.yaml"
    params:
        srs = lambda wildcards: sample_ids[wildcards.sample],
        outprefix = "tmp/fastqdump/{sample}"
    shell:
        """
        python getSraRunsFromAccIds.py \
            --identifiers {params.srs} \
            --outStub {params.outprefix}
        """

checkpoint extract_sra_urls:
    input:
        info = "tmp/fastqdump/{sample}_info.tab.txt",
        urls = "tmp/fastqdump/{sample}_urls.tab.txt"
    output: "03-data/HMP_pairedSamples/{sample}.sra_urls.txt"
    message: "Extract SRA urls from Illumina sequencing run for sample: {wildcards.sample}"
    run:
        # Select Illumina runs
        info = pd.read_csv(input.info, sep="\t", usecols=[6, 11, 12], index_col=[2])
        illumina_runs = info.loc[info['Platform'] == "ILLUMINA"]
        # Retrieve URLs and merge with info
        urls = pd.read_csv(input.urls, sep="\t", index_col=[1])
        illumina_runs.join(urls).to_csv(output[0], sep="\t", index_label="run")

rule download_sra:
    input:
        "03-data/HMP_pairedSamples/{sample}.sra_urls.txt"
    output:
        temp("03-data/HMP_pairedSamples/{sample}.fastqdump.gz")
    message:
        "Download sequencing data from HMP for sample: {wildcards.sample}"
    container: "docker://quay.io/biocontainers/sra-tools:3.4.1--h4304569_1"
    resources:
        download = 1
    params:
        runs = lambda wildcards: get_runs(wildcards)
    shell:
        """
        fastq-dump -Z {params.runs} | gzip > {output}
        """

rule discard_lowquality_reads:
    input:
        "03-data/HMP_pairedSamples/{sample}.fastqdump.gz"
    output:
        temp("03-data/HMP_pairedSamples/{sample}.fastq.gz")
    message: "Discard the low-quality reads: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/bioawk%3A1.0--he4a0461_9"
    shell:
        """
        bioawk -c fastx '{{
                if (gsub(/N/,"",$seq) < 20) {{
                    print "@"$name" "$comment;
                    print $seq;
                    print "+"$name" "$comment;
                    print $qual;
                }}
        }}' {input} | \
        gzip > {output}
        """

rule split_reads:
    input:
        "03-data/HMP_pairedSamples/{sample}.fastq.gz"
    output:
        pe1 = "03-data/HMP_pairedSamples/{sample}_1.fastq.gz",
        pe2 = "03-data/HMP_pairedSamples/{sample}_2.fastq.gz"
    message: "Split paired reads in two separate files: {wildcards.sample}"
    run:
        out_pe1 = gzip.open(output.pe1, "wt")
        out_pe2 = gzip.open(output.pe2, "wt")

        seq = ""
        name = ""
        for i, line in enumerate(gzip.open(input[0], "rt")):
            if i % 4 == 0:  # header line
                srr, readname, _ = line.rstrip().split(" ")
                srr = srr[1:].split(".")[0]
                name = f"{readname}_{srr}"
            elif i % 4 == 1:  # sequence
                seq = line.rstrip()
            elif i % 4 == 3:  # quality
                qual = line.rstrip()
                if len(seq) == len(qual):
                    cut = int(len(seq) / 2)
                    out_pe1.write(f"@{name}/1\n{seq[:cut]}\n+\n{qual[:cut]}\n")
                    out_pe2.write(f"@{name}/2\n{seq[cut:]}\n+\n{qual[cut:]}\n")
                seq = ""
                name = ""

        out_pe1.close()
        out_pe2.close()

rule count_reads:
    input:
        "03-data/HMP_pairedSamples/{sample}_1.fastq.gz"
    output:
        temp("03-data/HMP_pairedSamples/{sample}.n")
    message: "Count the number of non-mapped reads: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/bioawk%3A1.0--he4a0461_9"
    shell:
        """
        bioawk -c fastx 'END{{print NR}}' {input} > {output}
        """

rule summarise_count_reads:
    input:
        expand("03-data/HMP_pairedSamples/{sample}.n", sample=sample_ids)
    output:
        "05-results/PREP_pairedHMPdata_nReads.tsv"
    message: "Summarise the number of reads per sample"
    run:
        (pd.DataFrame([(os.path.basename(fn).replace('.n', ''),
                       int(line.rstrip()))
                       for fn in input
                       for line in open(fn, 'rt')],
                     columns=['sample', 'nReads'])
            .sort_values(['sample'])
            .to_csv(output[0], sep='\t', index=False)
        )
