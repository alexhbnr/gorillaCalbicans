################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Align the short-read data against the reference genomes
# Step: Authenticate the presence of ancient C. albicans DNA in BIT001 and Zape2
#
# Dependent on:
#   - ALGN_Calbicans_reconstruction.Snakefile
#
# Alex Hübner
################################################################################

import json
import os

import pandas as pd

os.environ["OPENBLAS_NUM_THREADS"] = '1'
os.environ["OMP_NUM_THREADS"] = '1'

#### SAMPLES ###################################################################
samples = ['BIT001', 'Zape2']
################################################################################

rule all:
    input:
        "05-results/ALGN_Calbicans_authentication_readlength.tsv",
        "05-results/ALGN_Calbicans_authentication_misincorporations.tsv",
        "05-results/ALGN_Calbicans_authentication_edit_distances.tsv"

#### Infer the read length histogram for the aligned sequences #################

rule sort_by_name:
    output:
        temp("tmp/calbicans_authenticate_aDNA/readlength/{sample}.nsorted.bam")
    message: "Sort the non-duplicated reads by name: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 4000
    params:
        bam = "04-analysis/CalbicansSC5314_alignment/{sample}_CalbicansSC5314.sorted.calmd.markdup.bam"
    threads: 1
    shell:
        """
        samtools view -uh -F 1024 {params.bam} | \
        samtools sort -nu -o {output} -
        """

rule fixmate:
    input:
        "tmp/calbicans_authenticate_aDNA/readlength/{sample}.nsorted.bam"
    output:
        temp("tmp/calbicans_authenticate_aDNA/readlength/{sample}.fixmate.bam")
    message: "Fix the mate information: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 8000
    threads: 1
    shell:
        """
        samtools fixmate -mcu {input} {output}
        """

rule convert_to_fastq:
    input:
        "tmp/calbicans_authenticate_aDNA/readlength/{sample}.fixmate.bam"
    output:
        R1 = temp("tmp/calbicans_authenticate_aDNA/readlength/{sample}_1.fastq.gz"),
        R2 = temp("tmp/calbicans_authenticate_aDNA/readlength/{sample}_2.fastq.gz"),
        R0 = temp("tmp/calbicans_authenticate_aDNA/readlength/{sample}_0.fastq.gz"),
        RS = temp("tmp/calbicans_authenticate_aDNA/readlength/{sample}_s.fastq.gz")
    message: "Convert non-duplicated reads to FastQ: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 4000
    threads: 1
    shell:
        """
        samtools view -uh -F 1024 {input} | \
        samtools fastq -1 {output.R1} \
                       -2 {output.R2} \
                       -0 {output.R0} \
                       -s {output.RS} -
        """

rule fastp_merge_overlap:
    input:
        R1 = "tmp/calbicans_authenticate_aDNA/readlength/{sample}_1.fastq.gz",
        R2 = "tmp/calbicans_authenticate_aDNA/readlength/{sample}_2.fastq.gz"
    output:
        "04-analysis/CalbicansSC5314_alignment/readlength/{sample}.fastp.json"
    message: "Infer the read length histogram after overlapping merged reads: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/fastp%3A1.0.1--heae3180_0"
    resources:
        mem_mb = 8000
    threads: 1
    shell:
        """
        fastp --in1 {input.R1} \
              --in2 {input.R2} \
              --stdout --merge -A -G -Q -L --json {output} --html /dev/null > /dev/null
        """

rule extract_histogram:
    input:
        expand("04-analysis/CalbicansSC5314_alignment/readlength/{sample}.fastp.json", sample=samples)
    output:
        "05-results/ALGN_Calbicans_authentication_readlength.tsv"
    message: "Extract the histograms from the Fastp JSON output"
    resources:
        mem_mb = 4000
    params:
        dir = "04-analysis/CalbicansSC5314_alignment/readlength"
    threads: 1
    run:
        histograms = []
        unknowns = []

        for s in ['BIT001', 'Zape2']:
            with open(f"{params.dir}/{s}.fastp.json", "rt") as jsonfile:
                fastp_results = json.load(jsonfile)
                histograms.append(fastp_results['insert_size']['histogram'])
                unknowns.append(fastp_results['insert_size']['unknown'])

        hist_df = pd.DataFrame(histograms)
        hist_df.index = ['BIT001', 'Zape2']
        hist_df = hist_df.loc[:, hist_df.transpose().sum(axis=1) > 0].copy()
        hist_df[271] = unknowns

        hist_df.transpose().to_csv(output[0], sep="\t", index_label = "readlength_bp")

################################################################################

#### Edit distance #############################################################

rule calculate_edit_distance:
    output:
        "04-analysis/CalbicansSC5314_alignment/edit_distance/{sample}.edit_distance.tsv"
    message: "Calculate the edit distances for all reads: {wildcards.sample}"
    conda: "ENVS_pysam.yaml"
    resources:
        mem_mb = 4000
    params:
        bam = "04-analysis/CalbicansSC5314_alignment/{sample}_CalbicansSC5314.sorted.calmd.markdup.bam"
    threads: 1
    script:
        "pyscripts/ALGN_Calbicans_authentication-calculate_edit_distance.py"

rule summarise_edit_distance:
    input:
        expand("04-analysis/CalbicansSC5314_alignment/edit_distance/{sample}.edit_distance.tsv", sample=samples)
    output:
        "05-results/ALGN_Calbicans_authentication_edit_distances.tsv"
    message: "Summarise the edit distance distribution"
    resources:
        mem_mb = 4000
    run:
        ed_dists = []
        for fn in input:
            res = pd.read_csv(fn, sep="\t")
            sample = res.iloc[0,0]
            res = res.drop('sample', axis=1)
            res.columns = ['edit_distance', sample]
            ed_dists.append(res)

        (ed_dists[0].merge(ed_dists[1], how="left", on="edit_distance")
         .to_csv(output[0], sep="\t", index=False)
        )

################################################################################

#### Estimate the amount of aDNA damage ########################################

rule remove_duplicated_reads:
    output:
        temp("tmp/calbicans_authenticate_aDNA/damage/{sample}.dedup.bam")
    message: "Discard duplicated reads: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 4000
    params:
        bam = "04-analysis/CalbicansSC5314_alignment/{sample}_CalbicansSC5314.sorted.calmd.markdup.bam"
    threads: 1
    shell:
        "samtools view -uh -F 1024 -q 20 {params.bam} > {output}"

rule index_dedup_bam:
    input:
        "tmp/calbicans_authenticate_aDNA/damage/{sample}.dedup.bam"
    output:
        temp("tmp/calbicans_authenticate_aDNA/damage/{sample}.dedup.bam.bai")
    message: "Index BAM file after duplicate removal: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 4000
    threads: 1
    shell:
        "samtools index {input}"

rule damageprofiler:
    input:
        bam = "tmp/calbicans_authenticate_aDNA/damage/{sample}.dedup.bam",
        bai = "tmp/calbicans_authenticate_aDNA/damage/{sample}.dedup.bam.bai"
    output:
        "04-analysis/CalbicansSC5314_alignment/damage/{sample}/editDistance.txt"
    message: "Perform ancient DNA damage and read length analysis: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/damageprofiler%3A1.1--hdfd78af_2"
    resources:
        mem_mb = 72000
    params:
        dir = "04-analysis/CalbicansSC5314_alignment/damage/{sample}",
        fa = "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb.fasta"
    threads: 4
    shell:
        """
        damageprofiler -Xmx48g -i {input.bam} \
            -o {params.dir} \
            -r {params.fa}
        """

rule summary_misincorporations:
    # input:
    #     expand("04-analysis/CalbicansSC5314_alignment/damage/{sample}/editDistance.txt", sample=samples)
    output:
        "05-results/ALGN_Calbicans_authentication_misincorporations.tsv"
    message: "Summarise the amount of DNA damage across all samples"
    resources:
        mem_mb = 4000
    params:
        dir = "04-analysis/CalbicansSC5314_alignment/damage"
    run:
        misincorps = []
        input = [f"04-analysis/CalbicansSC5314_alignment/damage/{sample}/editDistance.txt" for sample in samples]
        for fn in input:
            sample = os.path.basename(os.path.dirname(fn))
            misincorp_5p = pd.read_csv(f"04-analysis/CalbicansSC5314_alignment/damage/{sample}/5p_freq_misincorporations.txt",
                                       sep="\t", skiprows=3)
            misincorp_5p['sample'] = sample
            misincorp_5p['end'] = "5p"
            misincorps.append(misincorp_5p.iloc[:, [15, 16] + list(range(15))])
            misincorp_3p = pd.read_csv(f"04-analysis/CalbicansSC5314_alignment/damage/{sample}/3p_freq_misincorporations.txt",
                                       sep="\t", skiprows=3)
            misincorp_3p['sample'] = sample
            misincorp_3p['end'] = "3p"
            misincorps.append(misincorp_3p.iloc[:, [15, 16] + list(range(15))])

        misincorps_df = (
            pd.concat(misincorps)
            .rename({'Pos': 'pos'}, axis=1)
            .sort_values(['sample', 'end', 'pos'])
            )
        misincorps_df.to_csv(output[0], sep="\t", index=False)

################################################################################
