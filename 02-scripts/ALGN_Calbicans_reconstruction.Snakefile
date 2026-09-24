################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Align the short-read data against the reference genomes
# Step: Reconstruct the C. albicans genome
#
# Dependent on:
#   - PREP_run_nfcore_eager_aDNA_samples.Snakefile
#   - PREP_run_nfcore_eager_enrichmentSamples.Snakefile
#
# Alex Hübner
################################################################################

import os

import numpy as np
import pandas as pd

os.environ["OPENBLAS_NUM_THREADS"] = '1'
os.environ["OMP_NUM_THREADS"] = '1'

#### SAMPLES ###################################################################
samples = ['BIT001'] # , 'GDC004', 'MTM002', 'WAL001', 'Zape2']
seq_data = {
    'BIT001': ['BIT001', # non-enriched
               'BIT001.A0101.CB1.1',
               'BIT001.A0101.CB1.2',
               'BIT001.A0101.CB1.3'],
    'GDC004': ['GDC004', # non-enriched
               'GDC004.A0101.CB1.1'],
    'MTM002': ['MTM002', # non-enriched
               'MTM002.A0101.CB1.1'],
    'WAL001': ['WAL001', # non-enriched
               'WAL001.A0101.CB1.1'],
    'ZSM102': ['Zape2'], # non-enriched
}
genomes = {
    'CalbicansSC5314': 'http://www.candidagenome.org/download/sequence/C_albicans_SC5314/Assembly22/current/C_albicans_SC5314_A22_current_chromosomes.fasta.gz',
}
################################################################################

wildcard_constraints:
    sample = "[A-Z]+[0-9]+"

rule all:
    input:
        "05-results/ALGN_CalbicansSC5314_alignment_nReads.tsv",
        "05-results/ALGN_CalbicansSC5314_alignment_breadth_depth.tsv",
        "05-results/ALGN_CalbicansSC5314_alignment_callable_sites.tsv"

#### Prepare the reference genome ##############################################

rule download_genome:
    output:
        "tmp/genome_alignment/raw_genomes/CalbicansSC5314.fasta.gz"
    message: "Download genome: C. albicans SC5314"
    resources:
        mem_mb = 2000
    params:
        url = lambda wildcards: genomes['CalbicansSC5314']
    threads: 1
    shell:
        "wget -O {output} {params.url}"

rule downsample_diploid:
    input:
        "tmp/genome_alignment/raw_genomes/CalbicansSC5314.fasta.gz"
    output:
        pipe("tmp/genome_alignment/raw_genomes/CalbicansSC5314.haploid.fasta")
    message: "Downsample diploid genomes to haploid ones: C. albicans SC5314"
    container: "https://depot.galaxyproject.org/singularity/bioawk%3A1.0--he4a0461_9"
    group: "prepare_refgenome"
    resources:
        mem_mb = 2000
    threads: 1
    shell:
        """
        bioawk -c fastx '{{
            if (substr($name, 9, 1) != "B") {{
                print ">" $name "\\n" $seq
            }}
        }}' {input} > {output}
        """

rule bgzip_genome:
    input:
        "tmp/genome_alignment/raw_genomes/CalbicansSC5314.haploid.fasta"
    output:
        "03-data/genome_alignment_refgenomes/CalbicansSC5314.fasta.gz"
    message: "Bgzip compress the genome: C. albicans SC5314"
    container: "docker://quay.io/biocontainers/bcftools:1.18--h8b25389_0"
    group: "prepare_refgenome"
    resources:
        mem_mb = 2000
    threads: 1
    shell:
        "bgzip -c {input} > {output}"

rule samtools_faidx:
    input:
        "03-data/genome_alignment_refgenomes/CalbicansSC5314.fasta.gz"
    output:
        "03-data/genome_alignment_refgenomes/CalbicansSC5314.fasta.gz.fai"
    message: "Create FastA index: C. albicans SC5314"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    group: "prepare_refgenome"
    resources:
        mem_mb = 2000
    threads: 1
    shell:
        "samtools faidx {input}"

rule bwa_build:
    input:
        fasta = "03-data/genome_alignment_refgenomes/CalbicansSC5314.fasta.gz",
        fai = "03-data/genome_alignment_refgenomes/CalbicansSC5314.fasta.gz.fai"
    output:
        "03-data/genome_alignment_refgenomes/CalbicansSC5314.amb"
    message: "Build index for genome with BWA: C. albicans SC5314"
    container: "docker://quay.io/biocontainers/bwa:0.7.17--he4a0461_11"
    resources:
        mem_mb = 8000
    params:
        prefix = "03-data/genome_alignment_refgenomes/CalbicansSC5314"
    threads: 1
    shell:
        """
        bwa index -p {params.prefix} {input.fa}
        """

################################################################################

#### Concatenate the sequencing data ###########################################

rule concat_fastqs:
    output:
        "tmp/genome_alignment/fastqs/{sample}.fastq.gz"
    message: "Concat all FastQ files into a single one: {wildcards.sample}"
    resources:
        mem_mb = 2000
    params:
        fastqs = lambda wildcards: " ".join([f"03-data/eager_fastqs/{s}.fastq.gz" for s in seq_data[wildcards.sample]])
    threads: 1
    shell:
        "cat {params.fastqs} > {output}"

################################################################################

#### Align the sequencing data #################################################

rule bwa_aln:
    input:
        bwa = "03-data/genome_alignment_refgenomes/CalbicansSC5314.amb",
        fastq = "tmp/genome_alignment/fastqs/{sample}.fastq.gz"
    output:
        temp("tmp/genome_alignment/bwa/{sample}.sai")
    message: "Align sequences against the C. albicans SC5314 genome using BWA: {wildcards.sample}"
    container: "docker://quay.io/biocontainers/bwa:0.7.17--he4a0461_11"
    group: "bwa"
    resources:
        mem_mb = 4000
    params:
        index = "03-data/genome_alignment_refgenomes/CalbicansSC5314"
    threads: 16
    shell:
        """
        bwa aln -n 0.01 -k 2 -l 1024 -o 2 \
            -t {threads} {params.index} {input.fastq} > {output}
        """

rule bwa_samse:
    input:
        bwa = "03-data/genome_alignment_refgenomes/CalbicansSC5314.amb",
        fastq = "tmp/genome_alignment/fastqs/{sample}.fastq.gz",
        sai = "tmp/genome_alignment/bwa/{sample}.sai"
    output:
        pipe("tmp/genome_alignment/bwa/{sample}.sam")
    message: "Create SAM file using BWA: {wildcards.sample}"
    container: "docker://quay.io/biocontainers/bwa:0.7.17--he4a0461_11"
    group: "bwa"
    resources:
        mem_mb = 4000
    params:
        index = "03-data/genome_alignment_refgenomes/CalbicansSC5314"
    threads: 6
    shell:
        """
        bwa samse {params.index} {input.sai} {input.fastq} > {output}
        """

rule bwa_samtools_view:
    input:
        "tmp/genome_alignment/bwa/{sample}.sam"
    output:
        temp("tmp/genome_alignment/bwa/{sample}.bam")
    message: "Convert SAM to BAM: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3a1.18--h50ea8bc_1"
    group: "bwa"
    resources:
        mem_mb = 2000
    shell:
        "samtools view -Su -F 4 {input} > {output}"

rule bwa_samtools_fixmate:
    input:
        "tmp/genome_alignment/bwa/{sample}.bam"
    output:
        pipe("tmp/genome_alignment/bwa/{sample}.fixmate.bam")
    message: "Fix mate information: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3a1.18--h50ea8bc_1"
    group: "bwa_markdup"
    resources:
        mem_mb = 2000
    shell:
        "samtools fixmate -m -u {input} {output}"

rule bwa_samtools_sort:
    input:
        "tmp/genome_alignment/bwa/{sample}.fixmate.bam"
    output:
        pipe("tmp/genome_alignment/bwa/{sample}.sorted.bam")
    message: "Sort BAM file: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3a1.18--h50ea8bc_1"
    group: "bwa_markdup"
    resources:
        mem_mb = 4000
    params:
        prefix = "/tmp/{sample}"
    shell:
        "samtools sort -u -t {params.prefix} -o {output} {input}"

rule bwa_samtools_markdup:
    input:
        "tmp/genome_alignment/bwa/{sample}.sorted.bam"
    output:
        "04-analysis/genome_alignment/bwa/{sample}.markdup.bam"
    message: "Flag duplicated reads: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3a1.18--h50ea8bc_1"
    group: "bwa_markdup"
    resources:
        mem_mb = 2000
    shell:
        "samtools markdup -s -s {input} {output}"

rule bwa_samtools_index:
    input:
        "04-analysis/genome_alignment/bwa/{sample}.markdup.bam"
    output:
        "04-analysis/genome_alignment/bwa/{sample}.markdup.bam.bai"
    message: "Index bam file: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3a1.18--h50ea8bc_1"
    group: "bwa_markdup"
    resources:
        mem_mb = 2000
    shell:
        "samtools index {input}"

rule samtools_flagstat:
    input:
        "04-analysis/genome_alignment/bwa/{sample}.markdup.bam"
    output:
        "04-analysis/genome_alignment/bwa/{sample}.flagstat"
    message: "Summarise basic alignment statistics: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 2000
    threads: 1
    shell:
        """
        samtools flagstat {input} > {output}
        """

rule summary_flagstat:
    input:
        expand("04-analysis/genome_alignment/bwa/{sample}.flagstat", sample=samples)
    output:
        "05-results/ALGN_CalbicansSC5314_alignment_nReads.tsv"
    message: "Summarise the flagstat results across all samples"
    resources:
        mem_mb = 4000
    threads: 1
    run:
        def parse_flagstat(fn):
            sample, sfx = os.path.basename(fn).split(".")
            with open(fn, "rt") as infile:
                for i, line in enumerate(infile):
                    if i == 0:
                        total = int(line.split()[0])
                    elif i == 4:
                        duplicates = int(line.split()[0])
                    elif i > 4:
                        break
            return (sample, total, duplicates)

        results = pd.DataFrame([parse_flagstat(fn) for fn in input])
        results.columns = ['sample', 'alignedReads', 'duplicatesReads']
        results['uniqueReads'] = results['alignedReads'] - results['duplicatesReads']
        results['duplicationRate'] = results['alignedReads'] / results['uniqueReads']

        results.to_csv(output[0], sep="\t", index=False, float_format="%.3f")

################################################################################

#### Evaluate the completeness of the reconstructed genomes ####################

rule drop_duplicates:
    input:
        "04-analysis/genome_alignment/bwa/{sample}.markdup.bam"
    output:
        temp("tmp/genome_alignment/{sample}.dedup.bam")
    message: "Remove duplicate reads from BAM file: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 4000
    threads: 1
    shell:
        "samtools view -uh -F 1024 -o {output} {input}"

rule samtools_depth:
    input:
        "tmp/genome_alignment/{sample}.dedup.bam"
    output:
        "04-analysis/genome_alignment/bwa/{sample}.depth.tsv.gz"
    message: "Determine the depth along the genome: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 4000
    threads: 1
    shell:
        """
        samtools depth \
            -a -q 30 -Q 20 {input} | \
        gzip > {output}
        """

rule average_depth:
    input:
        "04-analysis/genome_alignment/bwa/{sample}.depth.tsv.gz"
    output:
        "04-analysis/genome_alignment/bwa/{sample}.depth_summary.tsv"
    message: "Summarise the sequencing depth distribution: {wildcards.sample}"
    resources:
        mem_mb = 8000
    threads: 1
    run:
        depth = pd.read_csv(input[0], sep="\t",
                            header=None,
                            names=['chr', 'pos', 'depth'])

        def breadth(d):
            return (d > 0).sum() / d.shape[0]

        # Summary per chr
        summary = depth.groupby(['chr'], as_index=False)['depth'].agg([
            breadth,
            "mean",
            "median",
        ])
        summary = summary.astype({'median': 'int64'})
        summary.to_csv(output[0], sep="\t", index=False,
                       float_format="%.2f")


rule summarise_depth:
    input:
        expand("04-analysis/genome_alignment/bwa/{sample}.depth_summary.tsv", sample=samples)
    output:
        "05-results/ALGN_CalbicansSC5314_alignment_breadth_depth.tsv"
    message: "Summarise the breadth and depth statistics per chromosome"
    resources:
        mem_mb = 4000
    threads: 1
    run:
        summaries = []
        for fn in input:
            sample = os.path.basename(fn).replace(".depth_summary.tsv", "")
            summary = (pd.read_csv(fn, sep="\t")
                       .assign(sample=sample))
            summaries.append(summary)
        (pd.concat(summaries)
         .iloc[:, [4] + list(range(4))]
         .to_csv(output[0], sep="\t", index=False, float_format="%.2f"))

rule callable_sites:
    input:
        expand("04-analysis/genome_alignment/bwa/{sample}.depth.tsv.gz", sample=samples)
    output:
        "05-results/ALGN_CalbicansSC5314_alignment_callable_sites.tsv"
    message: "Determine the number of sites with at least one allele observed"
    resources:
        mem_mb = 4000
    threads: 1
    run:
        def callable_sites(d):
            return (d > 0).sum()

        results = []
        for fn in input:
            sample = os.path.basename(fn).replace(".depth.tsv.gz", "")
            depth = (pd.read_csv(fn, sep="\t",
                                 header=None,
                                 names=['chr', 'pos', 'depth'])
                     .assign(sample=sample)
                     .groupby(['sample'], as_index=False)['depth']
                     .agg(callable_sites)
            )
            results.append(depth)

        (pd.concat(results)
         .rename({'depth': 'n_callable_sites'}, axis=1)
         .sort_values('sample')
         .to_csv(output[0], sep="\t", index=False)
         )



################################################################################
