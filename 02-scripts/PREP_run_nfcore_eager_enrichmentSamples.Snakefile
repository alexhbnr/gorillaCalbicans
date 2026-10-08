################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Data preparation
# Step: Run nf-core/eager to process the ancient DNA sequencing data
#
# nf-core/eager performs data preprocessing, e.g. adapter trimming, and
# alignment against the human reference genome hs37ds.
#
# Dependent on:
#   - PREP_download_from_ENA.Snakefile
#
# Alex Hübner
################################################################################

import os

import pandas as pd

os.environ["OPENBLAS_NUM_THREADS"] = '1'
os.environ["OMP_NUM_THREADS"] = '1'

#### SAMPLES ###################################################################
adna_samples = pd.read_csv("01-resources/Calbicans_enrichedsamples.tsv", sep="\t")
adna_samples['sample_id'] = [s if s.startswith("EXB") or s.startswith("LIB") else s[:6]
                             for s in adna_samples['sample_name'].values]
SAMPLES = adna_samples['sample_id'].unique().tolist()
################################################################################

#### Auxilliary functions ######################################################
def return_fastqs(wildcards):
    eager_tbl = pd.read_csv(checkpoints.generate_eager_tsv.get(**wildcards).output[0], sep="\t", index_col=[0])
    sample_name = adna_samples.loc[adna_samples['archive_sample_accession'] == wildcards.sample, 'sample_name'].unique()[0]
    archive_accessions = adna_samples.loc[adna_samples['sample_name'] == sample_name, 'archive_sample_accession'].unique().tolist()
    libs = eager_tbl.loc[archive_accessions]['Library_ID'].tolist()
    return [f"tmp/eager_fastqs/{lib}.fastq.gz" for lib in libs]
################################################################################

rule all:
    input:
        "04-analysis/eager/adna_samples_enriched.done",
        "05-results/PREP_Nextflow_EAGER_noReads_enrichedSamples.tsv"
#
#### Run nf-core/eager #########################################################

rule generate_eager_tsv:
    output:
        "04-analysis/eager/adna_samples_enriched.tsv",
    message: "Generate the EAGER input TSVs for the enriched ancient dental calculus samples"
    resources:
        mem_mb = 4000
    threads: 1
    run:
        eager = (adna_samples[['archive_data_accession', 'sample_id',
                          'strand_type', 'library_treatment', 'library_layout',
                          'library_strategy']]
            .rename({'archive_data_accession': 'Library_ID',
                     'sample_id': 'Sample_Name',
                     'strand_type': 'Strandedness',
                     'library_treatment': 'UDG_Treatment',
                     'library_layout': 'SeqType'},
                    axis=1)
        )

        eager['Lane'] = 1
        eager['Colour_Chemistry'] = 2
        eager['SeqType'] = "PE"
        eager['Strandedness'] = "dsDNA"
        eager['Organism'] = ["Lab control" if s.startswith("EXB") or s.startswith("LIB") else "Gorilla gorilla"
                             for s in eager['Sample_Name'].values]
        eager['R1'] = "03-data/raw_data/" + eager['Library_ID'] + "_1.fastq.gz"
        eager['R2'] = "03-data/raw_data/" + eager['Library_ID'] + "_2.fastq.gz"
        eager['BAM'] = "NA"

        # dsDNA libraries
        (eager[['Sample_Name', 'Library_ID', 'Lane', 'Colour_Chemistry', 'SeqType',
               'Organism', 'Strandedness', 'UDG_Treatment', 'R1', 'R2', 'BAM']]
            .query('Strandedness == "dsDNA"')
            .sort_values(['Organism', 'Sample_Name'])
            .to_csv(output[0], sep="\t", index=False)
         )

rule run_eager:
    input:
        "04-analysis/eager/adna_samples_enriched.tsv"
    output:
        touch("04-analysis/eager/adna_samples_enriched.done")
    message: "Run nf-core/EAGER to process the sequencing data of the enriched ancient dental calculus libraries"
    params:
        fa = "03-data/refgenomes/hs37ds.fa",
        outdir = "04-analysis/eager/adna_samples_enriched"
    shell:
        """
        nextflow run nf-core/eager -r 2.4.2 \
            -profile eva,archgen \
            --input "{input}" \
            --fasta "${{PWD}}/{params.fa}" \
            --skip_deduplication --skip_damage_calculation \
            --complexity_filter_poly_g \
            --outdir "{params.outdir}"
        """

################################################################################

#### Extract the unaligned reads in FastQ format ###############################

rule samtools_filter:
    input:
        "04-analysis/eager/adna_samples_enriched.done"
    output:
        "tmp/eager_fastqs/{lib}.fastq.gz"
    message: "Filter for non-aligned reads and convert to FastQ format: {wildcards.lib}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 4000
    params:
        bam = "04-analysis/eager/adna_samples_enriched/mapping/bwa/{lib}_PE.mapped.bam"
    threads: 1
    shell:
        """
        samtools fastq -f 4 {params.bam} | gzip > {output}
        """

rule concat_fastqs:
    input:
        fqs = lambda wildcards: return_fastqs(wildcards)
    output:
        "03-data/eager_fastqs/{sample}.fastq.gz"
    message: "Concatenate the FastQ files: {wildcards.sample}"
    resources:
        mem_mb = 4000
    params:
        tmpdir = "tmp/eager_fastqs",
        outdir = "03-data/eager_fastqs"
    run:
        if not os.path.isdir(params.outdir):
            os.makedirs(params.outdir)

        libraries = [os.path.basename(fn).replace(".fastq.gz", "")
                     for fn in input['fqs']]
        if len(libraries) == 1:  # single library per sample
            for lib in libraries:
                os.rename(f"{os.getcwd()}/{params.tmpdir}/{lib}.fastq.gz",
                          f"{os.getcwd()}/{params.outdir}/{wildcards.sample}.fastq.gz")
        else:  # more than one library per sample
            with open(f"{os.getcwd()}/{params.outdir}/{wildcards.sample}.fastq.gz", "wb") as outfile:
                for lib in libraries:
                    for line in open(f"{os.getcwd()}/{params.tmpdir}/{lib}.fastq.gz", "rb"):
                        outfile.write(line)

rule count_reads:
    input:
        "03-data/eager_fastqs/{sample}.fastq.gz"
    output:
        temp("03-data/eager_fastqs/{sample}.n")
    message: "Count the number of non-mapped reads: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/bioawk%3A1.0--he4a0461_9"
    resources:
        mem_mb = 4000
    shell:
        """
        bioawk -c fastx 'END{{print NR}}' {input} > {output}
        """

rule summarise_count_reads:
    input:
        expand("03-data/eager_fastqs/{sample}.n", sample=SAMPLES)
    output:
        "05-results/PREP_Nextflow_EAGER_noReads_enrichedSamples.tsv"
    message: "Summarise the number of reads per sample"
    resources:
        mem_mb = 4000
    run:
        (pd.DataFrame([(os.path.basename(fn).replace('.n', ''),
                       int(line.rstrip()))
                       for fn in input
                       for line in open(fn, 'rt')],
                     columns=['sample', 'nReads'])
            .sort_values(['sample'])
            .to_csv(output[0], sep='\t', index=False)
        )

################################################################################
