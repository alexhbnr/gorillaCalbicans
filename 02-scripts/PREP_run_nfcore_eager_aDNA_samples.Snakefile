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
adna_samples = pd.read_csv("01-resources/aDNA_samples.tsv", sep="\t")
sample_ids = []
for s in adna_samples.itertuples():
    if s.project_name == "FellowsYates2021":
        sample_id = s.sample_name[:6]
    elif s.project_name == "Sabin2020":
        sample_id = s.library_name
    elif s.project_name == "Tett2019" or s.project_name == "Borry2020":
        sample_id = s.sample_name.replace(" ", "")
    elif s.project_name == "Wibowo2021":
        sample_id = s.sample_name.split("/")[0].replace(" ", "")
    else:
        sample_id = s.sample_name
    sample_ids.append(sample_id)
adna_samples['sample_id'] = sample_ids
SAMPLES = adna_samples['sample_id'].unique().tolist()
################################################################################

#### Auxilliary functions ######################################################
chemistry = {
    2: ['NextSeq 500', 'Illumina NovaSeq 6000', 'HiSeq X Ten',
        'Illumina NextSeq 500', 'BGISEQ-500'],
    4: ['Illumina HiSeq 2500', 'Illumina HiSeq 4000',
        'Illumina HiSeq2000', 'Illumina HiSeq 3000',
        'Illumina HiSeq 2000', 'Illumina MiSeq'],
}
instrument_model = {sequencer: chem for chem in chemistry for sequencer in chemistry[chem]}


def return_fastqs(wildcards):
    eager_tbl = pd.read_csv(checkpoints.generate_eager_tsv.get(**wildcards).output[0], sep="\t", index_col=[0])
    sample_name = adna_samples.loc[adna_samples['archive_sample_accession'] == wildcards.sample, 'sample_name'].unique()[0]
    archive_accessions = adna_samples.loc[adna_samples['sample_name'] == sample_name, 'archive_sample_accession'].unique().tolist()
    libs = eager_tbl.loc[archive_accessions]['Library_ID'].tolist()
    return [f"tmp/eager_fastqs/{lib}.fastq.gz" for lib in libs]
################################################################################

rule all:
    input:
        expand("04-analysis/eager/adna_samples_{strandedness}.done", strandedness=['dsdna', 'ssdna']),
        "05-results/PREP_Nextflow_EAGER_noReads_aDNA_samples.tsv"
#
#### Run nf-core/eager #########################################################

rule generate_eager_tsv:
    output:
        dsdna = "04-analysis/eager/adna_samples_dsdna.tsv",
        ssdna = "04-analysis/eager/adna_samples_ssdna.tsv",
    message: "Generate the EAGER input TSVs for the ancient dental calculus samples"
    resources:
        mem_mb = 4000
    threads: 1
    run:
        eager = (adna_samples[['archive_data_accession', 'sample_id',
                          'strand_type', 'library_treatment', 'library_layout',
                          'library_strategy', 'sample_host', 'instrument_model']]
            .rename({'archive_data_accession': 'Library_ID',
                     'sample_id': 'Sample_Name',
                     'strand_type': 'Strandedness',
                     'library_treatment': 'UDG_Treatment',
                     'library_layout': 'SeqType',
                     'sample_host': 'Organism'},
                    axis=1)
        )

        eager['Lane'] = 1
        eager['Colour_Chemistry'] = [instrument_model[im]
                                     for im in eager['instrument_model'].values]
        eager['SeqType'] = ["PE" if st == "PAIRED" else "SE"
                            for st in eager['SeqType'].values]
        eager['Strandedness'] = ["dsDNA" if st == "double" else "ssDNA"
                                 for st in eager['Strandedness'].values]
        eager['R1'] = "03-data/raw_data/" + eager['Library_ID'] + "_1.fastq.gz"
        eager['R2'] = "03-data/raw_data/" + eager['Library_ID'] + "_2.fastq.gz"
        eager.loc[eager['SeqType'] == "SE", 'R2'] = "NA"
        eager['BAM'] = "NA"

        # dsDNA libraries
        (eager[['Sample_Name', 'Library_ID', 'Lane', 'Colour_Chemistry', 'SeqType',
               'Organism', 'Strandedness', 'UDG_Treatment', 'R1', 'R2', 'BAM']]
            .query('Strandedness == "dsDNA"')
            .sort_values(['Sample_Name'])
            .to_csv(output.dsdna, sep="\t", index=False)
         )
        (eager[['Sample_Name', 'Library_ID', 'Lane', 'Colour_Chemistry', 'SeqType',
               'Organism', 'Strandedness', 'UDG_Treatment', 'R1', 'R2', 'BAM']]
            .query('Strandedness == "ssDNA"')
            .sort_values(['Sample_Name'])
            .to_csv(output.ssdna, sep="\t", index=False)
         )

rule run_eager:
    input:
        "04-analysis/eager/adna_samples_{strandedness}.tsv"
    output:
        touch("04-analysis/eager/adna_samples_{strandedness}.done")
    message: "Run nf-core/EAGER to process the sequencing data of all ancient dental calculus {wildcards.strandedness} libraries"
    params:
        fa = "03-data/refgenomes/hs37ds.fa",
        revadapter_seq = lambda wildcards: "--clip_reverse_adaptor GGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT" if wildcards.strandedness == "ssdna" else "",
        outdir = "04-analysis/eager/adna_samples_{strandedness}"
    shell:
        """
        nextflow run nf-core/eager -r 2.4.2 \
            -profile eva,archgen \
            --input "{input}" \
            --fasta "${{PWD}}/{params.fa}" \
            --skip_deduplication --skip_damage_calculation \
            --complexity_filter_poly_g \
            {params.revadapter_seq} \
            --outdir "{params.outdir}"
        """

################################################################################

#### Extract the unaligned reads in FastQ format ###############################

rule samtools_filter:
    input:
        expand("04-analysis/eager/adna_samples_{strandedness}.done", strandedness=['dsdna', 'ssdna'])
    output:
        "tmp/eager_fastqs/{lib}.fastq.gz"
    message: "Filter for non-aligned reads and convert to FastQ format: {wildcards.lib}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 4000
    params:
        bam = "04-analysis/eager/adna_samples/mapping/bwa/{lib}_PE.mapped.bam"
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
        "05-results/PREP_Nextflow_EAGER_noReads_aDNA_samples.tsv"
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
