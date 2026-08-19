################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Align the short-read data against the reference genomes
# Step: Align the adna data against the reference genomes of the genus
#       Candida
#
# Dependent on:
#   - PREP_run_nfcore_eager_aDNA_samples.Snakefile
#   - PREP_NCBIRefSeq_Candida.Snakefile
#   - TAXO_Kraken2_aDNA_samples.Snakefile
#
# I will restrict the alignment to samples that previously showed evidence for
# the presence of the genus Candida when classifying the short-read data using
# Kraken2.
#
# Alex Hübner
################################################################################

from glob import glob
import os

import pandas as pd

#### SAMPLES ###################################################################
adna_samples = pd.read_csv("01-resources/aDNA_samples.tsv", sep="\t")
################################################################################

#### REFERENCE GENOMES #########################################################
genome_list = pd.read_csv("01-resources/refgenomes_genus_Candida.tsv", sep="\t")
################################################################################

#### Auxilliary functions ######################################################

def expected_samples(wildcards):
    tbl = pd.read_csv(checkpoints.identify_calbicans_positive_samples.get(**wildcards).output[0],
                      sep="\t")
    return [f"04-analysis/candida_bt2_alignment/adna/{sample}.sam2lca.json" for sample in tbl['sample'].values]

################################################################################

wildcard_constraints:
    sample = "[A-Za-z0-9-]+"

rule all:
    input:
        "05-results/ALGN_sam2lca_Candida_aDNA_samples.tsv"

#### Identify samples with C. albicans sequences ###############################

checkpoint identify_calbicans_positive_samples:
    output:
        "04-analysis/kraken2/adna/calbicans_positive_samples.tsv"
    message: "Identify the samples for which Kraken2 detect Candida sequences"
    params:
        k2_results = "05-results/TAXO_Kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-aDNA_samples_adna.tsv"
    run:
        k2_res = pd.melt(
            pd.read_csv(params.k2_results, sep="\t"),
            id_vars=['taxon'],
            var_name="sample",
            value_name="count"
        )

        (k2_res.query('taxon.str.contains("Candida")')
         .groupby(['sample'], as_index=False)['count'].sum()
         .query('count > 0')
         .sort_values(['count'], ascending=False)
         .to_csv(output[0], sep="\t", index=False)
         )

################################################################################

#### Prepare reference genomes #################################################

rule concat_refs:
    output:
        "tmp/candida_bt2_alignment/candida.fa.gz"
    message: "Concatenate all reference of the genus Candida into a single FastA file"
    params:
        dir = "03-data/refgenomes/refseq"
    run:
        with open(output[0], "wb") as outfile:
            for accid in genome_list['assembly_accession'].values:
                with open(f"{params.dir}/{accid}.fna.gz", "rb") as fastafile:
                    for line in fastafile:
                        outfile.write(line)

rule dustmasker:
    input:
        "tmp/candida_bt2_alignment/candida.fa.gz"
    output:
        "03-data/refgenomes/candida_dustmasker.fa.gz"
    message: "Mask low-complexity regions using Dustmasker"
    conda: "ENVS_dustmasker.yaml"
    resources:
        mem_mb = 4000
    shell:
        """
        gunzip -c {input} | \
        dustmasker -infmt fasta -outfmt fasta -hard_masking | \
        gzip > {output}
        """

rule bt2_build:
    input:
        "03-data/refgenomes/candida_dustmasker.fa.gz"
    output:
        "tmp/candida_bt2_alignment/candida.1.bt2"
    message: "Build index for the Candida genomes with BowTie2"
    container: "https://depot.galaxyproject.org/singularity/bowtie2%3A2.4.5--py310h8d7afc0_4"
    resources:
        mem_mb = 8000
    params:
        prefix = "tmp/candida_bt2_alignment/candida"
    threads: 4
    shell:
        """
        bowtie2-build --threads {threads} {input} {params.prefix}
        """

################################################################################

#### Align the short-read sequencing data ######################################

rule bowtie2:
    input:
        "tmp/candida_bt2_alignment/candida.1.bt2"
    output:
        pipe("tmp/candida_bt2_alignment/{sample}.sam")
    message: "Align sequences against the Candida genomes: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/bowtie2%3A2.4.5--py310h8d7afc0_4"
    group: "bowtie2"
    resources:
        mem_mb = 4000
    params:
        fastq = "03-data/eager_fastqs/{sample}.fastq.gz",
        fasta = "tmp/candida_bt2_alignment/candida",
        rgtag = lambda wildcards: rf"SM:{wildcards.sample}"
    threads: 6
    shell:
        """
        bowtie2 -p {threads} -D 20 -R 3 -N 1 -L 20 -i S,1,0.50 -x {params.fasta} \
            --rg-id {wildcards.sample} --rg {params.rgtag} \
            --no-unal -k 10 \
            -U {params.fastq} -S {output}
        """

rule samtools_view:
    input:
        "tmp/candida_bt2_alignment/{sample}.sam"
    output:
        temp("tmp/candida_bt2_alignment/{sample}.bam")
    message: "Convert SAM to BAM: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    group: "bowtie2"
    resources:
        mem_mb = 2000
    shell:
        "samtools view -Su {input} > {output}"

rule samtools_fixmate:
    input:
        "tmp/candida_bt2_alignment/{sample}.bam"
    output:
        temp("tmp/candida_bt2_alignment/{sample}.fixmate.bam")
    message: "Fix mate information: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 2000
    shell:
        "samtools fixmate -m -u {input} {output}"

rule samtools_sort:
    input:
        "tmp/candida_bt2_alignment/{sample}.fixmate.bam"
    output:
        temp("tmp/candida_bt2_alignment/{sample}.sorted.bam")
    message: "Sort BAM file: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    resources:
        mem_mb = 8000
    params:
        prefix = "/tmp/{sample}"
    shell:
        "samtools sort -u -T {params.prefix} -o {output} {input}"

rule samtools_markdup:
    input:
        "tmp/candida_bt2_alignment/{sample}.sorted.bam"
    output:
        "04-analysis/candida_bt2_alignment/adna/{sample}.markdup.bam"
    message: "Flag duplicated reads: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    group: "markdup"
    resources:
        mem_mb = 8000
    shell:
        "samtools markdup -S -s {input} {output}"

rule samtools_index:
    input:
        "04-analysis/candida_bt2_alignment/adna/{sample}.markdup.bam"
    output:
        "04-analysis/candida_bt2_alignment/adna/{sample}.markdup.bam.bai"
    message: "Index BAM file: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.18--h50ea8bc_1"
    group: "markdup"
    resources:
        mem_mb = 2000
    shell:
        "samtools index {input}"

################################################################################

#### sam2lca ###################################################################

rule sam2lca_update_db:
    output:
        touch("03-data/sam2lca_ncbi.done")
    message: "Prepare the NCBI database for running sam2lca"
    conda: "ENVS_sam2lca.yaml"
    resources:
        mem = 8
    shell:
        "sam2lca update-db -t ncbi --acc2tax nucl"

rule discard_duplicates:
    input:
        bam = "04-analysis/candida_bt2_alignment/adna/{sample}.markdup.bam",
        bai = "04-analysis/candida_bt2_alignment/adna/{sample}.markdup.bam.bai",
    output:
        temp("tmp/candida_bt2_alignment/{sample}.nodup.bam")
    message: "Remove duplicates: {wildcards.sample}"
    conda: "ENVS_sam2lca.yaml"
    group: "discard_dup"
    resources:
        mem_mb = 2000
    shell:
        "samtools view -uh -F 1024 {input.bam} > {output}"

rule samtools_index_nodup:
    input:
        "tmp/candida_bt2_alignment/{sample}.nodup.bam"
    output:
        temp("tmp/candida_bt2_alignment/{sample}.nodup.bam.bai")
    message: "Index BAM file without duplicates: {wildcards.sample}"
    conda: "ENVS_samtools.yaml"
    group: "discard_dup"
    resources:
        mem_mb = 2000
    shell:
        "samtools index {input}"

rule sam2lca_analyze:
    input:
        bam = "tmp/candida_bt2_alignment/{sample}.nodup.bam",
        bai = "tmp/candida_bt2_alignment/{sample}.nodup.bam.bai",
        db = "03-data/sam2lca_ncbi.done"
    output:
        "04-analysis/candida_bt2_alignment/adna/{sample}.sam2lca.json"
    message: "Run sam2lca: {wildcards.sample}"
    conda: "ENVS_sam2lca.yaml"
    resources:
        mem_mb = 8000
    params:
        prefix = "04-analysis/candida_bt2_alignment/adna/{sample}",
        identity = 0.95
    threads: 8
    shell:
        "sam2lca analyze --acc2tax nucl -b -i {params.identity} -p {threads} -o {params.prefix} {input.bam}"

checkpoint summarise_sam2lca:
    input:
        lambda wildcards: expected_samples(wildcards)
    output:
        "05-results/ALGN_sam2lca_Candida_aDNA_samples.tsv"
    message: "Summarise the sam2lca results"
    run:
        res = []
        for fn in input:
            if os.path.isfile(fn.replace("json", "csv")):
                res.append(
                    pd.read_csv(fn.replace("json", "csv"), sep=",")
                    .assign(sample_id=os.path.basename(fn).replace(".sam2lca.json", ""))
                )
        res = (pd.concat(res)
            .query('rank.isin(["genus", "species", "strain"])')
            .drop(['count_descendant', 'lineage', 'lineage_taxid'], axis=1)
        )
        res['rank'] = pd.Categorical(res['rank'],
                                     categories=['genus', 'species', 'strain'],
                                     ordered=True)
        sample_ids = [s for s in adna_samples.sort_values(['material', 'sample_id'])['sample_id'].unique()
                      if s in res['sample_id'].tolist()]
        res['sample_id'] = pd.Categorical(res['sample_id'],
                                          categories=sample_ids,
                                          ordered=True)
        res = (res.pivot(index=['name','TAXID'], columns='sample_id', values='count_taxon')
            .reset_index()
            .sort_values(['name'])
            .rename({'TAXID': 'taxid'}, axis=1)
            .fillna(0)
        )
        for c in res.columns:
            if c not in ['name', 'taxid']:
                res[c] = res[c].astype(int)
        res.to_csv(output[0], sep="\t", index=False)

################################################################################
