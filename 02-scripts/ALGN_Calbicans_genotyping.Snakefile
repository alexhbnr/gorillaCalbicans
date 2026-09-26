################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Align the short-read data against the reference genomes
# Step: Align the short-read data against C. albicans SC5314 for genotyping
#
# The processing follows the one provided by Amelia Barber to guarantee
# comparatibility when genotyping the ancient samples alongside the modern
# isolates.
#
# Dependent on:
# . - PREP_download_from_ENA_enrichedSamples.Snakefile
#
# Alex Hübner
################################################################################

from glob import glob
import os

os.environ["OPENBLAS_NUM_THREADS"] = '1'
os.environ["OMP_NUM_THREADS"] = '1'

#### SAMPLES ###################################################################
samples = {'BIT001': ['BIT001.A0101.CB1.1', 'BIT001.A0101.CB1.2', 'BIT001.A0101.CB1.3',
                      'BIT001.A0101.SG1.1', 'BIT001.A0101.SG1.2'],
           'Zape2': ['Zape2'],
}
sample_map = {lib: sample for sample, libs in samples.items() for lib in libs}
refgenome = "https://fungidb.org/common/downloads/release-68/CalbicansSC5314/fasta/data/FungiDB-68_CalbicansSC5314_Genome.fasta"
################################################################################

rule all:
    input:
        expand("04-analysis/CalbicansSC5314_alignment/{sample}_CalbicansSC5314.sorted.calmd.markdup.bam", sample=samples),
        expand("04-analysis/CalbicansSC5314_alignment/{sample}_CalbicansSC5314.haplotypecaller.vcf.gz", sample=samples)

#### Prepare the reference genome for the alignment with BWA aln ###############

rule download_refgenome:
    output:
        "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb.fasta"
    message: "Download the reference genome of C. albicans SC5314"
    group: "prepare_refgenome"
    resources:
        mem_mb = 2000,
        runtime = 30,
        slurm_partition = "short"
    params:
        url = refgenome
    threads: 1
    shell:
        "wget -O {output} {params.url}"

rule index_refgenome:
    input:
        "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb.fasta"
    output:
        "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb.amb"
    message: "Index the reference genome of C. albicans SC5314 for BWA aln"
    group: "prepare_refgenome"
    container: "https://depot.galaxyproject.org/singularity/bwa%3A0.7.19--h577a1d6_1"
    resources:
        mem_mb = 4000,
        runtime = 30,
        slurm_partition = "short"
    params:
        prefix = "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb"
    threads: 1
    shell:
        """
        bwa index -p {params.prefix} {input}
        """

rule sequence_dict:
    input:
        "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb.fasta"
    output:
        "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb.dict"
    message: "Create sequence dictionary for the reference genome of C. albicans SC5314"
    container: "https://depot.galaxyproject.org/singularity/picard%3A3.4.0--hdfd78af_0"
    resources:
        mem_mb = 4000,
        runtime = 30,
        slurm_partition = "short"
    threads: 1
    shell:
        """
        picard CreateSequenceDictionary -R {input}
        """

################################################################################

#### Prepare the sequencing data of samples ####################################

rule fastp:
    output:
        pe1 = "scratch_tmp/align_CalbicansSC5314/fastp/{seqrun}_1.fastp.fastq.gz",
        pe2 = "scratch_tmp/align_CalbicansSC5314/fastp/{seqrun}_2.fastp.fastq.gz",
    message: "Trim poly-Gs and discard short-reads using FastP: {wildcards.seqrun}"
    container: "https://depot.galaxyproject.org/singularity/fastp%3A1.0.1--heae3180_0"
    resources:
        mem_mb = 8000,
        runtime = 120,
        slurm_partition = "short"
    params:
        pe1 = "03-data/raw_data/{seqrun}_1.fastq.gz",
        pe2 = "03-data/raw_data/{seqrun}_2.fastq.gz"
    log: "04-analysis/CalbicansSC5314_alignment/fastp/{seqrun}.fastp.json"
    threads: 4
    shell:
        """
        fastp --in1 {params.pe1} \
            --in2 {params.pe2} \
            --out1 {output.pe1} \
            --out2 {output.pe2} \
            -A -g -l 30 --json {log} --html /dev/null --thread {threads}
        """

rule adapter_removal:
    input:
        pe1 = "scratch_tmp/align_CalbicansSC5314/fastp/{seqrun}_1.fastp.fastq.gz",
        pe2 = "scratch_tmp/align_CalbicansSC5314/fastp/{seqrun}_2.fastp.fastq.gz",
    output:
        pe1 = "scratch_tmp/align_CalbicansSC5314/adapterremoval/{seqrun}_1.adapterremoval.fastq.gz",
        pe2 = "scratch_tmp/align_CalbicansSC5314/adapterremoval/{seqrun}_2.adapterremoval.fastq.gz",
    message: "Remove adapter sequences using AdapterRemoval: {wildcards.seqrun}"
    container: "https://depot.galaxyproject.org/singularity/adapterremoval%3A2.3.4--pl5321haf24da9_2"
    resources:
        mem_mb = 8000,
        runtime = 480,
        slurm_partition = "standard"
    params:
        basename = "scratch_tmp/align_CalbicansSC5314/adapterremoval/{seqrun}"
    log: "04-analysis/CalbicansSC5314_alignment/adapterremoval/{seqrun}.adapterremoval.log"
    threads: 4
    shell:
        """
        AdapterRemoval --file1 {input.pe1} \
            --file2 {input.pe2} \
            --output1 {output.pe1} \
            --output2 {output.pe2} \
            --settings {log} \
            --basename {params.basename} \
            --trimns --trimqualities \
            --minquality 20 \
            --gzip \
            --threads {threads}
        """

################################################################################

#### Genome alignment ##########################################################

rule bwa_aln:
    input:
        fq = lambda wildcards: f"scratch_tmp/align_CalbicansSC5314/adapterremoval/{wildcards.seqrun}_{wildcards.i}.adapterremoval.fastq.gz",
        idx = "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb.amb"
    output:
        temp("scratch_tmp/align_CalbicansSC5314/bam/{seqrun}_CalbicansSC5314.{i}.sai")
    message: "Align reads of type {wildcards.i} against the C. albicans SC5314 reference genome: {wildcards.seqrun}"
    container: "https://depot.galaxyproject.org/singularity/bwa%3A0.7.19--h577a1d6_1"
    resources:
        mem_mb = 4000,
        runtime = 2880,
        slurm_partition = "standard"
    params: 
        prefix = "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb"
    threads: 16
    shell:
        """
        bwa aln \
            -t {threads} \
            -n 0.01 -o 2 -l 1024 -k 2 \
            -f {output} \
            {params.prefix} \
            {input.fq}
        """

rule bwa_sampe:
    input:
        sais = lambda wildcards: [f"scratch_tmp/align_CalbicansSC5314/bam/{wildcards.seqrun}_CalbicansSC5314.{i}.sai" for i in range(1, 3)],
        pe1 = "scratch_tmp/align_CalbicansSC5314/adapterremoval/{seqrun}_1.adapterremoval.fastq.gz",
        pe2 = "scratch_tmp/align_CalbicansSC5314/adapterremoval/{seqrun}_2.adapterremoval.fastq.gz",
    output:
        temp("scratch_tmp/align_CalbicansSC5314/bam/{seqrun}_CalbicansSC5314_12.sam")
    message: "Generate SAM file: {wildcards.seqrun}"
    container: "https://depot.galaxyproject.org/singularity/bwa%3A0.7.19--h577a1d6_1"
    group: "bwa_sampe"
    resources:
        mem_mb = 4000,
        runtime = 1440,
        slurm_partition = "standard"
    params: 
        prefix = "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb",
        readgroup = lambda wildcards: r'@RG\tID:{seqrun}\tSM:{sample}\tPL:illumina'.format(seqrun=wildcards.seqrun, sample = sample_map[wildcards.seqrun])
    threads: 2
    shell:
        """
        bwa sampe \
            -r '{params.readgroup}' \
            -f /dev/stdout \
            {params.prefix} \
            {input.sais[0]} \
            {input.sais[1]} \
            {input.pe1} \
            {input.pe2} > {output}
        """

rule sampe_samtools:
    input:
        "scratch_tmp/align_CalbicansSC5314/bam/{seqrun}_CalbicansSC5314_12.sam"
    output:
        "scratch_tmp/align_CalbicansSC5314/bam/{seqrun}_CalbicansSC5314_12.bam"
    message: "Convert SAM to BAM format: {wildcards.seqrun}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.22.1--h96c455f_0"
    group: "bwa_sampe"
    resources:
        mem_mb = 4000,
        runtime = 60,
        slurm_partition = "standard"
    threads: 1
    shell:
        """
        samtools view -Sb {input} > {output}
        """

################################################################################

#### Post-alignment processing #################################################

rule samtools_filter:
    input:
        "scratch_tmp/align_CalbicansSC5314/bam/{seqrun}_CalbicansSC5314_12.bam"
    output:
        "scratch_tmp/align_CalbicansSC5314/bam/{seqrun}_CalbicansSC5314.aligned.bam"
    message: "Filter aligned reads: {wildcards.seqrun}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.22.1--h96c455f_0"
    resources:
        mem_mb = 4000,
        runtime = 60,
        slurm_partition = "short"
    threads: 1
    shell:
        """
        samtools view -uh -e '!flag.unmap && !flag.munmap && length(seq) >= 30 && rname == rnext' {input} > {output}
        """

rule samtools_header:
    input:
        lambda wildcards: [f"scratch_tmp/align_CalbicansSC5314/bam/{seqrun}_CalbicansSC5314.aligned.bam"
                           for seqrun in samples[wildcards.sample]]
    output:
        temp("scratch_tmp/align_CalbicansSC5314/concat/{sample}_CalbicansSC5314.header")
    message: "Create a new header containing all read groups: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.22.1--h96c455f_0"
    resources:
        mem_mb = 4000,
        runtime = 60,
        slurm_partition = "short"
    threads: 1
    shell:
        """
        samtools view -H {input[0]} | grep -Ev "^@RG" > {output}
        for bam in {input}; do
            samtools view -H ${{bam}} | grep -E "^@RG"
        done >> {output}
        """

rule samtools_cat:
    input:
        bam = lambda wildcards: [f"scratch_tmp/align_CalbicansSC5314/bam/{seqrun}_CalbicansSC5314.aligned.bam"
                           for seqrun in samples[wildcards.sample]],
        header = "scratch_tmp/align_CalbicansSC5314/concat/{sample}_CalbicansSC5314.header"
    output:
        "scratch_tmp/align_CalbicansSC5314/concat/{sample}_CalbicansSC5314.aligned.bam"
    message: "Concatenate all BAM files of a sample: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.22.1--h96c455f_0"
    resources:
        mem_mb = 4000,
        runtime = 60,
        slurm_partition = "short"
    threads: 1
    shell:
        "samtools cat -h {input.header} -o {output} {input.bam}"

rule samtools_sort:
    input:
        bam = "scratch_tmp/align_CalbicansSC5314/concat/{sample}_CalbicansSC5314.aligned.bam",
        reffa = "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb.fasta"
    output:
        "scratch_tmp/align_CalbicansSC5314/concat/{sample}_CalbicansSC5314.sorted.calmd.bam"
    message: "Sort BAM file by coordinate and calculate MD tag: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/samtools%3A1.22.1--h96c455f_0"
    resources:
        mem_mb = 4000,
        runtime = 60,
        slurm_partition = "short"
    threads: 1
    shell:
        """
        samtools sort -u {input.bam} | \
        samtools calmd -bQ - {input.reffa} > {output}
        """

rule mark_duplicates:
    input:
        "scratch_tmp/align_CalbicansSC5314/concat/{sample}_CalbicansSC5314.sorted.calmd.bam"
    output:
        "04-analysis/CalbicansSC5314_alignment/{sample}_CalbicansSC5314.sorted.calmd.markdup.bam"
    message: "Mark duplicates: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/picard%3A3.4.0--hdfd78af_0"
    resources:
        mem_mb = 4000,
        runtime = 60,
        slurm_partition = "short"
    log: "04-analysis/CalbicansSC5314_alignment/{sample}_CalbicansSC5314.markdup.log"
    threads: 1
    shell:
        """
        picard MarkDuplicates \
            -I {input} \
            -O {output} \
            -M {log} \
            --CREATE_INDEX true
        """

################################################################################

#### Genotyping ################################################################

rule gatk:
    input:
        bam = "04-analysis/CalbicansSC5314_alignment/{sample}_CalbicansSC5314.sorted.calmd.markdup.bam",
        reffa = "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb.fasta",
        dict = "03-data/refgenomes/CalbicansSC5314_fungidb/CalbicansSC5314_fungidb.dict"
    output:
        vcf = "04-analysis/CalbicansSC5314_alignment/{sample}_CalbicansSC5314.haplotypecaller.vcf.gz",
        tbi = "04-analysis/CalbicansSC5314_alignment/{sample}_CalbicansSC5314.haplotypecaller.vcf.gz.tbi"
    message: "Genotype: {wildcards.sample}"
    container: "https://depot.galaxyproject.org/singularity/gatk4%3A4.6.2.0--py310hdfd78af_0"
    resources:
        mem_mb = 16000,
        runtime = 60,
        slurm_partition = "short"
    threads: 4
    shell:
        """
        gatk HaplotypeCaller \
            --input {input.bam} \
            --reference {input.reffa} \
            --output-mode EMIT_ALL_ACTIVE_SITES \
            --emit-ref-confidence BP_RESOLUTION \
            --create-output-variant-index true \
            --output {output.vcf}
        """

################################################################################
