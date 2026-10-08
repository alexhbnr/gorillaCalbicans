################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Publication
# Step: Prepare the supplementary tables
#
# Dependent on:
#   - PREP_run_nfcore_eager_aDNA_samples.Snakefile
#   - TAXO_Kraken2_aDNA_samples.Snakefile
#
# Alex Hübner 
################################################################################

import os


os.environ["OPENBLAS_NUM_THREADS"] = '1'
os.environ["OMP_NUM_THREADS"] = '1'

rule all:
    input:
        "06-figures-tables/table_s01_aDNA_samples.ods",
        "06-figures-tables/table_s02_Kraken2_aDNA_samples.ods",
        "06-figures-tables/table_s03_HMP_samples.ods",
        "06-figures-tables/table_s04_Kraken2_HMP_samples.ods",
        "06-figures-tables/table_s05_competitive_alignment_refgenomes.ods",
        "06-figures-tables/table_s06_capture_probes_template_sequences.ods",
        "06-figures-tables/table_s08_Calbicans_genome_qualities.ods"

rule table_s_adna_samples:
    output:
        "06-figures-tables/table_s01_aDNA_samples.ods"
    message: "Prepare the supplementary table with the meta information for the ancient DNA samples"
    params:
        info = "01-resources/aDNA_samples.tsv",
        nreads = "05-results/PREP_Nextflow_EAGER_noReads_aDNA_samples.tsv"
    threads: 1
    script:
        "pyscripts/PUBL_Supplementary_tables-table_s_adna_samples.py"

rule table_s_kraken2_adna:
    output:
        "06-figures-tables/table_s02_Kraken2_aDNA_samples.ods"
    message: "Prepare the supplementary table with the Kraken2 results for the ancient DNA samples"
    params:
        k2 = "05-results/TAXO_Kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-aDNA_samples_shotgun.tsv"
    threads: 1
    script:
        "pyscripts/PUBL_Supplementary_tables-table_s_kraken2_adna.py"

rule table_s_hmp_samples:
    output:
        "06-figures-tables/table_s03_HMP_samples.ods"
    message: "Prepare the supplementary table with the meta information for the HMP samples"
    params:
        info = "01-resources/hmp_pairedSamples.tsv",
        nreads = "05-results/PREP_pairedHMPdata_nReads.tsv"
    threads: 1
    script:
        "pyscripts/PUBL_Supplementary_tables-table_s_hmp_samples.py"

rule table_s_kraken2_hmp:
    output:
        "06-figures-tables/table_s04_Kraken2_HMP_samples.ods"
    message: "Prepare the supplementary table with the Kraken2 results for the HMP samples"
    params:
        k2 = "05-results/TAXO_Kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-HMP_samples.tsv"
    threads: 1
    script:
        "pyscripts/PUBL_Supplementary_tables-table_s_kraken2_hmp.py"

rule table_s_candida_refgenomes:
    output:
        "06-figures-tables/table_s05_competitive_alignment_refgenomes.ods"
    message: "Prepare the supplementary table with the meta information on the Candida reference genomes used for the competitive alignment"
    params:
        info = "01-resources/refgenomes_genus_Candida.tsv"
    threads: 1
    script:
        "pyscripts/PUBL_Supplementary_tables-table_s_candida_refgenomes.py"

rule table_s_captureprobe_templates:
    output:
        "06-figures-tables/table_s06_capture_probes_template_sequences.ods"
    message: "Prepare the supplementary table with the meta information on the Candida reference genomes used for the capture probe design"
    params:
        info = "01-resources/Calbicans_strains_probedesign.tsv"
    threads: 1
    script:
        "pyscripts/PUBL_Supplementary_tables-table_s_captureprobe_templates.py"

rule table_s_enriched_sequencing_data:
    output:
        "06-figures-tables/table_s07_Calbicans_enriched_sequencing_data.ods"
    message: "Prepare the supplementary table with the information on the newly generated sequencing data enriched for C. albicans DNA"
    params:
        info = "01-resources/Calbicans_enrichedsamples.tsv"
    threads: 1
    script:
        "pyscripts/PUBL_Supplementary_tables-table_s_enriched_sequencing_data.py"

rule table_s_genome_quality:
    output:
        "06-figures-tables/table_s08_Calbicans_genome_qualities.ods"
    message: "Prepare the supplementary table with the information on the genome qualities of the different reconstructed genomes"
    params:
        breadth_depth = "05-results/ALGN_CalbicansSC5314_alignment_breadth_depth.tsv",
        callable_sites = "05-results/ALGN_CalbicansSC5314_alignment_callable_sites.tsv",
        nreads = "05-results/ALGN_CalbicansSC5314_alignment_nReads.tsv"
    threads: 1
    script:
        "pyscripts/PUBL_Supplementary_tables-table_s_genome_quality.py"
