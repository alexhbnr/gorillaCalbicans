################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Publication
# Step: Prepare the supplementary figures
#
# Dependent on:
#   - TAXO_Kraken2_aDNA_samples.Snakefile
#
# Alex Hübner 
################################################################################

import os

os.environ["OPENBLAS_NUM_THREADS"] = '1'
os.environ["OMP_NUM_THREADS"] = '1'

rule all:
    input:
        "06-figures-tables/figure_s01_Kraken2_aDNA_samples.pdf",
        "06-figures-tables/figure_s02_Kraken2_HMP_samples.pdf",
        "06-figures-tables/figure_s03_sam2lca_aDNA_samples.pdf"

rule figure_s_kraken2_adna:
    output:
        pdf = "06-figures-tables/figure_s01_Kraken2_aDNA_samples.pdf",
        png = "06-figures-tables/figure_s01_Kraken2_aDNA_samples.png"
    message: "Prepare the supplementary figure with the Kraken2 results for the ancient DNA samples"
    params:
        k2 = "05-results/TAXO_Kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-aDNA_samples_shotgun.tsv"
    threads: 1
    script:
        "rscripts/PUBL_Supplementary_figures-figure_s_kraken2_adna.R"

rule figure_s_kraken2_hmp:
    output:
        pdf = "06-figures-tables/figure_s02_Kraken2_HMP_samples.pdf",
        png = "06-figures-tables/figure_s02_Kraken2_HMP_samples.png"
    message: "Prepare the supplementary figure with the Kraken2 results for the HMP samples"
    params:
        k2 = "05-results/TAXO_Kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-HMP_samples.tsv"
    threads: 1
    script:
        "rscripts/PUBL_Supplementary_figures-figure_s_kraken2_hmp.R"

rule figure_s_sam2lca_adna:
    output:
        pdf = "06-figures-tables/figure_s03_sam2lca_aDNA_samples.pdf",
        png = "06-figures-tables/figure_s03_sam2lca_aDNA_samples.png"
    message: "Prepare the supplementary figure with the sam2lca results for the ancient DNA samples"
    params:
        info = "01-resources/aDNA_samples.tsv",
        lca_results = "05-results/ALGN_sam2lca_Candida_aDNA_samples.tsv",
        nreads = "05-results/PREP_Nextflow_EAGER_noReads_aDNA_samples.tsv"
    threads: 1
    script:
        "rscripts/PUBL_Supplementary_figures-figure_s_sam2lca_adna.R"
