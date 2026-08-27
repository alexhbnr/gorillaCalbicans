################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Publication
# Step: Prepare the figures
#
# Dependent on:
#   - ALGN_Calbicans_authentication.Snakefile
#
# Alex Hübner 
################################################################################

import os

os.environ["OPENBLAS_NUM_THREADS"] = '1'
os.environ["OMP_NUM_THREADS"] = '1'

rule all:
    input:
        "06-figures-tables/figure_01_Calbicans_genome_authentication.pdf"

rule figure_genome_authentication:
    output:
        pdf = "06-figures-tables/figure_01_Calbicans_genome_authentication.pdf",
        png = "06-figures-tables/figure_01_Calbicans_genome_authentication.png"
    message: "Prepare the figure with the analyses authenticating the C. albicans genomes"
    params:
        breadth_depth = "05-results/ALGN_CalbicansSC5314_alignment_breadth_depth.tsv",
        edit_distance = "05-results/ALGN_Calbicans_authentication_edit_distances.tsv",
        misincorporations = "05-results/ALGN_Calbicans_authentication_misincorporations.tsv",
        read_lengths = "05-results/ALGN_Calbicans_authentication_readlength.tsv"
    threads: 1
    script:
        "rscripts/PUBL_Figures-figure_genome_authentication.R"
