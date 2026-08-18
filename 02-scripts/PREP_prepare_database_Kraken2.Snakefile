################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Data preparation
# Step: Build Kraken2 database for taxonomic profiling
#
# Alex Hübner
################################################################################

import os

os.environ["OPENBLAS_NUM_THREADS"] = '1'
os.environ["OMP_NUM_THREADS"] = '1'

#### SAMPLES ###################################################################
DBCOMPS = ['archaea', 'bacteria', 'plasmid', 'viral', 'human', 'fungi', 'UniVec']
################################################################################

rule all:
    input:
        "tmp/kraken2_db/build_database.done"

#### Kraken2 ###################################################################

rule prepare_kraken2:
    input:
        expand("tmp/kraken2_db/{dbcomp}.download_library.done", dbcomp=DBCOMPS)

rule kraken2_download_taxonomy:
    output:
        touch("tmp/kraken2_db/download_taxonomy.done")
    message: "Download NCBI taxonomy"
    conda: "ENVS_Kraken2.yaml"
    params:
        dbname = "03-data/refdbs/kraken2_ncbirefseq_universal_240912"
    shell:
        "kraken2-build --download-taxonomy --db {params.dbname} --use-ftp"

rule kraken2_download_library:
    input:
        "tmp/kraken2_db/download_taxonomy.done"
    output:
        touch("tmp/kraken2_db/{dbcomp}.download_library.done")
    message: "Download and add to the Kraken2 database: {wildcards.dbcomp}"
    conda: "ENVS_Kraken2.yaml"
    params:
        dbname = "03-data/refdbs/kraken2_ncbirefseq_universal_240912"
    threads: 1
    shell:
        """
        kraken2-build --download-library {wildcards.dbcomp} --db {params.dbname} --use-ftp
        """

rule kraken2_build_database:
    input:
        expand("tmp/kraken2_db/{dbcomp}.download_library.done", dbcomp=DBCOMPS)
    output:
        touch("tmp/kraken2_db/build_database.done")
    message: "Build Kraken2 database"
    conda: "ENVS_Kraken2.yaml"
    resources:
        mem_mb = 1500,
        cores = 20
    params:
        dbname = "03-data/refdbs/kraken2_ncbirefseq_universal_240912",
        max_db_size = 95000000000
    threads: 20
    shell:
        """
        kraken2-build --build --threads {threads} --max-db-size {params.max_db_size} --db {params.dbname}
        """

################################################################################
