################################################################################
# Project: C. albicans from Gorilla dental calculus
# Part: Taxonomic profiling
# Step: Classify the short-read data of the HMP samples using Kraken2
#
# I will use Kraken2 and a custom database consisting of archaeal, bacterial,
# viral, fungal, unicellular, human, and plant genomes (in total: 35,367
# species) that Maxime downloaded and built for 35-mer in May 2022.
#
# Dependent on:
#   - PREP_prepare_HMP_data.Snakefile
#   - PREP_prepare_database_Kraken2.Snakefile
#
# Alex Hübner
################################################################################

import os

import pandas as pd

#### SAMPLES ###################################################################
hmp_samples = (pd.read_csv("01-resources/hmp_pairedSamples.tsv", sep="\t")
    .rename({'MRN (Subject ID)': 'subject_id',
             'Sequence Read Archive ID': 'sra_id'}, axis=1)
)
# Rename tissue for better filenames
hmp_samples.loc[hmp_samples['tissue'] == "Stool", 'tissue'] = 'stool'
hmp_samples.loc[hmp_samples['tissue'] == "Supragingival plaque", 'tissue'] = 'plaque'
hmp_samples.loc[hmp_samples['tissue'] == "Tongue dorsum", 'tissue'] = 'tongue'
# Sample ids
sample_ids = [f"{s.subject_id}-{s.tissue}"
              for s in hmp_samples.itertuples()]
################################################################################

rule all:
    input:
        "05-results/TAXO_Kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-HMP_samples.tsv"

#### Prepare auxilliary files for assigning taxonomy from ids ##################

rule download_taxdump:
    output:
        "tmp/taxdump.tar.gz"
    message: "Download NCBI taxonomy information"
    params:
        url = "https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz"
    shell:
        """
        wget -O {output} {params.url}
        """

rule extract_ncbi_tax_dumps:
    input:
        "tmp/taxdump.tar.gz"
    output:
        "tmp/taxdump/merged.dmp"
    message: "Extract taxdump files required for taxpasta"
    params:
        dir = "tmp/taxdump"
    shell:
        """
        mkdir -p {params.dir}
        for f in names nodes merged; do
            tar -C {params.dir} -xzf {input} ${{f}}.dmp
        done
        """

################################################################################

#### Screen HMP samples (paired-end data) ######################################

rule kraken2_pairedend:
    output:
        "04-analysis/kraken2/hmp/{sample}_report.txt"
    message: "Classify against ar_bac_plas_vir_hum_fun_plant_uni_vert database using Kraken2: {wildcards.sample}"
    conda: "ENVS_Kraken2.yaml"
    resources:
        mem_mb = 800000
    params:
        pe1 = "03-data/HMP_pairedSamples/{sample}_1.fastq.gz",
        pe2 = "03-data/HMP_pairedSamples/{sample}_2.fastq.gz",
        db = "03-data/refdbs/kraken2_ncbirefseq_universal"
    threads: 16
    shell:
        """
        kraken2 \
            --db {params.db} \
            --threads {threads} \
            --output - \
            --report {output} \
            --confidence 0.15 \
            --use-names \
            --gzip-compressed \
            {params.pe1} {params.pe2}
        """

rule summarise_reports_pe:
    input:
        report = expand("04-analysis/kraken2/hmp/{sample}_report.txt", sample=sample_ids),
        taxdump = "tmp/taxdump/merged.dmp"
    output:
        "04-analysis/kraken2/hmp/kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-hmpsamples.tsv"
    message: "Summarise the Kraken2 reports of the paired HMP samples"
    container: "docker://quay.io/biocontainers/taxpasta:0.6.1--pyhdfd78af_0"
    resources:
        mem_mb = 32000,
    params:
        reports = " ".join([f"04-analysis/kraken2/hmp/{sample}_report.txt" for sample in sample_ids]),
        taxdir = "tmp/taxdump"
    shell:
        """
        taxpasta merge -p kraken2 -o {output} \
            --output-format TSV \
            --wide \
            --add-name --add-rank \
            --add-lineage --add-rank-lineage \
            --taxonomy {params.taxdir} \
            {params.reports}
        """

rule summarise_kraken2_hmp_samples:
    input:
        "04-analysis/kraken2/hmp/kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-hmpsamples.tsv"
    output:
        "05-results/TAXO_Kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-HMP_samples.tsv"
    message: "Prepare the output table for the HMP samples"
    threads: 1
    run:
        # Read table
        tbl = pd.read_csv(input[0],
                          sep="\t")
        tbl_mt = pd.melt(tbl,
                         id_vars=['taxonomy_id', 'name', 'rank', 'lineage', 'rank_lineage'],
                         var_name="sample", value_name="count")

        # Keep only fungal species and summarise the rest at domain
        lineage_cats = []
        for t in tbl_mt.itertuples():
            if t.taxonomy_id == 0:
                lineage_cats.append("unassigned")
            elif not isinstance(t.lineage, float):
                if t.lineage.startswith("cellular organisms;Bacteria"):
                    lineage_cats.append("bacteria")
                elif t.lineage.startswith("cellular organisms;Eukaryota;Fungi"):
                    lineage_cats.append(t.lineage)
                elif t.lineage.startswith("cellular organisms;Eukaryota"):
                    lineage_cats.append("other eukaryota")
                elif t.lineage.startswith("cellular organisms;Archaea"):
                    lineage_cats.append("archaea")
                elif t.lineage.startswith("Viruses"):
                    lineage_cats.append("viruses")
                else:
                    lineage_cats.append("")
            else:
                lineage_cats.append("")
        tbl_mt['lineage_cat'] = lineage_cats
        tbl_mt = tbl_mt.loc[tbl_mt['lineage_cat'] != ""]
        tbl_summary = tbl_mt.groupby(['sample', 'lineage_cat'], as_index=False)['count'].sum()
        tbl_summary['sample'] = tbl_summary['sample'].str.replace("_report", "")
        
        fungi = (tbl_summary.query('lineage_cat.str.contains("Fungi")')
            .groupby(['sample'], as_index=False)['count'].sum()
            .assign(lineage_cat="total fungi")
            .pivot(index="lineage_cat", columns="sample", values="count")
            .reset_index()
        )

        tbl_wide = (pd.concat([tbl_summary.pivot(index="lineage_cat", columns="sample", values="count")
                               .reset_index(),
                               fungi])
            .merge(tbl.iloc[:, list(range(4))], how="left", left_on="lineage_cat", right_on="lineage")
            .query('rank.isin(["strain", "species", "genus", "family"]) or '
                   'rank.isnull()')
        )
        custom_cats = ['unassigned', 'bacteria', 'archaea', 'viruses', 'other eukaryota', 'total fungi']
        taxa = []
        for l in tbl_wide.itertuples():
            if l.lineage_cat in custom_cats:
                taxa.append(l.lineage_cat)
            elif l.rank == "family":
                taxa.append(l.name)
            elif l.rank in ["genus", "species", "strain"]:
                taxa.append(f"    {l.name}")
        tbl_wide['taxon'] = taxa
        tbl_wide['taxon'] = pd.Categorical(tbl_wide['taxon'],
                                           categories=(custom_cats +
                                                       [t for t in taxa if t not in custom_cats]),
                                           ordered=True)

        (tbl_wide.iloc[:, [65] + list(range(1, 61))]
         .sort_values(['taxon'])
         .to_csv(output[0], sep="\t", index=False)
         )

################################################################################
