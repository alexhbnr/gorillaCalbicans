## Overview of the folder `02-scripts`

This folder contains all the workflows and scripts that are necessary to conduct the experiments of
this project.

1. `PREP`: Data preparation

  - `PREP_download_from_ENA.Snakefile`: download the raw sequencing data of the ancient DNA samples from ENA.
  - `PREP_download_from_ENA_enrichedSamples.Snakefile`: download the raw sequencing data of the ancient DNA samples enriched for _C. albicans_ from ENA
  - `PREP_run_nfcore_eager_aDNA_samples.Snakefile`: process the raw sequencing data using nf-core/eager to remove adapter sequences, quality filter and remove human DNA.
  - `PREP_run_nfcore_eager_enrichmentSamples.Snakefile`: process the raw sequencing data of the libraries enriched for _C. albicans_ DNA using nf-core/eager
  - `PREP_prepare_HMP_data.Snakefile`: download the sequencing data of 20 individuals from the Human Microbiome Project with paired stool, tongue, and plaque samples from SRA
  - `PREP_prepare_database_Kraken2.Snakefile`: download the reference sequences from NCBI RefSeq and built a Kraken2 database
  - `PREP_NCBIRefSeq_Candida.Snakefile`: download the reference genomes of the genus _Candida_ from NCBI RefSeq that are used for competitive alignment

2. `TAXO`: Taxonomic profiling

  - `TAXO_Kraken2_aDNA_samples.Snakefile`: taxonomically profile the ancient DNA samples with Kraken2

3. `ALGN`: Sequence alignment

  - `ALGN_sam2lca_aDNA_samples.Snakefile`: competitively align the sequencing data of the ancient DNA samples against 10 reference genomes of the genus _Candida_ and taxonomically assign them to a taxon using a LCA algorithm
  - `ALGN_Calbicans_reconstruction.Snakefile`: align the sequencing data of the capture-enriched samples against the reference genome of _C. albicans_ to reconstruct its genome
  - `ALGN_Calbicans_genotyping.Snakefile`: align the paired-end sequencing data of BIT001 and Zape2 against the reference genome of _C. albicans_ following the analysis steps used for the modern _C. albicans_ isolates
  - `ALGN_Calbicans_authentication.Snakefile`: authenticate the presence of ancient DNA in the sequencing data used to reconstruct the _C. albicans_ genomes of BIT001 and Zape2

4. `PUBL`: Publication

  - `PUBL_Figures.Snakefile`: prepare the main figures
  - `PUBL_Supplementary_figures.Snakefile`: prepare the supplementary figures
  - `PUBL_Supplementary_tables.Snakefile`: prepare the supplementary tables
