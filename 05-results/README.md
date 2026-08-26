## The overview of the folder `05-results`

This folder contains the results of the analyses of this project.

1. `PREP`: Data preparation

  - `PREP_Nextflow_EAGER_noReads_aDNA_samples.tsv`: the overview of the amount of sequences per ancient DNA sample available for analysis
  - `PREP_pairedHMPdata_nReads.tsv`: the overview of the amount of sequences per HMP sample available for analysis

2. `TAXO`: Taxonomic profiling

  - `TAXO_Kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-aDNA_samples_shotgun.tsv`: the summary of the taxa, with a particular focus on the fungi, identified by Kraken2 in the ancient DNA samples
  - `TAXO_Kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-HMP_samples.tsv`: the summary of the taxa, with a particular focus on the fungi, identified by Kraken2 in the HMP samples

3. `ALGN`: Sequence alignment

  - `ALGN_sam2lca_Candida_aDNA_samples.tsv`: the number of sequences of the ancient DNA samples that could be assigned to different _Candida_ species with a minimum sequence identity of 95% after competitive aligning them
  - `ALGN_ratio_chrM_to_others.tsv`: the ratio of sequences aligning to the mitochondrial genomes to the ones aligning to autosomes
  - `ALGN_CalbicansSC5314_alignment_breadth_depth.tsv`: the breadth and depth per chromosome of the reconstructed _C. albicans_ genomes
  - `ALGN_CalbicansSC5314_alignment_callable_sites.tsv`: the number of sites of the _C. albicans_ SC5314 genome for which at least a single allele was observed 
  - `ALGN_CalbicansSC5314_alignment_nReads.tsv`: the overview of the number of aligned sequences against the _C. albicans_ SC5314 reference genome
