import pandas as pd

info = (pd.read_csv(snakemake.params.info, sep="\t")
        .rename({'MRN (Subject ID)': 'subject_id'})
)
info['tissue_id'] = ""
info.loc[info['tissue'] == "Stool", 'tissue_id'] = 'stool'
info.loc[info['tissue'] == "Supragingival plaque", 'tissue_id'] = 'plaque'
info.loc[info['tissue'] == "Tongue dorsum", 'tissue_id'] = 'tongue'
# Generate sample dict
sample_ids = []
for s in info.itertuples():
    sample_ids.append(f"{s._1}-{s.tissue_id}")
info['sample'] = sample_ids

nreads = (pd.read_csv(snakemake.params.nreads, sep="\t")
          .rename({'nReads': 'Reads available for analysis'}, axis=1)
)

tbl = (info.merge(nreads, how="left", on = "sample")
 .drop(['tissue_id'], axis=1)
 .iloc[:, [8, 9] + list(range(8))]
 .to_excel(snakemake.output[0], engine="odf", sheet_name="Table S3",
           index=False, startrow=2)
)
