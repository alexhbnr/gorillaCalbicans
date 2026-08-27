import pandas as pd

# Read meta data
samples = pd.read_csv(snakemake.params.info, sep="\t")

# Number of reads ready for analysis
nreads = (pd.read_csv(snakemake.params.nreads, sep="\t")
                     .rename({'nReads': 'reads_available_for_analysis'}, axis=1)
)

tbl = (samples.merge(nreads, how="left", left_on="sample_id", right_on="sample")
       .drop(['sample'], axis=1)
       .sort_values(['material', 'sample_id'])
       .iloc[:, [0, 27] + list(range(1, 27))]
)

tbl.to_excel(snakemake.output[0], engine="odf")
