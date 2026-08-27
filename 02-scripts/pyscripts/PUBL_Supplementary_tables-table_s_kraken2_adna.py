import pandas as pd

k2 = pd.read_csv(snakemake.params.k2, sep="\t")
k2.to_excel(snakemake.output[0], engine="odf", sheet_name="Table S2",
            index=False, startrow=2)

