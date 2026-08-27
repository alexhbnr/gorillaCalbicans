import pandas as pd

info = pd.read_csv(snakemake.params.info, sep="\t")
info.to_excel(snakemake.output[0], engine="odf", sheet_name="Table S6",
            index=False, startrow=2)

