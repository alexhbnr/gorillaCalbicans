import pandas as pd

(pd.read_csv("01-resources/Calbicans_enrichedsamples.tsv", sep="\t")
 .to_excel("06-figures-tables/table_s07_Calbicans_enriched_sequencing_data.ods", engine="odf", sheet_name="Table S7",
            index=False, startrow=2)
)
