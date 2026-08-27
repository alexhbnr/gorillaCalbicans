import pandas as pd

# Load data
nreads = pd.read_csv(snakemake.params.nreads, sep="\t")
callable_sites = pd.read_csv(snakemake.params.callable_sites, sep="\t")
breadth_depth = pd.read_csv(snakemake.params.breadth_depth, sep="\t")

# Summarise breadth and depth
chr_names = []
for chr in breadth_depth['chr'].values:
    if chr == "Ca22chrM_C_albicans_SC5314":
        chr_names.append("chrM")
    elif chr == "Ca22chrRA_C_albicans_SC5314":
        chr_names.append("chrR")
    else:
        chr_names.append("autosomes")
breadth_depth['chr'] = chr_names

breadth = (breadth_depth.groupby(['sample', 'chr'], as_index=False)['breadth']
 .agg('mean')
 .pivot(index="sample", columns="chr", values="breadth")
 .reset_index()
)
breadth.columns = [f"breadth_{c}" if c != "sample" else c for c in breadth.columns]
depth = (breadth_depth.groupby(['sample', 'chr'], as_index=False)['mean']
 .agg('mean')
 .pivot(index="sample", columns="chr", values="mean")
 .reset_index()
)
depth.columns = [f"meanDepth_{c}" if c != "sample" else c for c in depth.columns]

(nreads
 .merge(callable_sites, how="left", on="sample")
 .merge(breadth, how="left", on="sample")
 .merge(depth, how="left", on="sample")
 .to_excel(snakemake.output[0], engine="odf", sheet_name="Table S8",
            index=False, startrow=2, float_format="%.2f")
)
