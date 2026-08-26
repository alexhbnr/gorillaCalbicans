import numpy as np
import pandas as pd
import pysam

edit_distant_counts = np.zeros(100, dtype=int)
no_ed = 0

for read in pysam.AlignmentFile(snakemake.params.bam, "rb"):
    if not read.is_unmapped or read.mapping_quality >= 23:
        if not read.is_duplicate:
            if read.has_tag("NM"):
                edit_distant_counts[read.get_tag("NM")] += 1
            else:
                no_ed += 1

print("Number of aligned reads without an NM tag: " + str(no_ed))

(pd.DataFrame.from_dict({
    'edit_distance': np.arange(100, dtype=int),
    'count': edit_distant_counts
    })
 .assign(sample=snakemake.wildcards.sample)
 .iloc[:20, [2, 0, 1]]
 .to_csv(snakemake.output[0], sep="\t", index=False)
 )
