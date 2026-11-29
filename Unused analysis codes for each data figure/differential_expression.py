import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# Load counts
df = pd.read_csv("../salmon.merged.gene_counts.tsv", sep="\t")
gene_names = df.set_index("gene_id")["gene_name"]   # keep for annotation later
counts = df.drop(columns="gene_name").set_index("gene_id")

# Round integers
counts = counts.round().astype(int)

# Transpose data
counts = counts.T

# ample metadata (index must match counts.index)
metadata = pd.DataFrame(
    {"condition": ["CONTROL"] * 3 + ["SILENCED"] * 3}, # 3 controls, 3 silenced TRF2
    index=counts.index,
)

# Filter low-count genes
keep = counts.sum(axis=0) >= 10
counts = counts.loc[:, keep]

# Fit the model (using the CONTROL as reference level)
dds = DeseqDataSet(
    counts=counts,
    metadata=metadata,
    design="~condition",
    refit_cooks=True,
)
dds.deseq2()

# SILENCED vs CONTROL
stats = DeseqStats(dds, contrast=["condition", "SILENCED", "CONTROL"])
stats.summary()

# Results table
res = stats.results_df
res["gene_name"] = gene_names.reindex(res.index)
res = res.sort_values("padj")
res.to_csv("deseq2_SILENCED_vs_CONTROL.csv")

sig = res[(res.padj < 0.05) & (res.log2FoldChange.abs() > 1)]
print(len(sig), "significant genes")