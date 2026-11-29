# Import libraries
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

# Read dataframe
print("Reading dataframe...")
df = pd.read_csv("../deseq2_SILENCED_vs_CONTROL.csv")   # comma-separated

# Drop genes with no adjusted p-value
df = df.dropna(subset=["padj"]).copy()
df["nlog10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))

# Thresholds
fc_thresh = 1.0
pval_thresh = 0.05 # standard p-value

# Make legend for volcano plot
df["status"] = "Not Significant"
df.loc[(df["log2FoldChange"] >= fc_thresh) & (df["padj"] < pval_thresh), "status"] = "Upregulated"
df.loc[(df["log2FoldChange"] <= -fc_thresh) & (df["padj"] < pval_thresh), "status"] = "Downregulated"

# Create the figure and color code
plt.figure(figsize=(8, 6))
palette = {"Upregulated": "#d62728", "Downregulated": "#1f77b4", "Not Significant": "#7f7f7f"}

sns.scatterplot(
    data=df,
    x="log2FoldChange",
    y="nlog10_padj",
    hue="status",
    palette=palette,
    alpha=0.7,
    edgecolor=None,
    s=12,
)

plt.axhline(-np.log10(pval_thresh), color="black", linestyle="--", linewidth=1)
plt.axvline(fc_thresh, color="black", linestyle="--", linewidth=1)
plt.axvline(-fc_thresh, color="black", linestyle="--", linewidth=1)

# Label genes of interest:

for _, row in df.nsmallest(5, "padj").iterrows():
    plt.text(row["log2FoldChange"], row["nlog10_padj"] + 3, row["gene_name"],
             fontsize=9, ha="center")

# Label TERF2
terf2 = df[df["gene_name"] == "TERF2"].iloc[0]
plt.text(terf2["log2FoldChange"], terf2["nlog10_padj"] + 3, "TERF2",
         fontsize=9, ha="center", fontweight="bold")

# Plot
plt.title("Differential Expression Volcano Plot")
plt.xlabel("log2 Fold Change (SILENCED vs CONTROL)")
plt.ylabel("-log10 Adjusted P-Value")
plt.legend(title="Regulation")
plt.xlim(-4, 4)
plt.tight_layout()
plt.show()
