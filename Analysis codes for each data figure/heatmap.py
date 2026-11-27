
import seaborn as sns

print("Generating heatmap...")

# Read DESeq2 results and select top 50 significant genes
df_de = pd.read_csv(deseq)
top_genes = df_de[df_de["padj"] < 0.05].sort_values("padj").head(50)

# Match genes to count data using gene_id
gene_lookup = dict(zip(df_gc["gene_id"].astype(str), df_gc.index))
matched = top_genes[top_genes["gene_id"].astype(str).isin(gene_lookup)]

rows = [gene_lookup[g] for g in matched["gene_id"].astype(str)]
labels = matched["gene_name"].values

# Extract and normalize counts (CPM)
heatmap_data = X.loc[rows]
heatmap_cpm = heatmap_data.div(X.sum(axis=0), axis=1) * 1e6

# Log2 transformation and gene-wise Z-score
heatmap_log = np.log2(heatmap_cpm + 1)
heatmap_z = heatmap_log.sub(heatmap_log.mean(axis=1), axis=0).div(
    heatmap_log.std(axis=1), axis=0
)
heatmap_z.index = labels

# Order CONTROL samples first, followed by SILENCED
sample_order = sorted(sample_cols, key=lambda s: not s.startswith("CONTROL"))
heatmap_z = heatmap_z[sample_order]

# Plot heatmap
plt.figure(figsize=(12, 10))
sns.heatmap(heatmap_z, cmap="RdBu_r", center=0,vmin=-1.5, vmax=1.5,
            cbar_kws={"label": "Z-score"})

plt.title("Top 50 Differentially Expressed Genes")
plt.xlabel("Samples")
plt.ylabel("Genes")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()

plt.savefig("Heatmap_CONTROL_vs_SILENCED.png", dpi=300)
plt.show()
print("Heatmap generated!")