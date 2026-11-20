# Import libraries
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from sklearn.decomposition import PCA

# Create path
print("Reading dataframe...")  # Progress message
df = pd.read_csv("salmon.merged.gene_counts.tsv", sep="\t")

# Read dataframe
sample_cols = df.columns.drop(["gene_id", "gene_name"])
# Every column except gene identifiers is a sample

X = df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
# Keep only sample columns, convert to numbers, replace NaN with zero

print("Dataframe read!")

# Normalize counts using CPM
library_sizes = X.sum(axis=0)
X_cpm = X.div(library_sizes, axis=1) * 1000000
# Divide each gene count by its sample's total counts and multiply by one million

# Log transformation
X_log = np.log2(X_cpm + 1).T
# Apply log2 transformation and transpose so samples are rows

# No gene filtering
# All genes are retained, including genes with zero variance

# Run PCA
print("Running PCA...")
pca = PCA(n_components=2)
scores = pca.fit_transform(X_log)
# Fit the model and return each sample's coordinates on PC1 and PC2

explained = pca.explained_variance_ratio_
# Fraction of total variance captured by each component

print("PCA finished!")
print(f"PCA: {pca}")
print(f"scores: {scores}")
print(f"explained: {explained}")

# Identify sample names
sample_names = list(sample_cols)

# Identify experimental groups
def group_name(s):
    if s.startswith("CONTROL"):
        return "CONTROL"
    if s.startswith("SILENCED"):
        return "SILENCED"
    return s.split("_")[0]

groups = [group_name(s) for s in sample_names]

# Create PCA plot
plt.figure(figsize=(9, 6))

for g in dict.fromkeys(groups):
    idx = [i for i, x in enumerate(groups) if x == g]
    color = "blue" if g == "CONTROL" else "red"
    plt.scatter(
        scores[idx, 0],
        scores[idx, 1],
        label=g,
        s=65
    )

    for i in idx:
        # Label each sample next to its point
        plt.annotate(
            sample_names[i],
            (scores[i, 0], scores[i, 1]),
            fontsize=7,
            xytext=(4, 3),
            textcoords="offset points"
        )

# Create plot labels
plt.xlabel(f"PC1 ({explained[0]*100:.2f}% variance)")
plt.ylabel(f"PC2 ({explained[1]*100:.2f}% variance)")

plt.title("PCA of CONTROL vs SILENCED Gene Expression (log2 CPM + 1)")

plt.legend(title="Sample group", loc="lower left")
plt.grid(True, linestyle="--", alpha=0.5)
plt.tight_layout()

# Save and display plot
plt.savefig("PCA_CONTROL_vs_SILENCED.png", dpi=300)
plt.show()

# Final inspection
print("PCA variance explained:", explained)
print("PCA data dimensions:", X_log.shape)
print("Sample groups:", groups)

#----------------------------------------
# Heatmap Analysis
#----------------------------------------

# Import seaborn
import seaborn as sns

# --------------------------------------------------
# Create heatmap
# --------------------------------------------------

print("Creating heatmap...")

# Log2 transformation
heatmap_data = np.log2(X_cpm + 1)

# Select the 50 most variable genes for visualization
top_genes = heatmap_data.var(axis=1).nlargest(50).index

heatmap_data = heatmap_data.loc[top_genes]

# Standardize gene expression across samples
heatmap_scaled = (
    heatmap_data.sub(heatmap_data.mean(axis=1), axis=0)
    .div(heatmap_data.std(axis=1), axis=0)
)

# Add gene names as row labels
heatmap_scaled.index = df.loc[top_genes, "gene_name"]

# Create heatmap
plt.figure(figsize=(11, 12))

sns.heatmap(
    heatmap_scaled,
    cmap="RdBu_r",
    center=0,
    xticklabels=True,
    yticklabels=True,
    linewidths=0.2,
    cbar_kws={"label": "Z-score"}
)

plt.title("Gene Expression Heatmap (Top 50 Variable Genes)")
plt.xlabel("Samples")
plt.ylabel("Genes")
plt.xticks(rotation=45, ha="right")
plt.yticks(fontsize=7)

plt.tight_layout()

plt.savefig("Gene_Expression_Heatmap.png", dpi=300)
plt.show()

print("Heatmap finished!")