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

# Printed results
print("PCA variance explained:", explained)
print("PCA data dimensions:", X_log.shape)
print("Sample groups:", groups)
print("PCA plot generated!")
print("---------------------------------------------------")
