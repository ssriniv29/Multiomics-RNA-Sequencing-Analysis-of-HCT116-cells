# Import libraries
import argparse
import os
import sys
import numpy as np
import pandas as pd
import yaml
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import gseapy as gp



# Parse configuration file
parser = argparse.ArgumentParser()
parser.add_argument("--config", required=True, help="Path to config.yaml")
args = parser.parse_args()

with open(args.config) as f:
    cfg = yaml.safe_load(f)

for key in ("gene_counts", "deseq2_results", "groups", "volcano", "heatmap"):
    if key not in cfg:
        sys.exit(f"Missing required key in config: '{key}'")

gene_counts = cfg["gene_counts"]
deseq = cfg["deseq2_results"]
run_deseq2 = cfg.get("run_deseq2", True)
min_total_counts = cfg.get("min_total_counts", 10)

# Optional sections (every setting has a default)
in_cfg = cfg.get("input", {})
out_cfg = cfg.get("output", {})
de_cfg = cfg.get("deseq2", {})
col_cfg = cfg.get("deseq2_columns", {})
vol_cfg = cfg["volcano"]
heat_cfg = cfg["heatmap"]
gsea_cfg = cfg.get("gsea", {})

# Input table format
sep = in_cfg.get("sep", "\t")
gene_id_col = in_cfg.get("gene_id_col", "gene_id")
gene_name_col = in_cfg.get("gene_name_col", "gene_name")

# Output settings
output_dir = out_cfg.get("dir", ".")
dpi = out_cfg.get("dpi", 300)
os.makedirs(output_dir, exist_ok=True)


def out(name):
    return os.path.join(output_dir, name)


# Groups (any number >= 2)
group_order = list(cfg["groups"].keys())
if len(group_order) < 2:
    sys.exit("Config must define at least 2 groups.")

# Comparisons: list of [treatment, reference]
if cfg.get("comparisons"):
    comparisons = [tuple(c) for c in cfg["comparisons"]]
elif len(group_order) == 2:
    comparisons = [(group_order[1], group_order[0])]   # second group vs first (control)
else:
    sys.exit("More than 2 groups: add a 'comparisons' list to the config, "
             "e.g. comparisons: [[KD_A, CONTROL], [KD_B, CONTROL]] (treatment first).")

for c in comparisons:
    if len(c) != 2 or c[0] == c[1] or any(g not in cfg["groups"] for g in c):
        sys.exit(f"Invalid comparison {list(c)}: need [treatment, reference] "
                 f"using two different groups from {group_order}.")
if len(set(comparisons)) != len(comparisons):
    sys.exit("Duplicate comparisons in config.")


def comp_tag(treat, ctrl):
    return f"{treat}_vs_{ctrl}"


def results_path(treat, ctrl):
    if "{comparison}" in deseq:
        return deseq.replace("{comparison}", comp_tag(treat, ctrl))
    if len(comparisons) > 1:
        sys.exit("With several comparisons, 'deseq2_results' must contain {comparison}, "
                 "e.g. deseq2_{comparison}.csv")
    return deseq


# SRR -> group lookup
srr_to_group = {srr: g for g, ids in cfg["groups"].items() for srr in ids}


def group_name(col):
    """Group a count-table column belongs to (None if not in config).
    If several IDs occur in the name (e.g. SRR1 / SRR10), the longest wins."""
    matches = [srr for srr in srr_to_group if srr in col]
    if not matches:
        return None
    return srr_to_group[max(matches, key=len)]


# ---------------------------------------------------------------------------
# Read counts and keep only the samples listed in the config
# ---------------------------------------------------------------------------
print("Reading dataframe...")
df_gc = pd.read_csv(gene_counts, sep=sep)

for c in (gene_id_col, gene_name_col):
    if c not in df_gc.columns:
        sys.exit(f"Column '{c}' not found in {gene_counts}. Columns: {list(df_gc.columns)[:10]}...")

# Standardize identifier column names internally
df_gc = df_gc.rename(columns={gene_id_col: "gene_id", gene_name_col: "gene_name"})

if df_gc["gene_id"].duplicated().any():
    sys.exit("Duplicate gene IDs found in the count table.")

all_cols = [c for c in df_gc.columns if c not in ("gene_id", "gene_name")]
sample_cols = [c for c in all_cols if group_name(c) is not None]
skipped = [c for c in all_cols if group_name(c) is None]
if skipped:
    print(f"Warning: columns not in config, skipped: {skipped}")

missing = [s for s in srr_to_group if not any(s in c for c in all_cols)]
if missing:
    sys.exit(f"Config IDs not found in count table: {missing}")

# Order samples by group (config order), keeping table order within a group
sample_cols = sorted(sample_cols, key=lambda c: group_order.index(group_name(c)))
sample_names = list(sample_cols)
groups = [group_name(s) for s in sample_names]

for g in group_order:
    n = groups.count(g)
    if n < 2:
        sys.exit(f"Group '{g}' has {n} sample(s); at least 2 per group are required.")

# Sample columns only, as numbers, NaN -> 0
X = df_gc[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
print("Dataframe read!")


# ---------------------------------------------------------------------------
# PCA (log2 CPM + 1) -- all groups together, runs once
# ---------------------------------------------------------------------------
library_sizes = X.sum(axis=0)
X_cpm = X.div(library_sizes, axis=1) * 1000000
X_log = np.log2(X_cpm + 1).T   # samples as rows

print("Running PCA...")
pca = PCA(n_components=2)
scores = pca.fit_transform(X_log)
explained = pca.explained_variance_ratio_
print("PCA finished!")
print(f"explained: {explained}")

plt.figure(figsize=(9, 6))
for g in dict.fromkeys(groups):
    idx = [i for i, x in enumerate(groups) if x == g]
    plt.scatter(scores[idx, 0], scores[idx, 1], label=g, s=65,
                color=cfg.get("colors", {}).get(g))
    for i in idx:
        plt.annotate(sample_names[i], (scores[i, 0], scores[i, 1]),
                     fontsize=7, xytext=(4, 3), textcoords="offset points")

plt.xlabel(f"PC1 ({explained[0]*100:.2f}% variance)")
plt.ylabel(f"PC2 ({explained[1]*100:.2f}% variance)")
plt.title(f"PCA of {' vs '.join(group_order)} Gene Expression (log2 CPM + 1)")
plt.legend(title="Sample group", loc="lower left")
plt.grid(True, linestyle="--", alpha=0.5)
plt.tight_layout()
plt.savefig(out("PCA_all_groups.png"), dpi=dpi)
plt.show()
print("PCA plot generated!")
print("---------------------------------------------------")


# ---------------------------------------------------------------------------
# DESeq2 (PyDESeq2) / loading results
# ---------------------------------------------------------------------------
STD_COLS = ["gene_id", "gene_name", "padj", "log2FoldChange", "stat"]
design_factor = de_cfg.get("design_factor", "condition")
fit_on = de_cfg.get("fit_on", "all")   # "all" = one model on all samples, "pair" = refit per comparison
if fit_on not in ("all", "pair"):
    sys.exit("deseq2.fit_on must be 'all' or 'pair'.")

if run_deseq2:
    gene_names = df_gc.set_index("gene_id")["gene_name"]   # keep for annotation

    # samples x genes, integer counts
    counts_all = (df_gc.set_index("gene_id")[sample_cols]
                       .apply(pd.to_numeric, errors="coerce")
                       .fillna(0)
                       .round()
                       .astype(int)
                       .T)


def fit_deseq(samples):
    """Fit the DESeq2 model on the given samples."""
    sub = counts_all.loc[samples]
    metadata = pd.DataFrame(
        {design_factor: [group_name(s) for s in sub.index]},
        index=sub.index,
    )
    keep = sub.sum(axis=0) >= min_total_counts   # filter low-count genes
    sub = sub.loc[:, keep]
    print(f"Fitting DESeq2 on {len(samples)} samples, {sub.shape[1]} genes kept after filtering")
    dds = DeseqDataSet(
        counts=sub,
        metadata=metadata,
        design=f"~{design_factor}",
        refit_cooks=de_cfg.get("refit_cooks", True),
    )
    dds.deseq2()
    return dds


def get_de(treat, ctrl):
    """Return the DE results table for one comparison (computed or loaded)."""
    path = results_path(treat, ctrl)

    if run_deseq2:
        if fit_on == "all":
            dds = dds_all
        else:
            dds = fit_deseq([c for c in sample_cols if group_name(c) in (treat, ctrl)])

        # treatment vs reference
        stats = DeseqStats(dds, contrast=[design_factor, treat, ctrl])
        stats.summary()

        res_de = stats.results_df.copy()
        res_de.index.name = "gene_id"
        res_de["gene_name"] = gene_names.reindex(res_de.index)
        res_de = res_de.sort_values("padj")
        res_de.to_csv(path)

        sig = res_de[(res_de.padj < vol_cfg["padj_thresh"]) &
                     (res_de.log2FoldChange.abs() > vol_cfg["fc_thresh"])]
        print(f"{comp_tag(treat, ctrl)}: {len(sig)} significant genes (saved to {path})")
        return res_de.reset_index()

    print(f"Reading existing results: {path}")
    # Map the column names in your results file onto the internal names
    rename_map = {col_cfg.get(k, k): k for k in STD_COLS}
    df_de = pd.read_csv(path).rename(columns=rename_map)
    absent = [c for c in STD_COLS if c not in df_de.columns]
    if absent:
        sys.exit(f"Results file {path} is missing columns {absent}. "
                 f"Set 'deseq2_columns' in the config to map your column names.")
    return df_de


if run_deseq2 and fit_on == "all":
    print("Running DESeq2...")
    dds_all = fit_deseq(sample_cols)


# ---------------------------------------------------------------------------
# Per-comparison plots: heatmap, volcano, GSEA
# ---------------------------------------------------------------------------
def plot_comparison(treat, ctrl, df_de):
    tag = comp_tag(treat, ctrl)
    print("===================================================")
    print(f"Comparison: {tag}")

    # ---- Heatmap ----
    print("Generating heatmap...")
    top_n = heat_cfg["top_n"]
    heat_padj = heat_cfg.get("padj_thresh", 0.05)
    z_limit = heat_cfg.get("z_limit", 1.5)

    if heat_cfg.get("samples", "compared") == "all":
        hm_cols = list(sample_cols)
    else:   # only the two groups being compared, reference first
        hm_cols = sorted([c for c in sample_cols if group_name(c) in (treat, ctrl)],
                         key=lambda c: group_name(c) != ctrl)

    top_genes = (df_de[df_de["padj"] < heat_padj]
                 .sort_values("padj").head(top_n))

    # Match genes to count data using gene_id
    gene_lookup = dict(zip(df_gc["gene_id"].astype(str), df_gc.index))
    matched = top_genes[top_genes["gene_id"].astype(str).isin(gene_lookup)]
    rows = [gene_lookup[g] for g in matched["gene_id"].astype(str)]
    labels = matched["gene_name"].values

    if not rows:
        print(f"Warning: no genes with padj < {heat_padj}; skipping heatmap for {tag}")
    else:
        heatmap_data = X.loc[rows, hm_cols]
        heatmap_cpm = heatmap_data.div(X[hm_cols].sum(axis=0), axis=1) * 1e6
        heatmap_log = np.log2(heatmap_cpm + 1)
        heatmap_z = heatmap_log.sub(heatmap_log.mean(axis=1), axis=0).div(
            heatmap_log.std(axis=1), axis=0
        )
        heatmap_z.index = labels

        plt.figure(figsize=(12, 10))
        sns.heatmap(heatmap_z, cmap=heat_cfg.get("cmap", "RdBu_r"), center=0,
                    vmin=-z_limit, vmax=z_limit, cbar_kws={"label": "Z-score"})
        plt.title(f"Top {len(rows)} Differentially Expressed Genes ({tag})")
        plt.xlabel("Samples")
        plt.ylabel("Genes")
        plt.xticks(rotation=45, ha="right")
        plt.tight_layout()
        plt.savefig(out(f"Heatmap_{tag}.png"), dpi=dpi)
        plt.show()
        print("Heatmap generated!")

    # ---- Volcano ----
    print("Generating volcano plot...")
    vol = df_de.dropna(subset=["padj"]).copy()
    vol["nlog10_padj"] = -np.log10(vol["padj"].clip(lower=1e-300))

    fc_thresh = vol_cfg["fc_thresh"]
    pval_thresh = vol_cfg["padj_thresh"]

    vol["status"] = "Not Significant"
    vol.loc[(vol["log2FoldChange"] >= fc_thresh) & (vol["padj"] < pval_thresh), "status"] = "Upregulated"
    vol.loc[(vol["log2FoldChange"] <= -fc_thresh) & (vol["padj"] < pval_thresh), "status"] = "Downregulated"

    palette = {"Upregulated": "#d62728", "Downregulated": "#1f77b4", "Not Significant": "#7f7f7f"}
    palette.update(vol_cfg.get("colors", {}))

    plt.figure(figsize=(8, 6))
    sns.scatterplot(data=vol, x="log2FoldChange", y="nlog10_padj", hue="status",
                    palette=palette, alpha=0.7, edgecolor=None, s=12)

    plt.axhline(-np.log10(pval_thresh), color="black", linestyle="--", linewidth=1)
    plt.axvline(fc_thresh, color="black", linestyle="--", linewidth=1)
    plt.axvline(-fc_thresh, color="black", linestyle="--", linewidth=1)

    label_offset = vol_cfg.get("label_offset", 2)

    # Label top genes by adjusted p-value
    for _, row in vol.nsmallest(vol_cfg["top_n_labels"], "padj").iterrows():
        plt.text(row["log2FoldChange"], row["nlog10_padj"] + label_offset, row["gene_name"],
                 fontsize=9, ha="center")

    # Label specific genes from config
    for gene in vol_cfg.get("label_genes", []):
        hit = vol[vol["gene_name"] == gene]
        if hit.empty:
            print(f"Warning: {gene} not found in DESeq2 results for {tag}")
            continue
        r = hit.iloc[0]
        plt.text(r["log2FoldChange"], r["nlog10_padj"] + label_offset, gene,
                 fontsize=9, ha="center", fontweight="bold")

    plt.title(f"Differential Expression Volcano Plot ({tag})")
    plt.xlabel(f"log2 Fold Change ({treat} vs {ctrl})")
    plt.ylabel("-log10 Adjusted P-Value")
    plt.legend(title="Regulation")
    plt.xlim(*vol_cfg.get("xlim", [-4, 4]))
    plt.tight_layout()
    plt.savefig(out(f"Volcano_{tag}.png"), dpi=dpi)
    plt.show()
    print("Volcano plot generated!")

    # ---- GSEA ----
    print("Running GSEA...")

    # Ranked list uses ALL genes (Wald statistic from DESeq2)
    rank_df = df_de.dropna(subset=["gene_name", "stat"]).copy()
    rank_df["gene_name"] = rank_df["gene_name"].astype(str)
    if gsea_cfg.get("uppercase_symbols", True):
        rank_df["gene_name"] = rank_df["gene_name"].str.upper()

    # One value per gene: keep the entry with the largest absolute statistic
    rank_df = (rank_df.reindex(rank_df["stat"].abs().sort_values(ascending=False).index)
                      .drop_duplicates("gene_name"))
    rnk = rank_df.set_index("gene_name")["stat"].sort_values(ascending=False)

    gsea_base = gsea_cfg.get("outdir", out("gsea_prerank_results"))
    gsea_outdir = os.path.join(gsea_base, tag)
    fdr_cutoff = gsea_cfg.get("fdr_cutoff", 0.25)

    pre_res = gp.prerank(
        rnk=rnk,
        gene_sets=gsea_cfg.get("gene_sets", "MSigDB_Hallmark_2020"),
        min_size=gsea_cfg.get("min_size", 15),
        max_size=gsea_cfg.get("max_size", 500),
        permutation_num=gsea_cfg.get("permutations", 1000),
        seed=gsea_cfg.get("seed", 6),
        threads=gsea_cfg.get("threads", 4),
        outdir=gsea_outdir,
        verbose=True,
    )

    gsea_res = pre_res.res2d
    print(gsea_res[["Term", "NES", "NOM p-val", "FDR q-val"]].head(15))

    gsea_res["FDR q-val"] = gsea_res["FDR q-val"].astype(float).clip(lower=1e-3)

    # Dotplot of significant pathways
    dot_path = out(f"GSEA_dotplot_{tag}.png")
    gp.dotplot(gsea_res, column="FDR q-val", cutoff=fdr_cutoff,
               title=f"GSEA: {treat} vs {ctrl}",
               figsize=(6, 6), ofname=dot_path)
    print(f"Saved GSEA dotplot to {dot_path}")

    # Enrichment curve for the top pathway
    top_term = gsea_res.sort_values("FDR q-val").iloc[0]["Term"]
    curve_path = out(f"GSEA_top_term_{tag}.png")
    pre_res.plot(terms=top_term, ofname=curve_path)
    print(f"Saved GSEA enrichment curve for '{top_term}' to {curve_path}")


for treat, ctrl in comparisons:
    plot_comparison(treat, ctrl, get_de(treat, ctrl))

print("All comparisons finished!")