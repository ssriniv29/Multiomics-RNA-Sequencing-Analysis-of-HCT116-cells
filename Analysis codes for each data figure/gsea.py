import gseapy as gp

print("---------------------------------------------------")
print("Running GSEA...")

# --- Build the ranked gene list (use ALL genes, not just significant ones) ---
rank_df = df_de.dropna(subset=["gene_name", "stat"]).copy()   # 'stat' = Wald statistic from DESeq2
rank_df["gene_name"] = rank_df["gene_name"].astype(str).str.upper()

# One value per gene: keep the entry with the largest absolute statistic
rank_df = (rank_df.reindex(rank_df["stat"].abs().sort_values(ascending=False).index)
                  .drop_duplicates("gene_name"))

rnk = rank_df.set_index("gene_name")["stat"].sort_values(ascending=False)

# --- Pre-ranked GSEA ---
pre_res = gp.prerank(
    rnk=rnk,
    gene_sets="MSigDB_Hallmark_2020",   # or "GO_Biological_Process_2023", "KEGG_2021_Human", or a local .gmt path
    min_size=15,
    max_size=500,
    permutation_num=1000,
    seed=6,
    threads=4,
    outdir="gsea_prerank_results",
    verbose=True,
)

res = pre_res.res2d
print(res[["Term", "NES", "NOM p-val", "FDR q-val"]].head(15))

res["FDR q-val"] = res["FDR q-val"].astype(float).clip(lower=1e-3)
ax = gp.dotplot(res, column="FDR q-val", cutoff=0.25,
                title="GSEA: SILENCED vs CONTROL", figsize=(6, 6))

# Dotplot of significant pathways
gp.dotplot(res, column="FDR q-val", cutoff=0.25, title="GSEA: SILENCED vs CONTROL",
           figsize=(6, 6), ofname="GSEA_dotplot.png")

# Enrichment curve for the top pathway
top_term = res.sort_values("FDR q-val").iloc[0]["Term"]
pre_res.plot(terms=top_term, ofname="GSEA_top_term.png")
