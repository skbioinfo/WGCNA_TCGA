################################################################################
# Functional enrichment (GO + Pathways) for a selected WGCNA module
# TCGA bulk RNA-seq (e.g., STAD) — GitHub-ready add-on script
#
# Requires:
#   - WGCNA module assignments: 02_gene_module_assignments.csv (gene, module)
#   - Background gene universe: all genes used in WGCNA (recommended)
#
# Outputs:
#   - KEGG + Reactome enrichment tables + dotplots
#   - Optional: cnetplot for top terms
################################################################################

# -----------------------------
# 5) KEGG enrichment (Pathways)
# -----------------------------
# KEGG uses organism codes; for human: "hsa"
ekegg <- enrichKEGG(
  gene          = module_entrez,
  universe      = universe_entrez,
  organism      = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff  = PADJ_CUTOFF
)

# Make readable (convert ENTREZ -> SYMBOL)
ekegg <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

write.csv(as.data.frame(ekegg), file.path(enrich_dir, "KEGG.csv"), row.names = FALSE)

pdf(file.path(enrich_dir, "KEGG_dotplot.pdf"), width = 9, height = 6)
print(dotplot(ekegg, showCategory = SHOW_N) + ggtitle(paste0("KEGG — module ", MODULE_OF_INTEREST)))
dev.off()

# -----------------------------
# 6) Reactome enrichment (Pathways)
# -----------------------------
ereact <- enrichPathway(
  gene          = module_entrez,
  universe      = universe_entrez,
  organism      = "human",
  pAdjustMethod = "BH",
  pvalueCutoff  = PADJ_CUTOFF,
  readable      = TRUE
)

write.csv(as.data.frame(ereact), file.path(enrich_dir, "Reactome.csv"), row.names = FALSE)

pdf(file.path(enrich_dir, "Reactome_dotplot.pdf"), width = 9, height = 6)
print(dotplot(ereact, showCategory = SHOW_N) + ggtitle(paste0("Reactome — module ", MODULE_OF_INTEREST)))
dev.off()

# -----------------------------
# 7) Optional: Hallmark / MSigDB enrichment (Pathways)
# -----------------------------
# Useful for publication-ready immune/cancer signaling summaries
msig_h <- msigdbr(species = "Homo sapiens", category = "H") %>%
  dplyr::select(gs_name, entrez_gene) %>%
  distinct()

ehall <- enricher(
  gene          = module_entrez,
  universe      = universe_entrez,
  TERM2GENE     = msig_h,
  pAdjustMethod = "BH",
  pvalueCutoff  = PADJ_CUTOFF
)

write.csv(as.data.frame(ehall), file.path(enrich_dir, "MSigDB_Hallmark.csv"), row.names = FALSE)

pdf(file.path(enrich_dir, "Hallmark_dotplot.pdf"), width = 9, height = 6)
print(dotplot(ehall, showCategory = SHOW_N) + ggtitle(paste0("MSigDB Hallmark — module ", MODULE_OF_INTEREST)))
dev.off()

# -----------------------------
# 8) Optional: network-style plot (cnetplot) for top terms
# -----------------------------
# Can be heavy; use only if results exist.
if (!is.null(ego_bp) && nrow(as.data.frame(ego_bp)) > 0) {
  pdf(file.path(enrich_dir, "GO_BP_cnetplot.pdf"), width = 11, height = 9)
  print(cnetplot(ego_bp, showCategory = min(10, SHOW_N), circular = FALSE))
  dev.off()
}

message("Enrichment complete. Results in: ", enrich_dir)
