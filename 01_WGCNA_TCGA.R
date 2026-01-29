################################################################################
# Functional enrichment (GO + Pathways) for a selected WGCNA module
# TCGA bulk RNA-seq (e.g., STAD) — GitHub-ready add-on script
#
# Requires:
#   - WGCNA module assignments: 02_gene_module_assignments.csv (gene, module)
#   - Background gene universe: all genes used in WGCNA (recommended)
#
# Outputs:
#   - GO BP/MF/CC enrichment tables + dotplots
#   - KEGG + Reactome enrichment tables + dotplots
#   - Optional: cnetplot for top terms
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(ggplot2)

  library(clusterProfiler)
  library(org.Hs.eg.db)

  library(msigdbr)
  library(enrichplot)

  # Reactome
  library(ReactomePA)
})

# -----------------------------
# 1) Inputs / parameters
# -----------------------------
outdir <- "/home/sugandh/Desktop/Cancer_Project/STAD_WGCNA/WGCNA_out"
module_assign_path <- file.path(outdir, "02_gene_module_assignments.csv")

# Choose ONE module color/name from module_assignments.csv (e.g., "turquoise")
MODULE_OF_INTEREST <- "turquoise"

# Enrichment settings
PADJ_CUTOFF <- 0.05
QVALUE_CUTOFF <- 0.05
SHOW_N <- 20

enrich_dir <- file.path(outdir, "enrichment", paste0("module_", MODULE_OF_INTEREST))
dir.create(enrich_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# 2) Load module assignments
# -----------------------------
mod_df <- readr::read_csv(module_assign_path, show_col_types = FALSE)
stopifnot(all(c("gene", "module") %in% colnames(mod_df)))

module_genes <- mod_df %>%
  filter(module == MODULE_OF_INTEREST) %>%
  pull(gene) %>%
  unique()

gene_universe <- mod_df$gene %>% unique()

message("Module: ", MODULE_OF_INTEREST)
message("N module genes: ", length(module_genes))
message("N universe genes: ", length(gene_universe))

# -----------------------------
# 3) Map SYMBOL -> ENTREZ
# -----------------------------
# NOTE: If your genes are Ensembl IDs, change fromType="ENSEMBL"
gene_map_module <- bitr(module_genes,
                        fromType = "SYMBOL",
                        toType = "ENTREZID",
                        OrgDb = org.Hs.eg.db)

gene_map_universe <- bitr(gene_universe,
                          fromType = "SYMBOL",
                          toType = "ENTREZID",
                          OrgDb = org.Hs.eg.db)

module_entrez <- unique(gene_map_module$ENTREZID)
universe_entrez <- unique(gene_map_universe$ENTREZID)

# -----------------------------
# 4) GO enrichment (BP/MF/CC)
# -----------------------------
run_go <- function(ont) {
  enrichGO(
    gene          = module_entrez,
    universe      = universe_entrez,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = ont,            # "BP", "MF", "CC"
    pAdjustMethod = "BH",
    pvalueCutoff  = PADJ_CUTOFF,
    qvalueCutoff  = QVALUE_CUTOFF,
    readable      = TRUE
  )
}

ego_bp <- run_go("BP")
ego_mf <- run_go("MF")
ego_cc <- run_go("CC")

# Save tables
write.csv(as.data.frame(ego_bp), file.path(enrich_dir, "GO_BP.csv"), row.names = FALSE)
write.csv(as.data.frame(ego_mf), file.path(enrich_dir, "GO_MF.csv"), row.names = FALSE)
write.csv(as.data.frame(ego_cc), file.path(enrich_dir, "GO_CC.csv"), row.names = FALSE)

# Plots
pdf(file.path(enrich_dir, "GO_BP_dotplot.pdf"), width = 9, height = 6)
print(dotplot(ego_bp, showCategory = SHOW_N) + ggtitle(paste0("GO BP — module ", MODULE_OF_INTEREST)))
dev.off()

pdf(file.path(enrich_dir, "GO_MF_dotplot.pdf"), width = 9, height = 6)
print(dotplot(ego_mf, showCategory = SHOW_N) + ggtitle(paste0("GO MF — module ", MODULE_OF_INTEREST)))
dev.off()

pdf(file.path(enrich_dir, "GO_CC_dotplot.pdf"), width = 9, height = 6)
print(dotplot(ego_cc, showCategory = SHOW_N) + ggtitle(paste0("GO CC — module ", MODULE_OF_INTEREST)))
dev.off()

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

