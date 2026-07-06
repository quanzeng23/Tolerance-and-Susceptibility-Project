###############################################################################
# Combined Reproducible Apple RNA-seq / DESeq2 / PR Gene Pipeline
# - Cleans HTSeq counts (remove "gene:" and convert G1 -> G0)
# - Builds BioMart annotation table: Ensembl -> Entrez + Annotatedfunction
# - Skips annotation regeneration if the file already exists
# - Appends annotations to DESeq2 results
# - Runs PCA (2D + 3D), sample-distance heatmap, top-50 heatmap
# - Runs six DESeq2 contrasts
# - Generates volcano plots with DEG counts
# - Extracts PR genes using R regex logic
# - Builds PR heatmaps:
#     * All PR genes
#     * |log2FC| >= 1 in at least one condition
#     * log2FC >= 1 in at least one condition
#     * log2FC >= 1 AND pvalue < 0.05 in at least one condition
#     * Each heatmap has a masked sister heatmap using pvalue > 0.05
# - Generates PR2 validation plot for MD06G0005800 using DESeq2 results
###############################################################################

options(stringsAsFactors = FALSE)

###############################################################################
# 0. Packages -----------------------------------------------------------------
###############################################################################
pkgs <- c(
  "DESeq2", "tidyverse", "ggrepel", "pheatmap", "RColorBrewer",
  "matrixStats", "apeglm", "biomaRt", "rentrez", "ComplexHeatmap", "circlize",
  "colorspace", "plotly", "htmlwidgets", "readr", "dplyr", "tidyr",
  "stringr", "tibble", "ggplot2"
)

to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) {
  message("Installing missing packages: ", paste(to_install, collapse = ", "))
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  bioc_pkgs <- intersect(to_install, c("DESeq2", "apeglm", "biomaRt", "ComplexHeatmap", "circlize", "colorspace"))
  cran_pkgs <- setdiff(to_install, bioc_pkgs)
  
  if (length(bioc_pkgs) > 0) BiocManager::install(bioc_pkgs, ask = FALSE, update = FALSE)
  if (length(cran_pkgs) > 0) install.packages(cran_pkgs)
}

quiet_library <- function(pkg) {
  suppressWarnings(suppressPackageStartupMessages(
    library(pkg, character.only = TRUE)
  ))
}

quiet_library("DESeq2")
quiet_library("tidyverse")
quiet_library("ggrepel")
quiet_library("pheatmap")
quiet_library("RColorBrewer")
quiet_library("matrixStats")
quiet_library("apeglm")
quiet_library("biomaRt")
quiet_library("rentrez")
quiet_library("ComplexHeatmap")
quiet_library("circlize")
quiet_library("colorspace")
quiet_library("plotly")
quiet_library("htmlwidgets")
quiet_library("readr")
quiet_library("dplyr")
quiet_library("tidyr")
quiet_library("stringr")
quiet_library("tibble")
quiet_library("ggplot2")

###############################################################################
# 1. User paths ---------------------------------------------------------------
###############################################################################
base_dir <- "/media/quanz/8TB_second/James/ReproduceDeseq2"
count_dir <- file.path(base_dir, "HTseq_Counts")
out_base  <- file.path(base_dir, "Deseq2_ReproducingTestOutput")

dir_counts_clean <- file.path(out_base, "01_preprocessed_counts", "cleaned_htseq")
dir_annotation   <- file.path(out_base, "02_annotations")
dir_deseq2       <- file.path(out_base, "03_deseq2")
dir_plots        <- file.path(out_base, "plots")
dir_pca          <- file.path(dir_plots, "PCA")
dir_volcano      <- file.path(dir_plots, "volcano_plots")
dir_heatmaps     <- file.path(dir_plots, "heatmaps")
dir_validation   <- file.path(dir_plots, "validation")
dir_pr           <- file.path(out_base, "04_PR_genes")
dir_tables       <- file.path(out_base, "05_tables")

dirs_to_create <- c(
  out_base, dir_counts_clean, dir_annotation, dir_deseq2,
  dir_plots, dir_pca, dir_volcano, dir_heatmaps, dir_validation,
  dir_pr, dir_tables
)

invisible(lapply(dirs_to_create, dir.create, recursive = TRUE, showWarnings = FALSE))

###############################################################################
# 2. Helpers ------------------------------------------------------------------
###############################################################################
`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

clean_gene_id <- function(x) {
  x <- sub("^gene:", "", x)
  x <- sub("^(MD\\d{2})G1", "\\1G0", x)
  x
}

clean_htseq_file <- function(infile, outfile) {
  dat <- read_tsv(
    infile,
    col_names = c("gene", "count"),
    col_types = cols(gene = col_character(), count = col_character()),
    progress = FALSE,
    show_col_types = FALSE
  )
  
  dat <- dat %>%
    mutate(gene = clean_gene_id(gene))
  
  write_tsv(dat, outfile, col_names = FALSE)
}

safe_first_non_na <- function(x) {
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(NA_character_)
  x[[1]]
}

make_palette <- function(n, pal = "Set2") {
  if (n <= 8) {
    return(RColorBrewer::brewer.pal(max(3, n), pal)[seq_len(n)])
  }
  grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, pal))(n)
}

quiet_call <- function(expr) {
  withCallingHandlers(
    tryCatch(expr, error = function(e) NULL),
    warning = function(w) invokeRestart("muffleWarning"),
    message = function(m) invokeRestart("muffleMessage")
  )
}

###############################################################################
# 3. Clean all HTSeq files into one reproducible directory --------------------
###############################################################################
count_files <- list.files(
  count_dir,
  pattern = "\\.(txt|tsv)$",
  full.names = TRUE,
  recursive = TRUE,
  ignore.case = TRUE
)

if (length(count_files) == 0) {
  stop("No HTSeq files found under: ", count_dir)
}

message("Found ", length(count_files), " HTSeq files.")

sampleTable <- tibble(
  input_path = count_files,
  rel_path   = file.path(
    basename(dirname(count_files)),
    basename(count_files)
  ),
  basename   = basename(count_files),
  sampleName = sub("_htseq.*$", "", basename(count_files))
) %>%
  mutate(
    cultivar = case_when(
      grepl("^E-", sampleName) ~ "Enterprise",
      grepl("^G-", sampleName) ~ "Gala",
      TRUE ~ NA_character_
    ),
    treatment = case_when(
      grepl("-A-", sampleName) ~ "ASM",
      grepl("-B-", sampleName) ~ "BlossomProtect",
      grepl("-M-", sampleName) ~ "Mock",
      TRUE ~ NA_character_
    ),
    rep = suppressWarnings(as.integer(sub(".*-(\\d+)$", "\\1", sampleName))),
    condition = paste(cultivar, treatment, sep = "_")
  ) %>%
  mutate(
    cultivar = factor(cultivar, levels = c("Enterprise", "Gala")),
    treatment = factor(treatment, levels = c("Mock", "ASM", "BlossomProtect")),
    condition = factor(
      condition,
      levels = c(
        "Enterprise_Mock", "Enterprise_ASM", "Enterprise_BlossomProtect",
        "Gala_Mock", "Gala_ASM", "Gala_BlossomProtect"
      )
    )
  )

if (any(is.na(sampleTable$cultivar) | is.na(sampleTable$treatment))) {
  warning("Some sample names could not be parsed cleanly. Check sampleTable.csv.")
}

sampleTable <- sampleTable %>%
  mutate(
    cleanFileName = paste0(sampleName, "_cleaned_htseq.txt"),
    cleanFileName = make.unique(cleanFileName)
  )

write_csv(sampleTable, file.path(dir_tables, "sampleTable.csv"))

for (i in seq_len(nrow(sampleTable))) {
  clean_htseq_file(sampleTable$input_path[i], file.path(dir_counts_clean, sampleTable$cleanFileName[i]))
}

###############################################################################
# 4. DESeq2 dataset from cleaned HTSeq files ----------------------------------
###############################################################################
sampleTable_df <- sampleTable %>%
  select(sampleName, cleanFileName, cultivar, treatment, condition, rep)

sampleTable_df <- as.data.frame(sampleTable_df)
rownames(sampleTable_df) <- sampleTable_df$sampleName

dds <- DESeqDataSetFromHTSeqCount(
  sampleTable = sampleTable_df,
  directory = dir_counts_clean,
  design = ~ condition
)

keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
message("Genes after filtering: ", nrow(dds))

dds <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)
write_csv(
  as.data.frame(norm_counts) %>% rownames_to_column("gene"),
  file.path(dir_tables, "normalized_counts.csv")
)

###############################################################################
# 5. NCBI annotation table ----------------------------------------------------
###############################################################################
all_genes <- rownames(dds)
annotation_cache_file <- file.path(dir_annotation, "Ensembl_to_Entrez_all_genes_Annotated_Functions.csv")

if (file.exists(annotation_cache_file)) {
  message("Using cached annotation file: ", annotation_cache_file)
  annotation_tbl <- read_csv(annotation_cache_file, show_col_types = FALSE)
  
  if (!all(c("ensembl_gene_id", "entrezgene_id", "Annotatedfunction") %in% colnames(annotation_tbl))) {
    stop("Cached annotation file exists but does not have the expected columns.")
  }
} else {
  message("Connecting to Ensembl Plants / BioMart for Entrez mapping, then NCBI for function titles...")
  mart <- useMart(biomart = "plants_mart", host = "https://plants.ensembl.org")
  mart_ds <- useDataset(dataset = "mdgolden_eg_gene", mart = mart)
  
  bm_raw <- getBM(
    attributes = c("ensembl_gene_id", "entrezgene_id"),
    filters = "ensembl_gene_id",
    values = all_genes,
    mart = mart_ds
  )
  
  if (nrow(bm_raw) == 0) {
    stop("BioMart returned no rows. Check that your gene IDs match the selected dataset.")
  }
  
  gene_map <- bm_raw %>%
    mutate(entrezgene_id = as.character(entrezgene_id)) %>%
    group_by(ensembl_gene_id) %>%
    summarise(
      entrezgene_id = safe_first_non_na(entrezgene_id),
      .groups = "drop"
    ) %>%
    arrange(ensembl_gene_id)
  
  get_ncbi_function <- function(entrez_id) {
    if (is.na(entrez_id) || entrez_id == "") return(NA_character_)
    
    prot_ids <- quiet_call(
      rentrez::entrez_link(
        dbfrom = "gene",
        id = as.character(entrez_id),
        db = "protein"
      )$links$gene_protein
    )
    
    if (is.null(prot_ids) || length(prot_ids) == 0) return(NA_character_)
    
    prot_title <- quiet_call(
      as.character(rentrez::entrez_summary(db = "protein", id = prot_ids[1])$title)
    )
    
    if (is.null(prot_title) || length(prot_title) == 0) return(NA_character_)
    if (is.na(prot_title) || prot_title == "") return(NA_character_)
    prot_title
  }
  
  unique_entrez <- gene_map %>%
    filter(!is.na(entrezgene_id) & entrezgene_id != "") %>%
    distinct(entrezgene_id) %>%
    pull(entrezgene_id)
  
  message("Fetching NCBI protein titles for ", length(unique_entrez), " Entrez IDs...")
  
  entrez_to_func <- tibble(
    entrezgene_id = unique_entrez,
    Annotatedfunction = suppressWarnings(
      vapply(unique_entrez, get_ncbi_function, character(1))
    )
  )
  
  annotation_tbl <- gene_map %>%
    left_join(entrez_to_func, by = "entrezgene_id") %>%
    mutate(
      Annotatedfunction = if_else(
        is.na(Annotatedfunction) | Annotatedfunction == "",
        NA_character_,
        Annotatedfunction
      )
    )
  
  write_csv(annotation_tbl, annotation_cache_file)
}

###############################################################################
# 6. PCA, 3D PCA, sample-distance heatmap, top-50 heatmap ---------------------
###############################################################################
vsd <- vst(dds, blind = TRUE)

ntop <- 5000
rv <- matrixStats::rowVars(assay(vsd))
top_idx <- order(rv, decreasing = TRUE)[seq_len(min(ntop, length(rv)))]
mat_top <- assay(vsd)[top_idx, , drop = FALSE]

pca_res <- prcomp(t(mat_top), center = TRUE, scale. = FALSE)
percentVar <- (pca_res$sdev^2) / sum(pca_res$sdev^2)

pca_df <- as.data.frame(pca_res$x) %>%
  rownames_to_column("sampleName") %>%
  left_join(sampleTable, by = "sampleName")

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = treatment, shape = cultivar)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = sampleName), max.overlaps = 30) +
  labs(
    title = paste0("PCA (top ", ntop, " most variable genes)"),
    x = paste0("PC1: ", round(percentVar[1] * 100, 2), "% variance"),
    y = paste0("PC2: ", round(percentVar[2] * 100, 2), "% variance")
  ) +
  theme_minimal(base_size = 14)

ggsave(file.path(dir_pca, "PCA_top5000_2D.pdf"), p_pca, width = 8, height = 6)
ggsave(file.path(dir_pca, "PCA_top5000_2D.png"), p_pca, width = 8, height = 6, dpi = 300)

if (ncol(pca_res$x) >= 3) {
  p_pca3d <- plot_ly(
    data = pca_df,
    x = ~PC1, y = ~PC2, z = ~PC3,
    color = ~treatment, symbol = ~cultivar,
    text = ~sampleName,
    type = "scatter3d",
    mode = "markers",
    marker = list(size = 6)
  ) %>%
    layout(
      title = paste0("3D PCA (top ", ntop, " most variable genes)"),
      scene = list(
        xaxis = list(title = paste0("PC1: ", round(percentVar[1] * 100, 2), "%")),
        yaxis = list(title = paste0("PC2: ", round(percentVar[2] * 100, 2), "%")),
        zaxis = list(title = paste0("PC3: ", round(percentVar[3] * 100, 2), "%"))
      )
    )
  
  htmlwidgets::saveWidget(
    p_pca3d,
    file = file.path(dir_pca, "PCA_top5000_3D.html"),
    selfcontained = TRUE
  )
}

sampleDists <- dist(t(assay(vsd)))
sampleDistMat <- as.matrix(sampleDists)
rownames(sampleDistMat) <- colnames(sampleDistMat) <- colnames(vsd)

annotation_col <- data.frame(
  Cultivar = sampleTable_df$cultivar,
  Treatment = sampleTable_df$treatment
)
rownames(annotation_col) <- sampleTable_df$sampleName

pheatmap::pheatmap(
  sampleDistMat,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  annotation_col = annotation_col,
  filename = file.path(dir_heatmaps, "sampleDistance_heatmap.pdf"),
  width = 8,
  height = 6
)

topN_heat <- 50
top50_idx <- order(rv, decreasing = TRUE)[seq_len(min(topN_heat, length(rv)))]
mat_top50 <- assay(vsd)[top50_idx, , drop = FALSE]
row_z <- t(scale(t(mat_top50)))
rownames(row_z) <- rownames(mat_top50)

pheatmap::pheatmap(
  row_z,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_col = annotation_col,
  show_rownames = FALSE,
  filename = file.path(dir_heatmaps, "heatmap_top50_unbiased.pdf"),
  width = 8,
  height = 10
)

###############################################################################
# 7. DESeq2 contrasts ---------------------------------------------------------
###############################################################################
run_contrast <- function(dds_subset, contrast_vec, out_prefix) {
  dds_subset <- dds_subset[, colnames(dds_subset) %in% colnames(dds)]
  dds_subset$condition <- droplevels(dds_subset$condition)
  
  dds_subset <- suppressMessages(suppressWarnings(DESeq(dds_subset)))
  res <- suppressMessages(suppressWarnings(results(dds_subset, contrast = contrast_vec, alpha = 0.05)))
  
  res_df <- as.data.frame(res) %>%
    rownames_to_column("gene") %>%
    left_join(annotation_tbl, by = c("gene" = "ensembl_gene_id"))
  
  write_csv(
    res_df,
    file.path(dir_deseq2, paste0("DESeq2_", out_prefix, "_full_results_annotated.csv"))
  )
  
  sig_df <- res_df %>%
    filter(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1)
  
  write_csv(
    sig_df,
    file.path(dir_deseq2, paste0("DESeq2_", out_prefix, "_sig_annotated.csv"))
  )
  
  tibble(
    contrast = out_prefix,
    up = sum(res_df$log2FoldChange > 0 & res_df$padj < 0.05, na.rm = TRUE),
    down = sum(res_df$log2FoldChange < 0 & res_df$padj < 0.05, na.rm = TRUE),
    total_DE = sum(res_df$padj < 0.05, na.rm = TRUE),
    tested = sum(!is.na(res_df$padj))
  ) %>%
    write_csv(file.path(dir_deseq2, paste0("DESeq2_", out_prefix, "_summary.csv")))
  
  list(full = res_df, sig = sig_df)
}

dds_ent <- dds[, dds$cultivar == "Enterprise"]
dds_ent$condition <- droplevels(dds_ent$condition)

res_ent_A <- run_contrast(
  dds_ent,
  c("condition", "Enterprise_ASM", "Enterprise_Mock"),
  "Enterprise_ASM_vs_Mock"
)

res_ent_B <- run_contrast(
  dds_ent,
  c("condition", "Enterprise_BlossomProtect", "Enterprise_Mock"),
  "Enterprise_BlossomProtect_vs_Mock"
)

dds_gala <- dds[, dds$cultivar == "Gala"]
dds_gala$condition <- droplevels(dds_gala$condition)

res_gala_A <- run_contrast(
  dds_gala,
  c("condition", "Gala_ASM", "Gala_Mock"),
  "Gala_ASM_vs_Mock"
)

res_gala_B <- run_contrast(
  dds_gala,
  c("condition", "Gala_BlossomProtect", "Gala_Mock"),
  "Gala_BlossomProtect_vs_Mock"
)

dds_cross_em_gm <- dds[, dds$condition %in% c("Enterprise_Mock", "Gala_Mock")]
dds_cross_em_gm$condition <- droplevels(dds_cross_em_gm$condition)

res_em_vs_gm <- run_contrast(
  dds_cross_em_gm,
  c("condition", "Enterprise_Mock", "Gala_Mock"),
  "EnterpriseMock_vs_GalaMock"
)

dds_cross_gm_em <- dds[, dds$condition %in% c("Enterprise_Mock", "Gala_Mock")]
dds_cross_gm_em$condition <- droplevels(dds_cross_gm_em$condition)

res_gm_vs_em <- run_contrast(
  dds_cross_gm_em,
  c("condition", "Gala_Mock", "Enterprise_Mock"),
  "GalaMock_vs_EnterpriseMock"
)

###############################################################################
# 8. DEG summary table --------------------------------------------------------
###############################################################################
summary_df <- bind_rows(
  read_csv(file.path(dir_deseq2, "DESeq2_Enterprise_ASM_vs_Mock_summary.csv"), show_col_types = FALSE),
  read_csv(file.path(dir_deseq2, "DESeq2_Enterprise_BlossomProtect_vs_Mock_summary.csv"), show_col_types = FALSE),
  read_csv(file.path(dir_deseq2, "DESeq2_Gala_ASM_vs_Mock_summary.csv"), show_col_types = FALSE),
  read_csv(file.path(dir_deseq2, "DESeq2_Gala_BlossomProtect_vs_Mock_summary.csv"), show_col_types = FALSE),
  read_csv(file.path(dir_deseq2, "DESeq2_EnterpriseMock_vs_GalaMock_summary.csv"), show_col_types = FALSE),
  read_csv(file.path(dir_deseq2, "DESeq2_GalaMock_vs_EnterpriseMock_summary.csv"), show_col_types = FALSE)
)

write_csv(summary_df, file.path(dir_deseq2, "DEG_Summary.csv"))

###############################################################################
# 9. Volcano plots ------------------------------------------------------------
###############################################################################
plot_volcano <- function(res_df, contrast_name, outdir, lfc_thresh = 1, padj_thresh = 0.05) {
  df <- res_df %>%
    filter(!is.na(log2FoldChange)) %>%
    mutate(
      padj_plot = ifelse(is.na(padj), 1, pmax(padj, .Machine$double.xmin)),
      category = case_when(
        !is.na(padj) & padj < padj_thresh & log2FoldChange > lfc_thresh ~ "Upregulated",
        !is.na(padj) & padj < padj_thresh & log2FoldChange < -lfc_thresh ~ "Downregulated",
        !is.na(padj) & padj < padj_thresh & abs(log2FoldChange) <= lfc_thresh ~ "Significant_Not_DE",
        TRUE ~ "NotSignificant"
      )
    )
  
  df$category <- factor(
    df$category,
    levels = c("Upregulated", "Downregulated", "Significant_Not_DE", "NotSignificant")
  )
  
  counts <- table(df$category)
  legend_labels <- c(
    paste0("Upregulated: ", as.integer(counts["Upregulated"] %||% 0)),
    paste0("Downregulated: ", as.integer(counts["Downregulated"] %||% 0)),
    paste0("Significant_Not_DE: ", as.integer(counts["Significant_Not_DE"] %||% 0)),
    paste0("NotSignificant: ", as.integer(counts["NotSignificant"] %||% 0))
  )
  
  color_map <- c(
    "Upregulated" = "red",
    "Downregulated" = "blue",
    "Significant_Not_DE" = "black",
    "NotSignificant" = "grey"
  )
  
  alpha_map <- c(
    "Upregulated" = 1,
    "Downregulated" = 1,
    "Significant_Not_DE" = 0.15,
    "NotSignificant" = 0.08
  )
  
  p <- ggplot(df, aes(x = log2FoldChange, y = -log10(padj_plot), color = category, alpha = category)) +
    geom_point(size = 1.2, na.rm = TRUE) +
    scale_color_manual(values = color_map, labels = legend_labels) +
    scale_alpha_manual(values = alpha_map, guide = "none") +
    geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), linetype = "dashed") +
    geom_hline(yintercept = -log10(padj_thresh), linetype = "dashed") +
    labs(
      title = contrast_name,
      x = "log2 Fold Change",
      y = "-log10(padj)"
    ) +
    theme_minimal(base_size = 13) +
    theme(legend.title = element_blank())
  
  ggsave(file.path(outdir, paste0("Volcano_", contrast_name, ".pdf")), p, width = 7, height = 6)
  ggsave(file.path(outdir, paste0("Volcano_", contrast_name, ".png")), p, width = 7, height = 6, dpi = 300)
}

res_files <- list.files(dir_deseq2, pattern = "_full_results_annotated\\.csv$", full.names = TRUE)
for (f in res_files) {
  contrast_name <- sub("^DESeq2_(.*)_full_results_annotated\\.csv$", "\\1", basename(f))
  res_df <- read_csv(f, show_col_types = FALSE)
  plot_volcano(res_df, contrast_name, dir_volcano)
}

###############################################################################
# 10. PR gene extraction (R regex logic) -------------------------------------
###############################################################################
pr_patterns <- list(
  "PR-1"  = "(?i)pathogenesis[- ]related protein(?: 1A| 1| PR-1)?(?:-like)?",
  "PR-2"  = "(?i)(endo-1,3;1,4-beta-D-glucanase(?:-like)?|glucan endo-1,3-beta(?:-D)?-glucosidase(?:\\s+(?:GI|[1-9]|1[0-4]))?(?:-like)?|probable glucan endo-1,3-beta-glucosidase(?:\\s+(?:A6|BG4|BG5))?)",
  "PR-3"  = "(?i)(endochitinase(?:\\s+(?:A|EP3))?(?:-like)?|chitinase(?:\\s+\\d+)?(?:-like)?)",
  "PR-4"  = "(?i)(pathogenesis[- ]related(?:\\s+leaf)?\\s+protein(?:\\s+(?:PR-4B|PR-4|4))?(?:-like)?|chitinase-like\\s+protein(?:\\s+\\S+)?)",
  "PR-5"  = "(?i)(thaumatin-like\\s+protein(?:\\s+\\S+)?(?:-like)?|pathogenesis-related\\s+thaumatin-like\\s+protein(?:\\s+\\d+(?:\\.\\d+)?)?)",
  "PR-6"  = "(?i)(cysteine\\s+proteinase\\s+inhibitor|proteinase\\s+inhibitor)(?:\\s+(?:1|5|6|B))?(?:-like)?",
  "PR-7"  = "(?i)subtilisin-like\\s+(?:protease|serine-protease)\\s+(?:3|S(?:\\s+isoform\\s+X\\d+)?|SBT(?:1\\.(?:1|2|3|4|6|7|8|9)|2\\.(?:2|5)|3(?:\\.11|\\.5)?|4(?:\\.4|\\.6|\\.14)?|5(?:\\.3|\\.4|\\.6)?|6\\.1))",
  "PR-8"  = "(?i)acidic endochitinase",
  "PR-9"  = "(?i)(protein OVEREXPRESSOR OF CATIONIC PEROXIDASE(?:\\s+\\d+)?|lignin-forming anionic peroxidase(?:-like)?|cationic peroxidase(?:\\s+\\d+)?(?:-like)?|probable peroxidase 26|peroxidase(?:\\s+(?:3|4|5|6|7|9|10|11|12|16|17|18|19|21|24|25|29|41|42|43|47|51|55|57|63|64|66|A2|N1?|P7|RIP1))?(?:-like)?)",
  "PR-10" = "(?i)(major allergen(?:\\s+Mal\\s+d\\s+1|\\s+Pru\\s+ar\\s+1)(?:-like)?|major strawberry allergen\\s+Fra\\s+a\\s+1(?:\\.\\d+)?(?:-\\d+)?(?:-like)?)",
  "PR-11" = "(?i)class V chitinase(?:\\s+CHIT5a)?(?:-like)?",
  "PR-12" = "(?i)(defensin\\s+Ec-AMP-D2(?:-like)?|defensin\\s+Tk-AMP-D1\\.1-like|defensin-like\\s+protein\\s+\\d+)",
  "PR-14" = "(?i)(lipid transfer protein|non-specific lipid[- ]transfer protein(?:\\s+GPI-anchored)?(?:\\s+\\d+)?(?:-like)?(?:\\s+isoform\\s+X\\d+)?|non-specific lipid-transfer protein(?:\\s+\\d+)?(?:-like)?(?:\\s+isoform\\s+X\\d+)?)",
  "PR-16" = "(?i)(putative\\s+)?germin(?:-like\\s+protein(?:\\s+(?:subfamily\\s+\\d+\\s+member\\s+\\d+|\\d+-\\d+|\\d+))?)"
)

annot_for_pr <- annotation_tbl %>%
  filter(!is.na(Annotatedfunction) & Annotatedfunction != "")

pr_hits_all <- list()

for (nm in names(pr_patterns)) {
  hit_df <- annot_for_pr %>%
    filter(str_detect(Annotatedfunction, regex(pr_patterns[[nm]], ignore_case = FALSE))) %>%
    mutate(PR_class = nm)
  
  write_csv(hit_df, file.path(dir_pr, paste0(nm, "_hits.csv")))
  pr_hits_all[[nm]] <- hit_df
}

pr_hits_combined <- bind_rows(pr_hits_all) %>%
  distinct(ensembl_gene_id, .keep_all = TRUE)

write_csv(pr_hits_combined, file.path(dir_pr, "all_PR_hits_combined.csv"))

###############################################################################
# 11. Build PR heatmap input table -------------------------------------------
###############################################################################
pr_wide <- pr_hits_combined %>%
  select(ensembl_gene_id, Annotatedfunction, PR_class, entrezgene_id) %>%
  distinct() %>%
  rename(GeneID = ensembl_gene_id)

extract_fc_stats <- function(res_df, prefix) {
  res_df %>%
    select(gene, log2FoldChange, pvalue, padj) %>%
    rename(
      !!paste0("log2FC_", prefix) := log2FoldChange,
      !!paste0("pvalue_", prefix) := pvalue,
      !!paste0("padj_", prefix) := padj
    )
}

pr_wide <- pr_wide %>%
  left_join(extract_fc_stats(res_ent_A$full, "Ent_ASMvMock"), by = c("GeneID" = "gene")) %>%
  left_join(extract_fc_stats(res_ent_B$full, "Ent_BPvMock"), by = c("GeneID" = "gene")) %>%
  left_join(extract_fc_stats(res_gala_A$full, "Gala_ASMvMock"), by = c("GeneID" = "gene")) %>%
  left_join(extract_fc_stats(res_gala_B$full, "Gala_BPvMock"), by = c("GeneID" = "gene"))

write_tsv(pr_wide, file.path(dir_pr, "PRgenes_heatmap_input.tsv"))

###############################################################################
# 12. PR heatmaps -------------------------------------------------------------
###############################################################################
log2fc_cols <- c(
  "log2FC_Ent_ASMvMock",
  "log2FC_Ent_BPvMock",
  "log2FC_Gala_ASMvMock",
  "log2FC_Gala_BPvMock"
)

pvalue_cols <- c(
  "pvalue_Ent_ASMvMock",
  "pvalue_Ent_BPvMock",
  "pvalue_Gala_ASMvMock",
  "pvalue_Gala_BPvMock"
)

pr_df <- pr_wide %>%
  filter(!is.na(GeneID)) %>%
  distinct(GeneID, .keep_all = TRUE)

row_order <- pr_df %>%
  arrange(desc(.data[["log2FC_Gala_ASMvMock"]])) %>%
  pull(GeneID)

make_pr_heatmap <- function(df_in, filename, mat_override = NULL, na_col = NULL) {
  df_ord <- df_in %>%
    filter(GeneID %in% row_order) %>%
    mutate(GeneID = factor(GeneID, levels = row_order)) %>%
    arrange(GeneID) %>%
    filter(!is.na(GeneID)) %>%
    mutate(GeneID = as.character(GeneID))
  
  if (nrow(df_ord) == 0) return(invisible(NULL))
  
  if (is.null(mat_override)) {
    mat <- df_ord %>%
      select(GeneID, all_of(log2fc_cols)) %>%
      column_to_rownames("GeneID") %>%
      as.matrix()
  } else {
    mat <- mat_override
    df_ord <- df_ord %>%
      filter(GeneID %in% rownames(mat)) %>%
      mutate(GeneID = factor(GeneID, levels = rownames(mat))) %>%
      arrange(GeneID) %>%
      mutate(GeneID = as.character(GeneID))
  }
  
  colnames(mat) <- c("Enterprise_ASM", "Enterprise_BP", "Gala_ASM", "Gala_BP")
  
  fc_col_fun <- circlize::colorRamp2(
    c(-2, 0, 2),
    c("#2166AC", "white", "#B2182B")
  )
  
  class_levels <- unique(df_ord$PR_class)
  class_cols <- setNames(make_palette(length(class_levels), "Set2"), class_levels)
  
  row_ha <- rowAnnotation(
    PR_class = df_ord$PR_class,
    col = list(PR_class = class_cols),
    annotation_name_side = "top"
  )
  
  ht <- Heatmap(
    mat,
    name = "log2FC",
    col = fc_col_fun,
    na_col = na_col,
    left_annotation = row_ha,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    column_names_rot = 45,
    heatmap_legend_param = list(at = c(-2, -1, 0, 1, 2), title = "log2FC")
  )
  
  pdf(file.path(dir_heatmaps, filename), width = 8, height = 10, useDingbats = FALSE)
  draw(ht)
  dev.off()
}

make_pr_masked_sister <- function(df_in, base_stem) {
  if (nrow(df_in) == 0) return(invisible(NULL))
  
  df_ord <- df_in %>%
    filter(GeneID %in% row_order) %>%
    mutate(GeneID = factor(GeneID, levels = row_order)) %>%
    arrange(GeneID) %>%
    filter(!is.na(GeneID)) %>%
    mutate(GeneID = as.character(GeneID))
  
  if (nrow(df_ord) == 0) return(invisible(NULL))
  
  mat_fc <- df_ord %>%
    select(GeneID, all_of(log2fc_cols)) %>%
    column_to_rownames("GeneID") %>%
    as.matrix()
  
  mat_pval <- df_ord %>%
    select(GeneID, all_of(pvalue_cols)) %>%
    column_to_rownames("GeneID") %>%
    as.matrix()
  
  mat_fc[is.na(mat_pval) | mat_pval > 0.05] <- NA
  
  make_pr_heatmap(
    df_in,
    paste0("PR_Heatmap_", base_stem, "_orderedBy_GalaASM_withPValueMasking.pdf"),
    mat_override = mat_fc,
    na_col = "yellow"
  )
}

save_pr_heatmap_pair <- function(df_in, base_stem) {
  if (nrow(df_in) == 0) return(invisible(NULL))
  
  make_pr_heatmap(
    df_in,
    paste0("PR_Heatmap_", base_stem, "_orderedBy_GalaASM.pdf"),
    na_col = NULL
  )
  
  make_pr_masked_sister(df_in, base_stem)
}

# 1) All PR genes + masked sister
save_pr_heatmap_pair(
  pr_df,
  "AllGenes"
)

# 2) PR genes with |log2FC| >= 1 in at least one condition + masked sister
pr_de_any <- pr_df %>%
  filter(rowSums(abs(select(., all_of(log2fc_cols))) >= 1, na.rm = TRUE) > 0)

save_pr_heatmap_pair(
  pr_de_any,
  "DE_anyCondition_absLog2FC_ge1"
)

# 3) PR genes with log2FC >= 1 in at least one condition + masked sister
pr_up_any <- pr_df %>%
  filter(rowSums(as.matrix(select(., all_of(log2fc_cols))) >= 1, na.rm = TRUE) > 0)

save_pr_heatmap_pair(
  pr_up_any,
  "Upregulated_anyCondition_log2FC_ge1"
)

# 4) PR genes with log2FC >= 1 AND pvalue < 0.05 in at least one condition + masked sister
pr_up_sig_any <- pr_df %>%
  filter(
    rowSums(
      (as.matrix(select(., all_of(log2fc_cols))) >= 1) &
        (as.matrix(select(., all_of(pvalue_cols))) < 0.05),
      na.rm = TRUE
    ) > 0
  )

save_pr_heatmap_pair(
  pr_up_sig_any,
  "Upregulated_Significant_anyCondition_log2FC_ge1_pvalue_lt0.05"
)

###############################################################################
# 13. PR2 validation plot (MD06G0005800) -------------------------------------
###############################################################################
target_gene <- "MD06G0005800"

get_gene_row <- function(res_obj, gene_id) {
  res_obj %>% filter(gene == gene_id) %>% slice(1)
}

gene_rows <- list(
  Enterprise_Mock = tibble(Treatment = "Mock",         Cultivar = "Enterprise", Relative_Expression = 1, padj = NA_real_),
  Enterprise_A    = {
    r <- get_gene_row(res_ent_A$full, target_gene)
    tibble(Treatment = "ASM", Cultivar = "Enterprise",
           Relative_Expression = 2^(r$log2FoldChange %||% NA_real_),
           padj = r$padj %||% NA_real_)
  },
  Enterprise_B    = {
    r <- get_gene_row(res_ent_B$full, target_gene)
    tibble(Treatment = "BlossomProtect", Cultivar = "Enterprise",
           Relative_Expression = 2^(r$log2FoldChange %||% NA_real_),
           padj = r$padj %||% NA_real_)
  },
  Gala_Mock = tibble(Treatment = "Mock", Cultivar = "Gala", Relative_Expression = 1, padj = NA_real_),
  Gala_A    = {
    r <- get_gene_row(res_gala_A$full, target_gene)
    tibble(Treatment = "ASM", Cultivar = "Gala",
           Relative_Expression = 2^(r$log2FoldChange %||% NA_real_),
           padj = r$padj %||% NA_real_)
  },
  Gala_B    = {
    r <- get_gene_row(res_gala_B$full, target_gene)
    tibble(Treatment = "BlossomProtect", Cultivar = "Gala",
           Relative_Expression = 2^(r$log2FoldChange %||% NA_real_),
           padj = r$padj %||% NA_real_)
  }
)

val_df <- bind_rows(gene_rows) %>%
  mutate(
    Treatment = factor(Treatment, levels = c("Mock", "BlossomProtect", "ASM")),
    Cultivar = factor(Cultivar, levels = c("Enterprise", "Gala"))
  )

val_df <- val_df %>%
  group_by(Cultivar) %>%
  mutate(
    .group = case_when(
      Treatment == "Mock" ~ "a",
      !is.na(padj) & padj < 0.05 ~ "b",
      TRUE ~ "a"
    ),
    y_pos = Relative_Expression * 1.1
  ) %>%
  ungroup()

color_palette <- make_palette(nlevels(val_df$Treatment), "Set2")
names(color_palette) <- levels(val_df$Treatment)

p_val <- ggplot(val_df, aes(x = Treatment, y = Relative_Expression, fill = Treatment)) +
  geom_col(width = 0.7, color = "black") +
  geom_text(aes(y = y_pos, label = .group), size = 6, family = "Helvetica") +
  facet_wrap(~ Cultivar, nrow = 1, strip.position = "bottom") +
  scale_fill_manual(values = color_palette) +
  labs(
    title = paste0("PR2 / ", target_gene, " RNA-seq Validation"),
    y = "Relative Expression (Normalized to Mock = 1)",
    x = "Treatment"
  ) +
  theme_minimal(base_family = "Helvetica") +
  theme(
    strip.text = element_text(size = 16, face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.position = "top",
    axis.text.x = element_text(size = 12, colour = "black"),
    axis.text.y = element_text(size = 12, colour = "black"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    panel.border = element_rect(linewidth = 1, fill = NA, color = "black")
  )

ggsave(file.path(dir_validation, "PR2_MD06G0005800_RNAseq_Validation.pdf"), p_val, width = 14, height = 8)
ggsave(file.path(dir_validation, "PR2_MD06G0005800_RNAseq_Validation.png"), p_val, width = 14, height = 8, dpi = 300)

###############################################################################
# 14. Final messages ----------------------------------------------------------
###############################################################################
message("Done.")
message("Cleaned counts: ", dir_counts_clean)
message("Annotations: ", dir_annotation)
message("DESeq2 outputs: ", dir_deseq2)
message("Plots: ", dir_plots)
message("PR genes: ", dir_pr)
message("Tables: ", dir_tables)
###############################################################################