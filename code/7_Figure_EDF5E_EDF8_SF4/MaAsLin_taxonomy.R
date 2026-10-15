suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tibble)
  library(phyloseq)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(maaslin3)
})

# ---- 1. Directories & External Phylum Data ----
dir_out_base <- "MaAsLin3"
dir.create(dir_out_base, recursive = TRUE, showWarnings = FALSE)

# set your directory
taxa_info_path <- "taxa_info.xlsx"
if (file.exists(taxa_info_path)) {
  taxa_info <- read_excel(taxa_info_path)
  col_idx <- if ("clade_name" %in% colnames(taxa_info)) "clade_name" else 1
  clades <- as.character(taxa_info[[col_idx]])
} else {
  clades <- character(0)
}

map_phylum <- function(taxa_names, clades_list) {
  sapply(taxa_names, function(tx) {
    if (length(clades_list) == 0) return("Unknown")
    m <- regexpr("SGB\\d+", tx)
    if (m > 0) {
      sgb_id <- regmatches(tx, m)
      idx <- grep(sgb_id, clades_list)
      if (length(idx) > 0) {
        p_match <- regexpr("p__[^|]+", clades_list[idx[1]])
        if (p_match > 0) return(gsub("p__", "", regmatches(clades_list[idx[1]], p_match)))
      }
    }
    parts <- strsplit(tx, "_")[[1]]
    if (length(parts) >= 2) {
      gen_sp <- paste(parts[1], parts[2], sep = "_")
      idx <- grep(gen_sp, clades_list)
      if (length(idx) > 0) {
        p_match <- regexpr("p__[^|]+", clades_list[idx[1]])
        if (p_match > 0) return(gsub("p__", "", regmatches(clades_list[idx[1]], p_match)))
      }
    }
    return("Unknown")
  })
}

prettify_taxa_name <- function(tx, clades_list) {
  if (!grepl("_(SGB\\d+)_\\1$", tx)) return(gsub("_", " ", tx))
  if (length(clades_list) == 0) return(gsub("_", " ", tx))
  sgb_match <- regmatches(tx, regexpr("SGB\\d+", tx))
  clade_line <- NULL
  if (length(sgb_match) > 0) {
    idx <- grep(sgb_match[1], clades_list)
    if (length(idx) > 0) clade_line <- clades_list[idx[1]]
  }
  if (is.null(clade_line)) return(gsub("_", " ", tx))
  levels <- strsplit(clade_line, "\\|")[[1]]
  level_names <- sub("^[a-z]__", "", levels)
  plain_name <- NA
  for (lv in level_names) {
    if (nchar(lv) == 0 || lv == "Bacteria") next
    if (!grepl("[0-9]", lv)) plain_name <- lv
  }
  clean_species <- sub("_(SGB\\d+)_\\1$", "_\\1", tx)
  if (!is.na(plain_name) && plain_name != clean_species) {
    display <- paste0(plain_name, "_", clean_species)
  } else {
    display <- clean_species
  }
  gsub("_", " ", display)
}

# ---- 2. Load data ----
# set your directory
otu_path <- "700otu.csv"
meta_path <- "metadata.xlsx"

otu <- read.csv(otu_path, row.names=1, check.names=FALSE)
meta <- read_excel(meta_path, sheet="metadata")
meta <- as.data.frame(meta)
rownames(meta) <- meta$sample_id

common_samples <- intersect(colnames(otu), rownames(meta))
otu <- otu[, common_samples]
meta <- meta[common_samples, ]

pseq_orig <- phyloseq(otu_table(otu, taxa_are_rows=TRUE), sample_data(meta))

# ---- 3. Analysis (MaAsLin3 + Forest plot) ----
run_analysis <- function(pseq_sub, comparison_name, out_folder, group_col, arg_group1, arg_group2, force_no_dataset=FALSE, include_timepoint=TRUE) {
  cat(sprintf("\n========== Starting %s ==========\n", comparison_name))
  dir_out <- file.path(dir_out_base, out_folder)
  dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
  
  meta_filtered <- as(sample_data(pseq_sub), "data.frame") %>%
    rownames_to_column("sample_id_col")
    
  meta_filtered <- meta_filtered %>%
    filter(!!sym(group_col) %in% c(arg_group1, arg_group2)) %>%
    mutate(
      timepoint_days = as.numeric(timepoint_days),
      log_n_of_reads = log(as.numeric(n_of_reads))
    )
    
  meta_filtered[[group_col]] <- factor(meta_filtered[[group_col]], levels = c(arg_group1, arg_group2))
  meta_filtered$dataset_name <- factor(meta_filtered$dataset_name)
  
  meta_input <- meta_filtered %>%
    dplyr::select(sample_id_col, subject_id, all_of(group_col), dataset_name, timepoint_days, log_n_of_reads) %>%
    column_to_rownames("sample_id_col")
  
  pseq <- prune_samples(rownames(meta_input), pseq_sub)
  otu_final <- as(otu_table(pseq), "matrix")
  if (taxa_are_rows(pseq)) otu_final <- t(otu_final)
  otu_final <- otu_final[rownames(meta_input), , drop = FALSE]
  
  # ---- Global MaAsLin3 ----
  out_dir_maaslin <- file.path(dir_out, "maaslin_global")
  dir.create(out_dir_maaslin, recursive=TRUE, showWarnings=FALSE)
  
  prev_global <- colMeans(otu_final > 0)
  all_taxa_smd <- names(prev_global)[prev_global >= 0.05]
  otu_maaslin <- otu_final[, all_taxa_smd, drop = FALSE]
  
  form_terms <- c("log_n_of_reads")
  if (!force_no_dataset) form_terms <- c("dataset_name", form_terms)
  if (include_timepoint) form_terms <- c(form_terms, "timepoint_days")
  form_terms <- c(form_terms, group_col)
  formula_used <- paste0("~ ", paste(form_terms, collapse = " + "), " + (1|subject_id)")
  
  cat("Running MaAsLin3 with formula:", formula_used, "\n")
  
  maaslin3(
    input_data = otu_maaslin, input_metadata = meta_input, output = out_dir_maaslin,
    formula = formula_used, normalization = "NONE", transform = "LOG", correction = "BH",
    standardize = FALSE, min_abundance = 0.0, min_prevalence = 0.0,
    reference = c(paste0(group_col, ",", arg_group1)),
    save_models = FALSE, evaluate_only = "abundance", max_pngs = 0, warn_prevalence = FALSE, 
    plot_summary_plot = FALSE, plot_associations = FALSE
  )
  
  res_file <- file.path(out_dir_maaslin, "all_results.tsv")
  if (!file.exists(res_file)) {
    cat("Error: No global results file found.\n")
    return(NULL)
  }
  
  tmp_res <- read.table(res_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
  global_maaslin_res <- tmp_res[tmp_res$metadata == group_col, ]
  
  clean_name <- function(x) gsub("[^A-Za-z0-9]", "", as.character(x))
  maaslin_pval_text <- setNames(rep("", length(colnames(otu_final))), colnames(otu_final))
  
  sig_res <- global_maaslin_res %>% filter(!is.na(pval_individual) & pval_individual < 0.05)
  if (nrow(sig_res) == 0) {
    cat("No significant taxa found from MaAsLin3 (P < 0.05) for", comparison_name, "\n")
    return(NULL)
  }
  
  for (i in seq_len(nrow(sig_res))) {
    maaslin_pval_text[clean_name(sig_res$feature[i])] <- sprintf("%.3f", round(sig_res$pval_individual[i], 3))
  }
  
  # ---- Row ordering (UP / DOWN based on MaAsLin3 coef) ----
  target_taxa <- sig_res$feature
  up_taxa   <- target_taxa[sig_res$coef > 0]
  down_taxa <- target_taxa[sig_res$coef <= 0]
  row_order <- c(up_taxa, down_taxa)
  row_order <- intersect(row_order, colnames(otu_final))

  prev_hm    <- colMeans(otu_final[, row_order, drop = FALSE] > 0) * 100
  phylum_raw <- map_phylum(row_order, clades)
  phylum_raw[is.na(phylum_raw) | phylum_raw == ""] <- "Unknown"

  pval_labels <- character(length(row_order))
  for (i in seq_along(row_order)) {
    val <- maaslin_pval_text[clean_name(row_order[i])]
    pval_labels[i] <- ifelse(is.na(val), "", val)
  }

  unique_phyla  <- unique(phylum_raw)
  phylum_colors <- setNames(rainbow(length(unique_phyla), s = 0.6, v = 0.9), unique_phyla)

  n_rows        <- length(row_order)
  row_split_vec <- factor(ifelse(row_order %in% up_taxa, arg_group2, arg_group1),
                          levels = c(arg_group2, arg_group1))

  # ---- Heatmap 2 (Forest Plot) ----
  c_vals <- global_maaslin_res$coef[match(row_order, global_maaslin_res$feature)]
  se_vals <- global_maaslin_res$stderr[match(row_order, global_maaslin_res$feature)]
  p_vals  <- global_maaslin_res$pval_individual[match(row_order, global_maaslin_res$feature)]
  
  min_x <- min(c_vals - se_vals, na.rm=TRUE); max_x <- max(c_vals + se_vals, na.rm=TRUE) 
  x_range <- max_x - min_x
  min_x <- min_x - x_range * 0.1; max_x <- max_x + x_range * 0.1
  col_fun_pval <- colorRamp2(c(0, 0.05), c("#CC0000", "#FFCCCC"))
  
  cell_fun_forest <- function(j, i, x, y, width, height, fill) {
    grid.lines(c(0, 1), c(y, y), gp = gpar(col = "#F0F0F0", lty = 1))
    c_val <- c_vals[i]; se_val <- se_vals[i]; p_val <- p_vals[i]
    if(is.na(c_val) || is.na(se_val)) return()
    if(is.na(p_val)) p_val <- 1
    col_pt <- col_fun_pval(min(p_val, 0.05))
    pos_coef <- (c_val - min_x) / (max_x - min_x)
    pos_low  <- (c_val - se_val - min_x) / (max_x - min_x)
    pos_high <- (c_val + se_val - min_x) / (max_x - min_x)
    x_coef <- x - width/2 + width * pos_coef
    x_low  <- x - width/2 + width * pos_low
    x_high <- x - width/2 + width * pos_high
    grid.lines(c(x_low, x_high), c(y, y), gp = gpar(col = "black", lwd = 1.2))
    cap_h <- height * 0.2
    grid.lines(c(x_low, x_low), c(y - cap_h, y + cap_h), gp = gpar(col = "black", lwd = 1.2))
    grid.lines(c(x_high, x_high), c(y - cap_h, y + cap_h), gp = gpar(col = "black", lwd = 1.2))
    grid.points(x_coef, y, pch = 21, size = unit(3.5, "mm"), gp = gpar(fill = col_pt, col = "black"))
  }
  
  anno_df_forest <- data.frame(Phylum = phylum_raw, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(anno_df_forest) <- row_order

  left_annot_forest <- rowAnnotation(
    df         = anno_df_forest,
    `Global_P` = anno_text(pval_labels, gp = gpar(fontsize = 6.5, fontface = "bold", col = "#C0392B")),
    Prevalence = anno_barplot(prev_hm, axis_param = list(direction = "reverse", side = "top"),
                              width = unit(1.5, "cm"), gp = gpar(fill = "#1A1A2E", col = "#1A1A2E")),
    col              = list(Phylum = phylum_colors),
    simple_anno_size = unit(0.3, "cm"),
    annotation_name_gp = gpar(fontsize = 6.5),
    show_legend = c(TRUE, FALSE, FALSE),
    gap = unit(c(1.5, 2, 0.3), "mm")
  )

  pf_matrix <- matrix(NA, nrow = n_rows, ncol = 1)
  rownames(pf_matrix) <- row_order
  display_names <- sapply(row_order, function(tx) prettify_taxa_name(tx, clades))

  ht_forest <- Heatmap(
    pf_matrix, name = "Coef", rect_gp = gpar(type = "none"), cell_fun = cell_fun_forest,
    cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = TRUE,
    row_labels = display_names,
    row_names_gp = gpar(fontsize = 8, fontface = "italic"), show_column_names = FALSE,
    left_annotation = left_annot_forest, row_split = row_split_vec, row_gap = unit(3, "mm"),
    row_title_gp = gpar(fontsize = 10, fontface = "bold"), width = unit(5, "cm"),
    height = unit(max(8, n_rows * 0.35), "cm"), show_heatmap_legend = FALSE,
    column_title = paste("Overall beta Coefficient:", comparison_name), column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    bottom_annotation = HeatmapAnnotation(axis = anno_empty(border = FALSE, height = unit(1.5, "cm")))
  )
  
  lgd_pval   <- Legend(col_fun = col_fun_pval, title = "MaAsLin3 P-value", title_position = "topleft", direction = "horizontal")
  lgd_phylum <- Legend(labels = names(phylum_colors), legend_gp = gpar(fill = phylum_colors),
                       title = "Phylum", direction = "vertical")
  
  pdf(file.path(dir_out, "MaAsLin3_forest_plot.pdf"), width = max(12, 10 + 6), height = max(12, n_rows * 0.35))
  draw(ht_forest, annotation_legend_list = list(lgd_pval, lgd_phylum), heatmap_legend_side = "bottom", annotation_legend_side = "bottom", merge_legend = FALSE)
  
  decorate_heatmap_body("Coef", {
    x_zero <- (0 - min_x) / (max_x - min_x)
    grid.lines(c(x_zero, x_zero), c(0, 1), gp = gpar(col = "gray", lty = 2, lwd = 1.5))
  })
  
  decorate_annotation("axis", {
    ticks <- pretty(c(min_x, max_x))
    tick_pos <- (ticks - min_x) / (max_x - min_x)
    keep <- tick_pos >= 0 & tick_pos <= 1
    ticks <- ticks[keep]; tick_pos <- tick_pos[keep]
    if (length(ticks) > 0) {
      grid.segments(tick_pos, unit(1, "npc"), tick_pos, unit(1, "npc") - unit(2, "mm"))
      grid.text(ticks, x = tick_pos, y = unit(1, "npc") - unit(4, "mm"), just = "top", gp = gpar(fontsize = 8))
      grid.lines(c(0, 1), c(1, 1), gp = gpar(col = "black"))
      grid.text("β coefficient", x = unit(0.5, "npc"), y = unit(0, "npc"), just = "bottom", gp = gpar(fontsize = 10, fontface = "bold"))
    }
  })
  dev.off()
  
  cat("Finished", comparison_name, "\n")
}

# 1. pre-FMT-R vs post-FMT-R
filter_days_R <- function(phy) {
  m <- as(sample_data(phy), "data.frame")
  m$days_num <- as.numeric(m$timepoint_days)
  keep <- rep(TRUE, nrow(m))
  is_R <- m$group == "R"
  
  valid_post <- is_R & !is.na(m$days_num) & m$days_num >= 20 & m$days_num <= 40
  m_post_valid <- m[valid_post, ]
  m_post_valid <- m_post_valid[order(abs(m_post_valid$days_num - 30)), ]
  best_post_samps <- rownames(m_post_valid[!duplicated(m_post_valid$subject_id), ])
  
  keep[is_R] <- rownames(m)[is_R] %in% best_post_samps
  return(prune_samples(keep, phy))
}
ps_3 <- filter_days_R(subset_samples(pseq_orig, group %in% c("pre-FMT-R", "R")))

run_analysis(
  pseq_sub        = ps_3,
  comparison_name = "pre-FMT-R vs post-FMT-R",
  out_folder      = "preFMT_R_vs_postFMT_R",
  group_col       = "group",
  arg_group1      = "pre-FMT-R",
  arg_group2      = "R",
  force_no_dataset = FALSE,
  include_timepoint = FALSE
)

# 2. pre-FMT-NR vs post-FMT-NR
filter_days_NR <- function(phy) {
  m <- as(sample_data(phy), "data.frame")
  m$days_num <- as.numeric(m$timepoint_days)
  keep <- rep(TRUE, nrow(m))
  is_NR <- m$group == "NR"
  
  valid_post <- is_NR & !is.na(m$days_num) & m$days_num >= 20 & m$days_num <= 40
  m_post_valid <- m[valid_post, ]
  m_post_valid <- m_post_valid[order(abs(m_post_valid$days_num - 30)), ]
  best_post_samps <- rownames(m_post_valid[!duplicated(m_post_valid$subject_id), ])
  
  keep[is_NR] <- rownames(m)[is_NR] %in% best_post_samps
  return(prune_samples(keep, phy))
}
ps_4 <- filter_days_NR(subset_samples(pseq_orig, group %in% c("pre-FMT-NR", "NR")))

run_analysis(
  pseq_sub        = ps_4,
  comparison_name = "pre-FMT-NR vs post-FMT-NR",
  out_folder      = "preFMT_NR_vs_postFMT_NR",
  group_col       = "group",
  arg_group1      = "pre-FMT-NR",
  arg_group2      = "NR",
  force_no_dataset = FALSE,
  include_timepoint = FALSE
)


# 3. No G3 irAEs vs G3 irAEs
ps_2 <- subset_samples(pseq_orig, group %in% c("R", "NR", "No_measure_post-FMT"))
run_analysis(
  pseq_sub        = ps_2,
  comparison_name = "No G3 irAEs vs G3 irAEs",
  out_folder      = "grade3",
  group_col       = "grade3",
  arg_group1      = "No G3 irAEs",
  arg_group2      = "G3 irAEs",
  force_no_dataset = TRUE,
  include_timepoint = TRUE
)
