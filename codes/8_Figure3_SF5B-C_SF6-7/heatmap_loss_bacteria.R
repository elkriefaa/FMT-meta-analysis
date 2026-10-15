library(phyloseq)
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(ComplexHeatmap)
library(circlize)
library(stringr)
library(grid)
library(readxl)
library(binom)
# set your directory
taxa_info_path <- "taxa_info.xlsx"
if (file.exists(taxa_info_path)) {
    taxa_info <- read_excel(taxa_info_path)
    col_idx <- if ("clade_name" %in% colnames(taxa_info)) "clade_name" else 1
    clades <- as.character(taxa_info[[col_idx]])
} else {
    clades <- character(0)
}
get_descriptive_sgb_name <- function(taxa_names, clades_list) {
    sapply(taxa_names, function(tx) {
        if (length(clades_list) == 0) {
            return(tx)
        }
        m <- regexpr("SGB\\d+", tx)
        if (m > 0) {
            sgb_id <- regmatches(tx, m)
            idx <- grep(paste0("t__", sgb_id), clades_list)
            if (length(idx) == 0) idx <- grep(sgb_id, clades_list)
            if (length(idx) > 0) {
                full_path <- clades_list[idx[1]]
                extract_taxa <- function(path, rank_prefix) {
                    pattern <- paste0(rank_prefix, "([^|]+)")
                    matched <- regmatches(path, regexec(pattern, path))[[1]]
                    if (length(matched) > 1) {
                        return(matched[2])
                    } else {
                        return(NA)
                    }
                }
                s_val <- extract_taxa(full_path, "s__")
                g_val <- extract_taxa(full_path, "g__")
                f_val <- extract_taxa(full_path, "f__")
                o_val <- extract_taxa(full_path, "o__")
                c_val <- extract_taxa(full_path, "c__")
                p_val <- extract_taxa(full_path, "p__")
                is_valid_name <- function(name) {
                    if (is.na(name) || name == "") {
                        return(FALSE)
                    }
                    if (grepl("[A-Za-z]*GB\\d+$", name)) {
                        return(FALSE)
                    }
                    return(TRUE)
                }
                ranks <- list(s = s_val, g = g_val, f = f_val, o = o_val, c = c_val, p = p_val)
                best_real_name <- "Unknown"
                best_level <- ""
                for (lvl in names(ranks)) {
                    name <- ranks[[lvl]]
                    if (is_valid_name(name)) {
                        best_real_name <- name
                        best_level <- lvl
                        break
                    }
                }
                best_real_name <- gsub("_", " ", best_real_name)
                parts <- c()
                if (best_level %in% c("s", "g")) {
                    parts <- c(best_real_name)
                } else {
                    parts <- c(best_real_name)
                    if (!is.na(g_val) && g_val != "") parts <- c(parts, g_val)
                }
                parts <- c(parts, sgb_id)
                return(paste(parts, collapse = " "))
            }
        }
        return(tx)
    })
}

#Load otu and metadata
# set your directory
otu_path <- "700otu.csv"
meta_path <- "metadata.xlsx"
otu <- read.csv(otu_path, row.names=1, check.names=FALSE)
meta <- read_excel(meta_path, sheet="metadata")
meta <- as.data.frame(meta)
rownames(meta) <- meta$sample_id
meta$sex <- tolower(meta$sex)
common_samples <- intersect(colnames(otu), rownames(meta))
otu <- otu[, common_samples]
meta <- meta[common_samples, ]

pseq <- phyloseq(otu_table(otu, taxa_are_rows=TRUE), sample_data(meta))
pseq_filtered <- subset_samples(pseq, group %in% c("pre-FMT-R", "R"))
meta_df <- as(sample_data(pseq_filtered), "data.frame")
meta_df$Sample <- rownames(meta_df)
otu_df <- as.data.frame(otu_table(pseq_filtered))
if (taxa_are_rows(pseq_filtered)) otu_df <- as.data.frame(t(otu_df))
otu_df$Sample <- rownames(otu_df)
melt_df <- otu_df %>%
    tidyr::pivot_longer(cols = -Sample, names_to = "Taxon", values_to = "Abundance") %>%
    left_join(meta_df %>% dplyr::select(subject_id, dataset_name, group, Sample, timepoint_days), by = "Sample") %>%
    filter(!is.na(Abundance))
baseline_carriers <- melt_df %>%
    filter(group == "pre-FMT-R" & Abundance > 0) %>%
    distinct(subject_id, dataset_name, Taxon)
loss_calc <- melt_df %>%
    filter(group == "R") %>%
    inner_join(baseline_carriers, by = c("subject_id", "dataset_name", "Taxon")) %>%
    group_by(subject_id, dataset_name, Taxon) %>%
    summarise(total_r_visits = n(), zero_r_visits = sum(Abundance == 0, na.rm = TRUE), .groups = "drop") %>%
    mutate(absence_rate = zero_r_visits / total_r_visits, is_lost = ifelse(absence_rate >= 0.5, 1, 0))
loss_summary_ds <- loss_calc %>%
    group_by(dataset_name, Taxon) %>%
    summarise(carriers = n(), lost_count = sum(is_lost), .groups = "drop") %>%
    mutate(loss_rate = lost_count / carriers)

# --- Apply statistical logic ---
total_K <- sum(loss_calc$is_lost, na.rm = TRUE)
total_N <- nrow(loss_calc)
all_taxa_summary <- loss_calc %>%
    group_by(Taxon) %>%
    summarise(total_carriers = n(), total_lost = sum(is_lost), .groups = "drop") %>%
    mutate(
        global_loss_rate = total_lost / total_carriers,
        # 1. Leave one taxon out Hypergeometric Test (Fisher's exact)
        m_loo = total_K - total_lost,
        n_loo = (total_N - total_carriers) - (total_K - total_lost),
        phyper_p = phyper(total_lost - 1, m = m_loo, n = n_loo, k = total_carriers, lower.tail = FALSE),
        # 2. FDR Adjustment (BH)
        q_value = p.adjust(phyper_p, method = "BH"),
        # 3. Wilson Lower Bound
        wilson_lower = sapply(1:n(), function(i) {
            binom.confint(x = total_lost[i], n = total_carriers[i], methods = "wilson")$lower
        })
    ) %>%
    arrange(phyper_p) # Sort in descending order by Wilson score: arrange(desc(wilson_lower))

# Save all bacteria list
out_dir <- "."
all_taxa_summary_export <- all_taxa_summary %>%
    mutate(Taxon_Descriptive = get_descriptive_sgb_name(Taxon, clades)) %>%
    dplyr::select(Taxon_Original = Taxon, Taxon_Descriptive, Total_Carriers = total_carriers, Total_Lost = total_lost, 
           Global_loss_rate = global_loss_rate, pvalue = phyper_p, qvalue = q_value, Wilson_lower_bound = wilson_lower)
# write.csv(all_taxa_summary_export, file.path(out_dir, "all_bacteria_lost.csv"), row.names = FALSE)

# Top 50 selection (Filter by p < 0.05, then select Top 50)
top50_summary <- all_taxa_summary %>% 
    filter(phyper_p < 0.05) %>%
    arrange(desc(total_lost), desc(global_loss_rate)) %>%
    head(50)
top50_taxa <- top50_summary %>% pull(Taxon)
descriptive_names <- get_descriptive_sgb_name(top50_taxa, clades)
names(descriptive_names) <- top50_taxa
# Heatmap matrix
mat_global <- loss_summary_ds %>%
    filter(Taxon %in% top50_taxa) %>%
    dplyr::select(dataset_name, Taxon, loss_rate) %>%
    pivot_wider(names_from = Taxon, values_from = loss_rate) %>%
    column_to_rownames("dataset_name")
for (tx in top50_taxa) if (!tx %in% colnames(mat_global)) mat_global[[tx]] <- NA
mat_global <- mat_global[, top50_taxa, drop = FALSE]
colnames(mat_global) <- descriptive_names[colnames(mat_global)]

# Overall prevalence calculation (for green bottom annotation)
prev_overall <- melt_df %>%
    filter(group == "pre-FMT-R" & Taxon %in% top50_taxa) %>%
    group_by(Taxon) %>%
    summarise(prev = mean(Abundance > 0, na.rm = TRUE) * 100, .groups = "drop") %>%
    mutate(Taxon_Clean = descriptive_names[Taxon]) %>%
    arrange(match(Taxon_Clean, colnames(mat_global)))
prev_vec <- prev_overall$prev
# Clustering
mat_dist <- mat_global
mat_dist[is.na(mat_dist)] <- 0
hc_c <- hclust(dist(t(mat_dist)))
hc_r <- hclust(dist(mat_dist))

# Output
pdf_path <- file.path(out_dir, "final_heatmap_loss_bacteria.pdf")
csv_path <- file.path(out_dir, "heatmap_complex_50taxa_loss_rates.csv")
csv_path2 <- file.path(out_dir, "top50_taxa_global_loss_summary.csv")
pdf(pdf_path, width = 16, height = 7)

# Colors
col_fun <- colorRamp2(c(0, 1), c("white", "red"))
col_prev <- colorRamp2(c(0, 100), c("white", "forestgreen"))
lfc_solid_color <- "lightblue"
ha_bottom <- HeatmapAnnotation(
    `Prevalence (%)` = prev_vec,
    col = list(`Prevalence (%)` = col_prev),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 10, fontface = "bold")
)
# --- 1 month lfc calculation ---
day30_samples <- meta_df %>%
    mutate(days_num = as.numeric(timepoint_days)) %>%
    filter(group == "R" & !is.na(days_num) & days_num >= 20 & days_num <= 40) %>%
    mutate(dist = abs(days_num - 30)) %>%
    arrange(subject_id, dist, days_num) %>%
    group_by(subject_id) %>%
  dplyr::slice(1) %>%
    ungroup()
if (nrow(day30_samples) > 0) {
    day30_subj <- day30_samples$subject_id
    post_fmt_day30 <- melt_df %>%
        filter(Sample %in% day30_samples$Sample & Taxon %in% top50_taxa) %>%
        inner_join(baseline_carriers, by = c("subject_id", "dataset_name", "Taxon")) %>%
      dplyr::select(subject_id, Taxon, Post_Abundance = Abundance)
    pre_fmt_day30 <- melt_df %>%
        filter(group == "pre-FMT-R" & subject_id %in% day30_subj & Taxon %in% top50_taxa) %>%
        inner_join(baseline_carriers, by = c("subject_id", "dataset_name", "Taxon")) %>%
        dplyr::select(subject_id, Taxon, Pre_Abundance = Abundance)
    lfc_day30_df <- pre_fmt_day30 %>%
        left_join(post_fmt_day30, by = c("subject_id", "Taxon")) %>%
        mutate(
            Post_Abundance = ifelse(is.na(Post_Abundance), 0, Post_Abundance),
            subj_LFC = log2((Post_Abundance + 1e-8) / (Pre_Abundance + 1e-8))
        ) %>%
        group_by(Taxon) %>%
        summarise(LFC_D30 = median(subj_LFC, na.rm = TRUE), .groups = "drop") %>%
        mutate(Taxon_Clean = descriptive_names[Taxon]) %>%
        arrange(match(Taxon_Clean, colnames(mat_global)))
    lfc_vec_day30 <- lfc_day30_df$LFC_D30
    ha5 <- HeatmapAnnotation(
        `Log2 FC\n(Day 30/Pre)` = anno_barplot(lfc_vec_day30, gp = gpar(fill = lfc_solid_color, col = NA), height = unit(4, "cm")),
        show_annotation_name = TRUE, annotation_name_side = "left"
    )
    col_labels_expr <- as.expression(lapply(colnames(mat_global), function(nm) bquote(.(nm))))
    ht5 <- Heatmap(as.matrix(mat_global),
        name = "Loss\nrate", col = col_fun, cluster_columns = hc_c, cluster_rows = hc_r, na_col = "grey90",
        top_annotation = ha5, bottom_annotation = ha_bottom,
        column_labels = col_labels_expr,
        column_names_gp = gpar(fontsize = 8), row_names_gp = gpar(fontsize = 10), column_title = "Global loss at 1 month"
    )
    draw(ht5)
} else {
    message("Warning: No day 30 samples found.")
}

# Export top 50 summary
top50_export <- top50_summary %>%
    mutate(Taxon_Clean = descriptive_names[Taxon]) %>%
    dplyr::select(Taxon_original = Taxon, Taxon_descriptive = Taxon_Clean, Total_carriers = total_carriers, Total_lost = total_lost, Global_loss_rate = global_loss_rate, pvalue = phyper_p, qvalue = q_value, Wilson_lower_bound = wilson_lower)
dev.off()
# write.csv(as.data.frame(mat_global), file = csv_path, row.names = TRUE)
write.csv(top50_export, file = csv_path2, row.names = FALSE)

# Changed threshold
generate_heatmap_for_threshold <- function(threshold) {
    pct_str <- paste0(threshold * 100, "%")
    # 1. Recalculate loss
    tmp_loss_calc <- melt_df %>%
        filter(group == "R") %>%
        inner_join(baseline_carriers, by = c("subject_id", "dataset_name", "Taxon")) %>%
        group_by(subject_id, dataset_name, Taxon) %>%
        summarise(total_r_visits = n(), zero_r_visits = sum(Abundance == 0, na.rm = TRUE), .groups = "drop") %>%
        mutate(absence_rate = zero_r_visits / total_r_visits, is_lost = ifelse(absence_rate >= threshold, 1, 0))
    tmp_K <- sum(tmp_loss_calc$is_lost, na.rm = TRUE)
    tmp_N <- nrow(tmp_loss_calc)
    tmp_loss_summary_ds <- tmp_loss_calc %>%
        group_by(dataset_name, Taxon) %>%
        summarise(carriers = n(), lost_count = sum(is_lost), .groups = "drop") %>%
        mutate(loss_rate = lost_count / carriers)
    tmp_top50_summary <- tmp_loss_calc %>%
        group_by(Taxon) %>%
        summarise(total_carriers = n(), total_lost = sum(is_lost), .groups = "drop") %>%
        mutate(
            global_loss_rate = total_lost / total_carriers,
            m_loo = tmp_K - total_lost,
            n_loo = (tmp_N - total_carriers) - (tmp_K - total_lost),
            phyper_p = phyper(total_lost - 1, m = m_loo, n = n_loo, k = total_carriers, lower.tail = FALSE),
            wilson_lower = sapply(1:n(), function(i) {
                binom.confint(x = total_lost[i], n = total_carriers[i], methods = "wilson")$lower
            })
        ) %>%
        filter(phyper_p < 0.05) %>%
        arrange(desc(total_lost), desc(global_loss_rate)) %>%
        head(50)
    tmp_top50_taxa <- tmp_top50_summary %>% pull(Taxon)
    tmp_descriptive_names <- get_descriptive_sgb_name(tmp_top50_taxa, clades)
    names(tmp_descriptive_names) <- tmp_top50_taxa
    # Heatmap matrix
    tmp_mat_global <- tmp_loss_summary_ds %>%
        filter(Taxon %in% tmp_top50_taxa) %>%
        dplyr::select(dataset_name, Taxon, loss_rate) %>%
        pivot_wider(names_from = Taxon, values_from = loss_rate) %>%
        column_to_rownames("dataset_name")
    for (tx in tmp_top50_taxa) if (!tx %in% colnames(tmp_mat_global)) tmp_mat_global[[tx]] <- NA
    tmp_mat_global <- tmp_mat_global[, tmp_top50_taxa, drop = FALSE]
    colnames(tmp_mat_global) <- tmp_descriptive_names[colnames(tmp_mat_global)]
    # Overall prevalence calculation
    tmp_prev_overall <- melt_df %>%
        filter(group == "pre-FMT-R" & Taxon %in% tmp_top50_taxa) %>%
        group_by(Taxon) %>%
        summarise(prev = mean(Abundance > 0, na.rm = TRUE) * 100, .groups = "drop") %>%
        mutate(Taxon_Clean = tmp_descriptive_names[Taxon]) %>%
        arrange(match(Taxon_Clean, colnames(tmp_mat_global)))
    tmp_prev_vec <- tmp_prev_overall$prev
    # Clustering
    mat_dist <- tmp_mat_global
    mat_dist[is.na(mat_dist)] <- 0
    hc_c <- hclust(dist(t(mat_dist)))
    hc_r <- hclust(dist(mat_dist))
    # Setup Output Paths
    tmp_pdf_path <- file.path(out_dir, paste0("heatmap_loss_bacteria_", pct_str, ".pdf"))
    tmp_pdf_path_safe <- file.path(out_dir, paste0("heatmap_loss_bacteria_", threshold * 100, "pct.pdf"))
    tmp_csv_path <- file.path(out_dir, paste0("heatmap_complex_50taxa_loss_rates_", pct_str, ".csv"))
    tmp_csv_path2 <- file.path(out_dir, paste0("top50_taxa_global_loss_summary_", pct_str, ".csv"))
    pdf(tmp_pdf_path_safe, width = 16, height = 7)
    ha_bottom <- HeatmapAnnotation(
        `Prevalence (%)` = tmp_prev_vec,
        col = list(`Prevalence (%)` = col_prev),
        annotation_name_side = "left",
        annotation_name_gp = gpar(fontsize = 10, fontface = "bold")
    )
    if (nrow(day30_samples) > 0) {
        day30_subj <- day30_samples$subject_id
        post_fmt_day30 <- melt_df %>%
            filter(Sample %in% day30_samples$Sample & Taxon %in% tmp_top50_taxa) %>%
            inner_join(baseline_carriers, by = c("subject_id", "dataset_name", "Taxon")) %>%
            dplyr::select(subject_id, Taxon, Post_Abundance = Abundance)
        pre_fmt_day30 <- melt_df %>%
            filter(group == "pre-FMT-R" & subject_id %in% day30_subj & Taxon %in% tmp_top50_taxa) %>%
            inner_join(baseline_carriers, by = c("subject_id", "dataset_name", "Taxon")) %>%
            dplyr::select(subject_id, Taxon, Pre_Abundance = Abundance)
        lfc_day30_df <- pre_fmt_day30 %>%
            left_join(post_fmt_day30, by = c("subject_id", "Taxon")) %>%
            mutate(
                Post_Abundance = ifelse(is.na(Post_Abundance), 0, Post_Abundance),
                subj_LFC = log2((Post_Abundance + 1e-8) / (Pre_Abundance + 1e-8))
            ) %>%
            group_by(Taxon) %>%
            summarise(LFC_D30 = median(subj_LFC, na.rm = TRUE), .groups = "drop") %>%
            mutate(Taxon_Clean = tmp_descriptive_names[Taxon]) %>%
            arrange(match(Taxon_Clean, colnames(tmp_mat_global)))
        lfc_vec_day30 <- lfc_day30_df$LFC_D30
        ha5 <- HeatmapAnnotation(
            `Log2 FC\n(Day 30/Pre)` = anno_barplot(lfc_vec_day30, gp = gpar(fill = lfc_solid_color, col = NA), height = unit(4, "cm")),
            show_annotation_name = TRUE, annotation_name_side = "left"
        )
        col_labels_expr <- as.expression(lapply(colnames(tmp_mat_global), function(nm) bquote(.(nm))))
        ht5 <- Heatmap(as.matrix(tmp_mat_global),
            name = "Loss\nRate", col = col_fun, cluster_columns = hc_c, cluster_rows = hc_r, na_col = "grey90",
            top_annotation = ha5, bottom_annotation = ha_bottom,
            column_labels = col_labels_expr,
            column_names_gp = gpar(fontsize = 8), row_names_gp = gpar(fontsize = 10), column_title = paste0("Global Loss (Threshold ", pct_str, ")")
        )
        draw(ht5)
    }
    dev.off()
    file.rename(tmp_pdf_path_safe, tmp_pdf_path)
    tmp_top50_export <- tmp_top50_summary %>%
        mutate(Taxon_Clean = tmp_descriptive_names[Taxon]) %>%
        dplyr::select(Taxon_original = Taxon, Taxon_descriptive = Taxon_Clean, Total_carriers = total_carriers, Total_lost = total_lost, Global_loss_Rate = global_loss_rate, pvalue = phyper_p, Wilson_lower_bound = wilson_lower)
    # write.csv(as.data.frame(tmp_mat_global), file = tmp_csv_path, row.names = TRUE)
    # write.csv(tmp_top50_export, file = tmp_csv_path2, row.names = FALSE)
    return(tmp_top50_taxa)
}
top50_taxa_30 <- generate_heatmap_for_threshold(0.3)
top50_taxa_70 <- generate_heatmap_for_threshold(0.7)

# Threshold comparison summary
all_taxa <- unique(c(top50_taxa, top50_taxa_30, top50_taxa_70))
all_descriptive <- get_descriptive_sgb_name(all_taxa, clades)
comparison_df <- data.frame(
    Taxon_Original = all_taxa,
    Taxon_Descriptive = all_descriptive,
    In_50pct_Threshold = all_taxa %in% top50_taxa,
    In_30pct_Threshold = all_taxa %in% top50_taxa_30,
    In_70pct_Threshold = all_taxa %in% top50_taxa_70,
    stringsAsFactors = FALSE
)
comparison_df <- comparison_df %>%
    arrange(desc(In_50pct_Threshold), desc(In_30pct_Threshold), desc(In_70pct_Threshold))
comparison_csv_path <- file.path(out_dir, "threshold_comparison_top50_taxa.csv")
# write.csv(comparison_df, file = comparison_csv_path, row.names = FALSE)
sum_30_overlap <- sum(top50_taxa_30 %in% top50_taxa)
sum_70_overlap <- sum(top50_taxa_70 %in% top50_taxa)

#---------------------------------------------------------------------------------
# Jaccard 50 top bacteria matrix
loo_out_dir <- "."
loo_top50_lists <- list()
unique_datasets <- unique(loss_calc$dataset_name)
for (ds_to_exclude in unique_datasets) {
    # Leave one out
    loo_loss_calc <- loss_calc %>% filter(dataset_name != ds_to_exclude)
    loo_K <- sum(loo_loss_calc$is_lost, na.rm = TRUE)
    loo_N <- nrow(loo_loss_calc)
    loo_top50_summary <- loo_loss_calc %>%
        group_by(Taxon) %>%
        summarise(total_carriers = n(), total_lost = sum(is_lost), .groups = "drop") %>%
        mutate(
            global_loss_rate = total_lost / total_carriers,
            m_loo = loo_K - total_lost,
            n_loo = (loo_N - total_carriers) - (loo_K - total_lost),
            phyper_p = phyper(total_lost - 1, m = m_loo, n = n_loo, k = total_carriers, lower.tail = FALSE),
            wilson_lower = sapply(1:n(), function(i) {
                binom.confint(x = total_lost[i], n = total_carriers[i], methods = "wilson")$lower
            })
        ) %>%
        filter(phyper_p < 0.05) %>%
        arrange(desc(total_lost), desc(global_loss_rate)) %>%
        head(50)
    loo_top50_lists[[paste0("w/o ", ds_to_exclude)]] <- loo_top50_summary$Taxon
}

# 1. Add 'Global Top 50' to the lists
all_top50_lists <- loo_top50_lists
all_top50_lists[["All_cohorts"]] <- top50_taxa
n_lists <- length(all_top50_lists)
list_names <- names(all_top50_lists)
# 2. 7x7 Jaccard Matrix initialization
jaccard_mat <- matrix(1, nrow = n_lists, ncol = n_lists, 
                      dimnames = list(list_names, list_names))
# Jaccard calculation function
calc_jaccard <- function(listA, listB) {
    length(intersect(listA, listB)) / length(union(listA, listB))
}
# 3. Pairwise Jaccard Similarity Calculation
for (i in 1:(n_lists - 1)) {
    for (j in (i + 1):n_lists) {
        val <- calc_jaccard(all_top50_lists[[i]], all_top50_lists[[j]])
        jaccard_mat[i, j] <- val
        jaccard_mat[j, i] <- val
    }
}

jaccard_mat_pct <- jaccard_mat * 100

# 4. Heatmap plotting
library(ComplexHeatmap)
library(circlize)
col_jaccard <- colorRamp2(c(min(jaccard_mat_pct), 100), c("white", "firebrick"))
plot_order <- c("All_cohorts", paste0("w/o ", unique_datasets))
jaccard_mat_plot <- jaccard_mat_pct[plot_order, plot_order]
ht_jaccard <- Heatmap(
    jaccard_mat_plot,
    name = "Jaccard\nsimilarity (%)",
    col = col_jaccard,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    clustering_distance_rows = "euclidean",
    clustering_distance_columns = "euclidean",
    row_dend_side = "right",
    cell_fun = function(j, i, x, y, width, height, fill) {
        grid.text(sprintf("%.1f", jaccard_mat_plot[i, j]), x, y, 
                  gp = gpar(fontsize = 10, col = "black"))
    },
    row_names_side = "left",
    column_names_rot = 45
)
loo_pdf_path <- file.path(loo_out_dir, "LOO_Jaccard_heatmap.pdf")
pdf(loo_pdf_path, width = 8, height = 7)
draw(ht_jaccard, column_title = "Leave-one-out Jaccard similarity matrix")
dev.off()

#---------------------------------------------------------------------------------
# --- FMT Donor vs pre-FMT Analysis ---
library(ggplot2)

# Load Top 50 taxa (loss_count folder)
dn_top50_df <- read_csv(file.path(out_dir, "top50_taxa_global_loss_summary.csv"), show_col_types = FALSE)
dn_top50_sgbs <- sub(".*(SGB[0-9]+).*", "\\1", dn_top50_df$Taxon_original)

# Load OTU / metadata
dn_otu_df <- read_csv(otu_path, show_col_types = FALSE)
dn_meta_df <- read_excel(meta_path, sheet = "metadata")
dn_otu_mat <- as.matrix(dn_otu_df[, -1])
rownames(dn_otu_mat) <- dn_otu_df[[1]]
dn_pseq_sgbs <- sub(".*(SGB[0-9]+).*", "\\1", rownames(dn_otu_mat))
dn_otu_top50 <- dn_otu_mat[which(dn_pseq_sgbs %in% dn_top50_sgbs), , drop = FALSE]

# pre-FMT (baseline R + NR) counts
dn_base_meta <- dn_meta_df %>% filter(group %in% c("pre-FMT-R", "pre-FMT-NR") & timepoint_days <= 0)
dn_base_samples <- intersect(dn_base_meta$sample_id, colnames(dn_otu_top50))
dn_base_counts <- colSums(dn_otu_top50[, dn_base_samples, drop = FALSE] > 0)
prefmt_res <- data.frame(Group = "pre-FMT", Count = as.numeric(dn_base_counts))

# Donor counts (median per donor subject across donor samples)
donor_meta <- dn_meta_df %>% filter(group == "DN")
donor_samples <- intersect(donor_meta$sample_id, colnames(dn_otu_top50))
donor_otu_df <- as.data.frame(t(dn_otu_top50[, donor_samples, drop = FALSE]))
donor_otu_df$Sample <- rownames(donor_otu_df)
donor_otu_df <- donor_otu_df %>% left_join(donor_meta %>% dplyr::select(sample_id, subject_id), by = c("Sample" = "sample_id"))
donor_otu_df$subject_id[is.na(donor_otu_df$subject_id)] <- donor_otu_df$Sample[is.na(donor_otu_df$subject_id)]
donor_median <- donor_otu_df %>%
    dplyr::select(-Sample) %>%
    group_by(subject_id) %>%
    summarise(across(everything(), median), .groups = "drop")
donor_counts <- rowSums(donor_median %>% dplyr::select(-subject_id) > 0)
donor_res <- data.frame(Group = "Donor", Count = as.numeric(donor_counts))

fmt_donor_prefmt_df <- bind_rows(donor_res, prefmt_res)

# Wilcoxon test
pval4 <- wilcox.test(Count ~ Group, data = fmt_donor_prefmt_df)$p.value

# Boxplot
fmt_donor_prefmt_df$Group <- factor(fmt_donor_prefmt_df$Group, levels = c("Donor", "pre-FMT"))
max_val <- max(fmt_donor_prefmt_df$Count, na.rm = TRUE)
y_seg <- max_val + (max_val * 0.05)
y_text <- max_val + (max_val * 0.12)
p4 <- ggplot(fmt_donor_prefmt_df, aes(x = Group, y = Count, fill = Group)) +
    geom_boxplot(outlier.shape = NA, color = "black", linewidth = 0.8) +
    geom_jitter(width = 0.2, alpha = 0.3, color = "grey30", size = 2) +
    scale_fill_manual(values = c("Donor" = "#059105", "pre-FMT" = "#e2e2e2")) +
    theme_classic() +
    theme(
        legend.position = "none",
        axis.line = element_line(linewidth = 1),
        axis.text = element_text(size = 14, color = "black"),
        axis.title.x = element_text(size = 14, color = "black"),
        axis.title.y = element_text(size = 14, color = "black"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
    ) +
    labs(title = "FMT_Donor_vs_pre-FMT", x = "Group", y = "Number of Top 50 Taxa") +
    annotate("text", x = 1.5, y = y_text, label = paste0("p=", signif(pval4, 3)), size = 5) +
    annotate("segment", x = 1, xend = 2, y = y_seg, yend = y_seg, linewidth = 0.8)

donor_pdf_path <- file.path(out_dir, "Number_of_Top_50_Taxa_donor_pre-FMT.pdf")
pdf(donor_pdf_path, width = 4, height = 5)
print(p4)
dev.off()