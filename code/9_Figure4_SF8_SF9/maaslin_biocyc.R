# ---- 0. Libraries ----
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(data.table)
  library(tibble)
  library(ggplot2)
  library(stringr)
  library(maaslin3)
  library(ggrepel)
  library(ggsankey)
  library(patchwork)
  library(RColorBrewer)
})

# ---- 1. Output Directory ----
dir_out_base <- "maaslin_biocyc"
dir.create(dir_out_base, recursive = TRUE, showWarnings = FALSE)

# ---- 2. Data Loading & Preprocessing ----
# set your directory
meta_df <- read_excel("metadata.xlsx", sheet = "metadata") %>% as.data.frame()

# set your directory
path_df <- fread("pathabundance_700samples_unstratified.tsv", data.table = FALSE)
rownames(path_df) <- path_df[[1]]
path_mat <- as.matrix(path_df[, -1])

keep_idx <- !grepl("^UNMAPPED|^UNINTEGRATED", rownames(path_mat))
path_mat <- path_mat[keep_idx, ]

keep_only_path <- !grepl("\\|", rownames(path_mat))
only_path_mat <- path_mat[keep_only_path, ]

# Calculate relative abundance
col_sums <- colSums(only_path_mat, na.rm = TRUE)
path_rel <- sweep(only_path_mat, 2, col_sums, "/")

# Load pathway mapping
# set your directory
meta_map <- read.table("MetaCyc_pathway_map.txt", sep="\t", header=TRUE, stringsAsFactors=FALSE, quote="")

# ---- 3. MaAsLin3 analysis ----
run_analysis <- function(comparison_name, out_folder, group_col, arg_group1, arg_group2, 
                         use_prefmt_filter=FALSE, force_no_dataset=FALSE, custom_filter_group=NULL) {
  dir_out <- file.path(dir_out_base, out_folder)
  dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
  
  meta_filtered <- meta_df %>%
    filter(!is.na(sample_id))
  
  if (!is.null(custom_filter_group)) {
    meta_filtered <- meta_filtered %>% filter(group %in% custom_filter_group)
  } else if (use_prefmt_filter) {
    meta_filtered <- meta_filtered %>% filter(group %in% c("R", "NR"))
  }
  
  meta_filtered <- meta_filtered %>%
    filter(!!sym(group_col) %in% c(arg_group1, arg_group2)) %>%
    mutate(
      log_n_of_reads = log(as.numeric(n_of_reads))
    )
    
  # Retain the exact column name
  meta_filtered[[group_col]] <- factor(meta_filtered[[group_col]], levels = c(arg_group1, arg_group2))
  meta_filtered$dataset_name <- factor(meta_filtered$dataset_name)
  meta_filtered$timepoint_days <- as.numeric(meta_filtered$timepoint_days)
  
  # Select only required columns, explicitly passing group_col
  meta_input <- meta_filtered %>%
    dplyr::select(sample_id, subject_id, all_of(group_col), dataset_name, timepoint_days, log_n_of_reads) %>%
    filter(!is.na(log_n_of_reads)) %>%
    filter(!duplicated(sample_id)) %>%
    column_to_rownames("sample_id")
    
  meta_input <- meta_input %>% filter(!is.na(timepoint_days))
  
  # Subset functional matrix to valid samples
  valid_samples <- intersect(rownames(meta_input), colnames(path_rel))
  meta_input <- meta_input[valid_samples, , drop = FALSE]
  func_final <- t(path_rel[, valid_samples, drop = FALSE])
  
  # ---- Global MaAsLin3 ----
  out_dir_maaslin <- file.path(dir_out, "maaslin_global")
  dir.create(out_dir_maaslin, recursive=TRUE, showWarnings=FALSE)
  
  # Prevalence Cutoff 5%
  prev_global <- colMeans(func_final > 0)
  all_func_smd <- names(prev_global)[prev_global >= 0.05]
  func_maaslin <- func_final[, all_func_smd, drop = FALSE]
  
  if (force_no_dataset) {
    formula_used <- paste0("~ timepoint_days + log_n_of_reads + ", group_col, " + (1|subject_id)")
  } else {
    formula_used <- paste0("~ dataset_name + timepoint_days + log_n_of_reads + ", group_col, " + (1|subject_id)")
  }
  
  maaslin3(
    input_data = func_maaslin, input_metadata = meta_input, output = out_dir_maaslin,
    formula = formula_used, normalization = "NONE", transform = "LOG", correction = "BH",
    standardize = FALSE, min_abundance = 0.0, min_prevalence = 0.0,
    reference = c(paste0(group_col, ",", arg_group1)),
    evaluate_only = "abundance", warn_prevalence = FALSE, max_pngs = 0, save_models = FALSE,
    plot_summary_plot = FALSE, plot_associations = FALSE
  )
}

# ---- 4. Run MaAsLin3 for the selected comparisons ----
# Run Analysis 1: Post-FMT-R vs Post-FMT-NR
run_analysis(
  comparison_name = "Post-FMT R vs NR",
  out_folder      = "Post_FMT_R_vs_NR_biocyc",
  group_col       = "group",
  arg_group1      = "NR",
  arg_group2      = "R",
  use_prefmt_filter = TRUE, 
  force_no_dataset  = FALSE
)

# Run Analysis 2: Grade 3 irAEs (No G3 irAEs vs G3 irAEs) among post-FMT
run_analysis(
  comparison_name = "No G3 irAEs vs G3 irAEs",
  out_folder      = "grade3_biocyc",
  group_col       = "grade3",
  arg_group1      = "No G3 irAEs",
  arg_group2      = "G3 irAEs",
  custom_filter_group = c("R", "NR", "No_measure_post-FMT"),
  force_no_dataset = TRUE
)

# ---- 5. Volcano & sankey plotting ----
make_new_volcano <- function(comp_name, out_folder, group_col, thresh = 0.05, pval_or_qval = "qval") {
  dir_out <- file.path(dir_out_base, out_folder)
  res_file <- file.path(dir_out, "maaslin_global", "all_results.tsv")
  
  if (!file.exists(res_file)) {
    return(NULL)
  }
  
  tmp_res <- read.table(res_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
  volcano_df <- tmp_res[tmp_res$metadata == group_col, ]
  
  if (nrow(volcano_df) == 0) {
    return(NULL)
  }
  
  # Set significance and log10 values
  if (pval_or_qval == "qval") {
    volcano_df$sig <- "Non significant"
    if (nrow(volcano_df) > 0) {
      for (i in 1:nrow(volcano_df)) {
        if (!is.na(volcano_df$qval_individual[i]) && volcano_df$qval_individual[i] < thresh) {
          if (comp_name == "Post-FMT R vs NR") {
            volcano_df$sig[i] <- ifelse(volcano_df$coef[i] > 0, "Enriched in R", "Enriched in NR")
          } else if (comp_name == "No G3 irAEs vs G3 irAEs") {
            volcano_df$sig[i] <- ifelse(volcano_df$coef[i] > 0, "Enriched in G3 irAEs", "Enriched in No G3 irAEs")
          }
        }
      }
    }
    volcano_df$log10_val <- -log10(volcano_df$qval_individual)
    title_str <- paste("Volcano Plot (q <", thresh, "):", comp_name)
    out_name_base <- paste0("volcanoplot_upperclass_qval", thresh)
  } else {
    volcano_df$sig <- "Non significant"
    if (nrow(volcano_df) > 0) {
      for (i in 1:nrow(volcano_df)) {
        if (!is.na(volcano_df$pval_individual[i]) && volcano_df$pval_individual[i] < thresh) {
          if (comp_name == "Post-FMT R vs NR") {
            volcano_df$sig[i] <- ifelse(volcano_df$coef[i] > 0, "Enriched in R", "Enriched in NR")
          } else if (comp_name == "No G3 irAEs vs G3 irAEs") {
            volcano_df$sig[i] <- ifelse(volcano_df$coef[i] > 0, "Enriched in G3 irAEs", "Enriched in No G3 irAEs")
          }
        }
      }
    }
    volcano_df$log10_val <- -log10(volcano_df$pval_individual)
    title_str <- paste("Volcano Plot (p <", thresh, "):", comp_name)
    out_name_base <- paste0("volcanoplot_upperclass_pval", thresh)
  }
  
  # Description part extraction
  volcano_df$description <- sapply(volcano_df$feature, function(pw) {
    if (grepl(":", pw)) {
      desc <- sub("^[^:]+:\\s*", "", pw)
      return(desc)
    } else {
      return(pw)
    }
  })
  
  # Match to Superclass1 using description
  map_lower <- meta_map %>%
    mutate(pathway_lower = tolower(pathway)) %>%
    group_by(pathway_lower) %>%
    slice(1) %>%
    ungroup()
    
  volcano_df$desc_lower <- tolower(volcano_df$description)
  volcano_df <- left_join(volcano_df, map_lower %>% dplyr::select(pathway_lower, Superclass1, Superclass2), by = c("desc_lower" = "pathway_lower"))
  
  # Assign "Other" for unmapped
  volcano_df$Superclass1[is.na(volcano_df$Superclass1)] <- "Other"
  volcano_df$Superclass2[is.na(volcano_df$Superclass2)] <- "Other"
  
  draw_volcano <- function(class_col, out_name_suffix) {
    volcano_df$pathway_class_plot <- ifelse(volcano_df$sig == "Non significant", "Non significant", volcano_df[[class_col]])
    
    all_classes <- unique(volcano_df$pathway_class_plot)
    
    # Safe and explicit shape assignment
    shape_values <- rep(NA, length(all_classes))
    names(shape_values) <- all_classes
    
    # Symbol (metabolism class)
    hardcoded <- c(
      "Non significant" = 1,
      "Biosynthesis" = 16,
      "Degradation/Utilization/Assimilation" = 15,
      "Macromolecule Modification" = 7,
      "Generation of Precursor Metabolites and Energy" = 3,
      "Degradation/Utilization/Assimilation&&Glycan Pathways" = 18,
      "Biosynthesis&&Degradation/Utilization/Assimilation" = 8,
      "Generation of Precursor Metabolites and Energy&&Degradation/Utilization/Assimilation" = 4,
      "Biosynthesis&&Macromolecule Modification&&Glycan Pathways" = 6
    )
    
    for (hc_name in names(hardcoded)) {
        if (hc_name %in% names(shape_values)) {
            shape_values[hc_name] <- hardcoded[hc_name]
        }
    }
    
    # Fill the rest with available shapes
    used_shapes <- as.numeric(na.omit(shape_values))
    all_possible <- c(17, 6, 4, 11, 12, 13, 14, 5, 0, 2, 9, 10, 19, 20, 16, 15, 7, 3, 18, 8)
    avail <- setdiff(all_possible, used_shapes)
    
    na_idx <- is.na(shape_values)
    if (sum(na_idx) > 0) {
        avail_recycled <- rep(avail, 10)
        shape_values[na_idx] <- avail_recycled[1:sum(na_idx)]
    }
    
    # Create labels for qval < 0.01 only
    volcano_df$plot_label <- ifelse(!is.na(volcano_df$qval_individual) & volcano_df$qval_individual < 0.01, 
                                    str_trim(gsub(":.*", "", volcano_df$feature)), "")

    p_volc <- ggplot(volcano_df, aes(x = coef, y = log10_val, color = sig)) +
      geom_point(aes(shape = pathway_class_plot), alpha = 0.8, size = 3.6, stroke = 0.8) +
      scale_color_manual(values = c(
        "Enriched in NR" = "red",
        "Enriched in R" = "blue",
        "Enriched in G3 irAEs" = "purple",
        "Enriched in No G3 irAEs" = "green",
        "Non significant" = "grey70"
      )) +
      scale_shape_manual(values = shape_values, breaks = names(shape_values)[names(shape_values) != "Non significant"]) +
      geom_hline(yintercept = -log10(thresh), linetype = "dashed", color = "black") +
      geom_vline(xintercept = 0, linetype = "solid", color = "black", alpha = 0.5) +
      geom_text_repel(aes(label = plot_label), size = 3, max.overlaps = 50, box.padding = 0.5, show.legend = FALSE) +
      theme_minimal() +
      labs(x = "Coefficient", y = ifelse(pval_or_qval=="qval", "-log10(q-value)", "-log10(p-value)"), 
           color = "Association", shape = "Metabolism Superclass",
           title = title_str) +
      theme(
        legend.position = "right",
        plot.title = element_text(face = "bold", size = 14),
        panel.grid.minor = element_blank()
      )
    
    volc_out_name <- paste0(out_name_base, out_name_suffix, ".pdf")
    ggsave(file.path(dir_out, volc_out_name), plot = p_volc, width = 13, height = 8)
  }

  # Generate Superclass1 volcano plot (volcanoplot_upperclass_pval0.05.pdf)
  draw_volcano("Superclass1", "")
  
  # Sankey plot generation if pval is requested
  if (pval_or_qval == "pval") {
    sankey_df <- volcano_df %>% filter(!is.na(pval_individual) & pval_individual < 0.05)
    
    if (nrow(sankey_df) > 0) {
      # Prepare variables for all plots
      sankey_df$clean_pw <- sapply(sankey_df$feature, function(pw) str_trim(gsub(":.*", "", pw)))
      sankey_df$full_desc <- paste0(sankey_df$clean_pw, ": ", sankey_df$description)
      sankey_df$Superclass1[sankey_df$Superclass1 == "Other"] <- "Unannotated"
      sankey_df$Superclass2[sankey_df$Superclass2 == "Other"] <- "Unannotated"
      sankey_df$star <- ifelse(sankey_df$pval_individual < 0.001, "***",
                         ifelse(sankey_df$pval_individual < 0.01, "**",
                           ifelse(sankey_df$pval_individual < 0.05, "*", "")))
                           
      build_and_save_sankey <- function(df, node_label_col, out_name_suffix) {
        df_sankey <- df %>% dplyr::select(Superclass1, Superclass2, all_of(node_label_col))
        df_long <- df_sankey %>% make_long(Superclass1, Superclass2, !!sym(node_label_col))
        
        base_pastels <- c(brewer.pal(9, "Pastel1"), brewer.pal(8, "Pastel2"), brewer.pal(8, "Set2"))
        all_nodes <- na.omit(unique(as.character(df_long$node)))
        is_leaf <- all_nodes %in% df[[node_label_col]]
        
        non_leaf_nodes <- all_nodes[!is_leaf]
        pastel_palette <- colorRampPalette(base_pastels)(length(non_leaf_nodes))
        names(pastel_palette) <- non_leaf_nodes
        leaf_palette <- rep("white", sum(is_leaf))
        names(leaf_palette) <- all_nodes[is_leaf]
        final_palette <- c(pastel_palette, leaf_palette)
        
        df_long$is_highlight <- "plain"
        
        # Step 1: Build Sankey to extract leaf y-positions
        p_sankey_temp <- ggplot(df_long, aes(x = x, next_x = next_x, node = node, next_node = next_node,
                                              fill = factor(node), label = node, fontface = is_highlight)) +
          geom_sankey(flow.alpha = 0.42, node.color = "white") +
          geom_sankey_text(aes(fontface = is_highlight), size = 3.5, color = "black", hjust = 0, alpha = 0) +
          scale_fill_manual(values = final_palette) +
          theme_sankey(base_size = 14)
          
        pb <- ggplot_build(p_sankey_temp)
        node_data <- pb$data[[2]]
        leaf_nd   <- node_data[node_data$x == 3, ]
        y_range   <- pb$layout$panel_params[[1]]$y.range
        
        # Actual Sankey base without leaf text (leaf text will be drawn in heatmap panel)
        p_sankey_base <- ggplot(df_long, aes(x = x, next_x = next_x, node = node, next_node = next_node,
                                              fill = factor(node), label = node, fontface = is_highlight)) +
          geom_sankey(flow.alpha = 0.42, node.color = "white") +
          geom_sankey_text(data = df_long %>% filter(x != node_label_col), aes(fontface = is_highlight), size = 3.5, color = "black", hjust = 0) +
          scale_fill_manual(values = final_palette) +
          theme_sankey(base_size = 14) +
          theme(legend.position = "none",
                axis.title.x = element_blank(),
                axis.text.y = element_blank(),
                axis.ticks = element_blank(),
                panel.grid = element_blank(),
                plot.margin = margin(0, 0, 0, 2, unit = "pt")) +
          scale_y_continuous(limits = y_range, expand = c(0, 0)) +
          labs(x = NULL, title = paste("Functional hierarchy:", comp_name))
        
        # Step 2: Build heat_df using exact ymin/ymax from Sankey
        heat_df <- data.frame(
          label = leaf_nd$label,
          ymin  = leaf_nd$ymin,
          ymax  = leaf_nd$ymax,
          y_mid = (leaf_nd$ymin + leaf_nd$ymax) / 2,
          fontface = leaf_nd$fontface,
          stringsAsFactors = FALSE
        )
        
        df_unique <- df %>% dplyr::select(all_of(node_label_col), coef, star) %>% dplyr::rename(label = !!node_label_col) %>% dplyr::distinct()
        heat_df <- dplyr::left_join(heat_df, df_unique, by = "label")
        
        # Make cells continuous (heatmap style)
        heat_df <- heat_df %>% dplyr::arrange(y_mid)
        n_cells <- nrow(heat_df)
        if (n_cells > 1) {
          mid_y <- (heat_df$ymax[-n_cells] + heat_df$ymin[-1]) / 2
          heat_df$ymin[2:n_cells] <- mid_y
          heat_df$ymax[1:(n_cells-1)] <- mid_y
          heat_df$ymax[n_cells] <- heat_df$ymax[n_cells] + (heat_df$ymax[n_cells] - heat_df$y_mid[n_cells])
          heat_df$ymin[1] <- heat_df$ymin[1] - (heat_df$y_mid[1] - heat_df$ymin[1])
        }
        
        max_abs_coef <- max(abs(heat_df$coef), na.rm = TRUE)
        if (max_abs_coef == 0) max_abs_coef <- 1
        
        # Explicit gradient colors for each comparison
        if (comp_name == "No G3 irAEs vs G3 irAEs") {
          heat_col_low  <- "green"   # Enriched in No G3 irAEs (coef < 0)
          heat_col_high <- "purple"  # Enriched in G3 irAEs (coef > 0)
        } else if (comp_name == "Post-FMT R vs NR") {
          heat_col_low  <- "navy"    # Enriched in NR (coef < 0)
          heat_col_high <- "orange"  # Enriched in R (coef > 0)
        }
        
        # Step 3: Heatmap panel with right-aligned text
        p_heat <- ggplot(heat_df) +
          geom_text(aes(x = -0.1, y = y_mid, label = label, fontface = fontface),
                    size = 3.5, hjust = 1) +
          geom_rect(aes(xmin = 0, xmax = 0.2, ymin = ymin, ymax = ymax, fill = coef),
                    color = "black", linewidth = 0.3) +
          geom_text(aes(x = 0.1, y = y_mid, label = star),
                    size = 4, fontface = "bold", vjust = 0.75) +
          scale_fill_gradient2(low = heat_col_low, 
                               mid = "white", 
                               high = heat_col_high, midpoint = 0,
                               limits = c(-max_abs_coef, max_abs_coef), name = "Coef") +
          scale_y_continuous(limits = y_range, expand = c(0, 0)) +
          scale_x_continuous(limits = c(-0.1, 0.3), expand = c(0, 0)) +
          coord_cartesian(clip = "off") +
          theme_void(base_size = 14) +
          theme(legend.position = "right",
                plot.margin = margin(0, 2, 0, 0, unit = "pt"))
        
        combined <- p_sankey_base + p_heat + plot_layout(widths = c(8, 0.5))
        
        plot_h <- max(10, nrow(df) * 0.25)
        sankey_out_name <- paste0("sankey_plot_pval0.05", out_name_suffix, ".pdf")
        pdf(file.path(dir_out, sankey_out_name), width = 18, height = plot_h)
        print(combined)
        dev.off()
      }
      
      # Generate indicated_description Sankey plot (sankey_plot_pval0.05_indicated_description.pdf)
      build_and_save_sankey(sankey_df, "full_desc", "_indicated_description")
    }
  }
}

# Run Advanced Volcano & Sankey for the 2 comparisons (pval < 0.05 only)
make_new_volcano("Post-FMT R vs NR", "Post_FMT_R_vs_NR_biocyc", "group", thresh = 0.05, pval_or_qval = "pval")
make_new_volcano("No G3 irAEs vs G3 irAEs", "grade3_biocyc", "grade3", thresh = 0.05, pval_or_qval = "pval")
