library(phyloseq)
library(vegan)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(readxl)

set.seed(42)

# set your directory
otu_path <- "700otu.csv"
meta_path <- "metadata.xlsx"
otu_pdf <- "beta_diversity.pdf"

otu <- read.csv(otu_path, row.names=1, check.names=FALSE)
meta <- read_excel(meta_path, sheet="metadata")
meta <- as.data.frame(meta)
rownames(meta) <- meta$sample_id

meta$sex <- tolower(meta$sex)
common_samples <- intersect(colnames(otu), rownames(meta))
otu <- otu[, common_samples]
meta <- meta[common_samples, ]

ps <- phyloseq(otu_table(otu, taxa_are_rows=TRUE), sample_data(meta))

m <- as(sample_data(ps), "data.frame")
m$plot_group <- as.character(m$group)
m$plot_group[m$plot_group == "DN_No_measure"] <- "Donor"
m$plot_group[m$plot_group == "DN"] <- "Donor"
m$plot_group[m$plot_group == "No_measure_pre-FMT"] <- "pre-FMT"
m$plot_group[m$plot_group %in% c("pre-FMT-R", "pre-FMT-NR")] <- "pre-FMT"
m$plot_group[m$plot_group == "No_measure_post-FMT"] <- "No_measure"
sample_data(ps)$plot_group <- factor(m$plot_group)

m$days_num <- suppressWarnings(as.numeric(gsub("[^0-9.-]", "", m$timepoint_days)))
sample_data(ps)$days_num <- m$days_num

pdf(otu_pdf, width=7, height=6)
method <- "jaccard"

run_permanova <- function(physeq, main_var, use_dataset = TRUE, strata_var = NULL) {
    set.seed(42)
    m_sub <- as(sample_data(physeq), "data.frame")
    
    # 1. Filter valid rows
    valid_idx <- !is.na(m_sub[[main_var]])
    if (!is.null(strata_var) && strata_var %in% colnames(m_sub)) {
        valid_idx <- valid_idx & !is.na(m_sub[[strata_var]])
        
        # --- Pairing samples---
        temp_m <- m_sub[valid_idx, ]
        subj_counts <- table(temp_m[[strata_var]])
        valid_subjects <- names(subj_counts)[subj_counts == 2]
        valid_idx <- valid_idx & (m_sub[[strata_var]] %in% valid_subjects)
        
        use_dataset <- FALSE
    }
    if (use_dataset && "dataset_name" %in% colnames(m_sub)) {
        valid_idx <- valid_idx & !is.na(m_sub$dataset_name)
    }
    
    physeq <- prune_samples(valid_idx, physeq)
    dist_mat <- phyloseq::distance(physeq, method=method, binary=TRUE)
    m_sub <- as(sample_data(physeq), "data.frame")
    
    # 2. Build formula
    form_str <- paste0("dist_mat ~ ", main_var)
    if (use_dataset && "dataset_name" %in% colnames(m_sub)) {
        n_datasets <- length(unique(m_sub$dataset_name))
        if (n_datasets > 1) {
            form_str <- paste0("dist_mat ~ dataset_name + ", main_var)
        }
    }
    
    set.seed(42)
    # 3. Run adonis2 
    if (!is.null(strata_var) && strata_var %in% colnames(m_sub)) {
        perm <- adonis2(as.formula(form_str), data=m_sub, permutations=999, by="terms", strata=m_sub[[strata_var]])
    } else {
        perm <- adonis2(as.formula(form_str), data=m_sub, permutations=999, by="margin")
    }
    
    if (main_var %in% rownames(perm)) {
        p_val <- perm[main_var, "Pr(>F)"]
        r2_val <- round(perm[main_var, "R2"], 3)
    } else {
        p_val <- perm[1, "Pr(>F)"]
        r2_val <- round(perm[1, "R2"], 3)
    }
    
    return(list(p_val=p_val, r2_val=r2_val, filtered_ps=physeq))
}

plot_pcoa_global <- function(physeq, title, p_val, r2_val) {
    set.seed(42)
    dist_mat <- phyloseq::distance(physeq, method=method, binary=TRUE)
    ord <- ordinate(physeq, method="PCoA", distance=dist_mat)
    
    pc1 <- round(ord$values$Relative_eig[1]*100, 1)
    pc2 <- round(ord$values$Relative_eig[2]*100, 1)
    
    df <- plot_ordination(physeq, ord, justDF=TRUE)
    
    if("age" %in% colnames(df)) {
        df$age <- as.numeric(df$age)
        df$age[is.na(df$age)] <- median(df$age, na.rm=TRUE) 
    } else {
        df$age <- 50
    }
    
    if(!is.na(p_val)) {
        subtitle <- paste0("PERMANOVA: R2=", r2_val, ", p=", p_val)
    } else {
        subtitle <- "PERMANOVA: NA"
    }
    
    p <- ggplot(df, aes(x=Axis.1, y=Axis.2, color=plot_group, shape=sex, fill=age)) +
        geom_point(size=4, stroke=1.5) + 
        scale_shape_manual(values=c("male"=21, "female"=24), na.value=21) +
        scale_color_manual(
            values=c("Donor"="green", "pre-FMT"="grey", "R"="blue", "NR"="red", "No_measure"="#CAB2D6"),
            labels=c("Donor"="Donor", "pre-FMT"="pre-FMT", "R"="R", "NR"="NR", "No_measure"="Not available"),
            breaks=c("Donor", "pre-FMT", "R", "NR", "No_measure")
        ) +
        scale_fill_gradient(low="#FFFFCC", high="#B6D2D3", name="Age\n(Fill)", na.value="white") +
        guides(color = guide_legend(override.aes = list(shape = 95, size = 10))) +
        theme_bw() +
        labs(title=title, subtitle=subtitle, x=paste0("PC1 [", pc1, "%]"), y=paste0("PC2 [", pc2, "%]")) +
        theme(
            panel.grid = element_blank(),
            aspect.ratio = 1,
            legend.position = "right"
        )
    return(p)
}

plot_pcoa_simple <- function(physeq, p_val, r2_val, group_var, title="", my_colors=NULL) {
    set.seed(42)
    dist_mat <- phyloseq::distance(physeq, method=method, binary=TRUE)
    ord <- ordinate(physeq, method="PCoA", distance=dist_mat)
    
    pc1 <- round(ord$values$Relative_eig[1]*100, 1)
    pc2 <- round(ord$values$Relative_eig[2]*100, 1)
    
    df <- plot_ordination(physeq, ord, justDF=TRUE)
    
    if(!is.na(p_val)) {
        subtitle_str <- bquote(R^2 == .(r2_val) ~ "," ~ p == .(p_val))
    } else {
        subtitle_str <- "PERMANOVA: NA"
    }
    
    p <- ggplot(df, aes_string(x="Axis.1", y="Axis.2", color=group_var, fill=group_var)) +
        geom_point(size=6, shape=21, alpha=0.9, stroke=0.8) + 
        stat_ellipse(type="t", linetype=2, level=0.95, linewidth=0.8, show.legend=FALSE) +
        theme_bw() +
        labs(title=title, subtitle=subtitle_str, x=paste0("PC1 [", pc1, "%]"), y=paste0("PC2 [", pc2, "%]")) +
        theme(
            panel.grid = element_blank(),
            aspect.ratio = 1,
            legend.position = "bottom",
            legend.title = element_blank(),
            legend.text = element_text(size=14),
            plot.title = element_text(size=18, hjust = 0),
            axis.text = element_text(size=14, color="black"),
            axis.title = element_text(size=16, color="black")
        )
        
    if(!is.null(my_colors)) {
        p <- p + scale_color_manual(values=my_colors) + scale_fill_manual(values=my_colors)
    }
    
    return(p)
}

simple_pal <- c(
    "Donor-Healthy" = "#27AE60", "Donor-Cancer" = "#E74C3C", "pre-FMT" = "#BDC3C7",
    "pre-FMT-R" = "#D6EAF8", "Post-FMT-R" = "blue", "R" = "blue",
    "pre-FMT-NR" = "#FADBD8", "Post-FMT-NR" = "red", "NR" = "red",
    "G3 irAEs" = "#8a2be2", "No G3 irAEs" = "#006400", "post-FMT" = "#3498DB"
)

# 1. All_samples beta diversity
print(plot_pcoa_global(ps, "1. All_samples beta diversity", NA, NA))

# ==========================================
# median Donor samples by subject_id
# ==========================================
m_all <- as(sample_data(ps), "data.frame")
is_donor <- m_all$group %in% c("DN", "DN_No_measure")

ps_donor <- prune_samples(is_donor, ps)
ps_other <- prune_samples(!is_donor, ps)

otu_donor <- as.data.frame(t(otu_table(ps_donor)))
m_donor <- as(sample_data(ps_donor), "data.frame")
otu_donor$subject_id <- m_donor$subject_id

otu_median <- otu_donor %>%
    group_by(subject_id) %>%
    summarise(across(everything(), median), .groups="drop")

m_median <- m_donor %>%
    group_by(subject_id) %>%
    slice(1) %>%
    ungroup() %>%
    as.data.frame()

rownames(m_median) <- paste0("DN_agg_", m_median$subject_id)
otu_median_mat <- as.matrix(otu_median %>% select(-subject_id))
rownames(otu_median_mat) <- rownames(m_median)
otu_median_mat <- t(otu_median_mat)

ps_donor_median <- phyloseq(otu_table(otu_median_mat, taxa_are_rows=TRUE), sample_data(m_median))
ps_agg <- merge_phyloseq(ps_other, ps_donor_median)
# ==========================================

# 2. DN, pre-FMT vs Donor Healthy vs Donor Cancer
ps_1 <- subset_samples(ps_agg, group %in% c("DN", "DN_No_measure", "pre-FMT-R", "pre-FMT-NR", "No_measure_pre-FMT"))
m1 <- as(sample_data(ps_1), "data.frame")
m1$comp1_group <- NA
m1$comp1_group[m1$group %in% c("pre-FMT-R", "pre-FMT-NR", "No_measure_pre-FMT")] <- "pre-FMT"
m1$comp1_group[m1$group %in% c("DN", "DN_No_measure") & grepl("healthy", m1$donor_class, ignore.case=TRUE)] <- "Donor-Healthy"
m1$comp1_group[m1$group %in% c("DN", "DN_No_measure") & grepl("cancer", m1$donor_class, ignore.case=TRUE)] <- "Donor-Cancer"
sample_data(ps_1)$comp1_group <- m1$comp1_group
ps_1 <- subset_samples(ps_1, !is.na(comp1_group))

res_1 <- run_permanova(ps_1, "comp1_group")
print(plot_pcoa_simple(res_1$filtered_ps, res_1$p_val, res_1$r2_val, "comp1_group", "2. DN, pre-FMT vs Donor Healthy vs Donor Cancer", simple_pal))

# 2-4 prep: exclude No_measure and filter post-FMT for 30+/-10 days
ps_no_measure <- subset_samples(ps_agg, !group %in% c("No_measure", "DN_No_measure", "No_measure_pre-FMT", "No_measure_post-FMT"))
filter_days <- function(phy) {
    m <- as(sample_data(phy), "data.frame")
    keep <- rep(TRUE, nrow(m))
    is_post <- m$group %in% c("R", "NR")
    
    valid_post <- is_post & !is.na(m$days_num) & m$days_num >= 20 & m$days_num <= 40
    m_post_valid <- m[valid_post, ]
    m_post_valid <- m_post_valid[order(abs(m_post_valid$days_num - 30)), ]
    earliest_post_samps <- rownames(m_post_valid[!duplicated(m_post_valid$subject_id), ])
    
    keep[is_post] <- rownames(m)[is_post] %in% earliest_post_samps
    return(prune_samples(keep, phy))
}
ps_2_4 <- filter_days(ps_no_measure)

# 3. pre-FMT-R vs Post-FMT-R
ps_2 <- subset_samples(ps_2_4, group %in% c("pre-FMT-R", "R"))
m2 <- as(sample_data(ps_2), "data.frame")
m2$group2 <- as.character(m2$group)
m2$group2[m2$group2 == "R"] <- "Post-FMT-R"
sample_data(ps_2)$group2 <- factor(m2$group2, levels=c("pre-FMT-R", "Post-FMT-R"))
res_2 <- run_permanova(ps_2, "group2", strata_var="subject_id")
print(plot_pcoa_simple(res_2$filtered_ps, res_2$p_val, res_2$r2_val, "group2", "3. pre-FMT-R vs Post-FMT-R", simple_pal))

# 4. pre-FMT-NR vs Post-FMT-NR
ps_3 <- subset_samples(ps_2_4, group %in% c("pre-FMT-NR", "NR"))
m3 <- as(sample_data(ps_3), "data.frame")
m3$group2 <- as.character(m3$group)
m3$group2[m3$group2 == "NR"] <- "Post-FMT-NR"
sample_data(ps_3)$group2 <- factor(m3$group2, levels=c("pre-FMT-NR", "Post-FMT-NR"))
res_3 <- run_permanova(ps_3, "group2", strata_var="subject_id")
print(plot_pcoa_simple(res_3$filtered_ps, res_3$p_val, res_3$r2_val, "group2", "4. pre-FMT-NR vs Post-FMT-NR", simple_pal))

# 5. Post-FMT-R vs Post-FMT-NR
ps_4 <- subset_samples(ps_2_4, group %in% c("R", "NR"))
m4 <- as(sample_data(ps_4), "data.frame")
m4$group2 <- as.character(m4$group)
m4$group2[m4$group2 == "R"] <- "Post-FMT-R"
m4$group2[m4$group2 == "NR"] <- "Post-FMT-NR"
sample_data(ps_4)$group2 <- factor(m4$group2, levels=c("Post-FMT-R", "Post-FMT-NR"))
res_4 <- run_permanova(ps_4, "group2")
print(plot_pcoa_simple(res_4$filtered_ps, res_4$p_val, res_4$r2_val, "group2", "5. Post-FMT-R vs Post-FMT-NR", simple_pal))

# 5-7 prep: include No_measure, apply same post-FMT filter
filter_days_with_nomeasure <- function(phy) {
    m <- as(sample_data(phy), "data.frame")
    keep <- rep(TRUE, nrow(m))
    is_post <- m$group %in% c("R", "NR", "No_measure_post-FMT")
    
    valid_post <- is_post & !is.na(m$days_num) & m$days_num >= 20 & m$days_num <= 40
    m_post_valid <- m[valid_post, ]
    m_post_valid <- m_post_valid[order(abs(m_post_valid$days_num - 30)), ]
    earliest_post_samps <- rownames(m_post_valid[!duplicated(m_post_valid$subject_id), ])
    
    keep[is_post] <- rownames(m)[is_post] %in% earliest_post_samps
    return(prune_samples(keep, phy))
}
ps_5_7 <- filter_days_with_nomeasure(ps_agg)

m57 <- as(sample_data(ps_5_7), "data.frame")
m57$time_group <- NA
m57$time_group[m57$group %in% c("pre-FMT-R", "pre-FMT-NR", "No_measure_pre-FMT")] <- "pre-FMT"
m57$time_group[m57$group %in% c("R", "NR", "No_measure_post-FMT")] <- "post-FMT"
sample_data(ps_5_7)$time_group <- m57$time_group

# 6. G3 irAEs: pre-FMT vs post-FMT
ps_5 <- subset_samples(ps_5_7, grade3 == "G3 irAEs" & !is.na(time_group))
sample_data(ps_5)$time_group <- as.factor(as.character(sample_data(ps_5)$time_group))
res_5 <- run_permanova(ps_5, "time_group", use_dataset = FALSE, strata_var="subject_id")
print(plot_pcoa_simple(res_5$filtered_ps, res_5$p_val, res_5$r2_val, "time_group", "6. G3 irAEs: pre-FMT vs post-FMT", simple_pal))

# 7. No G3 irAEs: pre-FMT vs post-FMT
ps_6 <- subset_samples(ps_5_7, grade3 == "No G3 irAEs" & !is.na(time_group))
sample_data(ps_6)$time_group <- as.factor(as.character(sample_data(ps_6)$time_group))
res_6 <- run_permanova(ps_6, "time_group", use_dataset = FALSE, strata_var="subject_id")
print(plot_pcoa_simple(res_6$filtered_ps, res_6$p_val, res_6$r2_val, "time_group", "7. No G3 irAEs: pre-FMT vs post-FMT", simple_pal))

# 8. Post-FMT: No G3 vs G3 irAEs
ps_7 <- subset_samples(ps_5_7, time_group == "post-FMT" & grade3 %in% c("G3 irAEs", "No G3 irAEs"))
sample_data(ps_7)$grade3 <- as.factor(as.character(sample_data(ps_7)$grade3))
res_7 <- run_permanova(ps_7, "grade3", use_dataset = FALSE)
print(plot_pcoa_simple(res_7$filtered_ps, res_7$p_val, res_7$r2_val, "grade3", "8. Post-FMT: No G3 vs G3 irAEs", simple_pal))

dev.off()
