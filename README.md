# FMT-meta-analysis

This repository contains the complete analytical pipelines and code required to reproduce all figures, tables, and statistical analyses for the FMT meta-analysis study (Fecal microbiota transplantation in immuno-oncology: clinical relevance of bacterial engraftment and loss in patients with solid tumors).

Input data

All downstream analyses and statistical modeling were conducted using unified study metadata (metadata.xlsx), which incorporated sample-level attributes, patient-level clinical variables, and exact administration timelines for antibiotics and corticosteroids, together with a SGB relative abundance matrix including 700 metagenomic samples (700otu.csv).

**1. Clinical response rates, safety meta-analysis, quality assessment (1_Figure1A-B_EDF3_SF2_SF3)**


Single-arm proportion meta-analyses were performed using Generalized Linear Mixed Models (GLMMs) with exact binomial likelihoods via metaprop (ORR_DCR_Safety.R), estimating pooled rates of Objective Response Rate (ORR), Disease Control Rate (DCR), and Grade ≥3 treatment-related adverse events across treatment lines and therapeutic regimens (Figure 1A-B, Supplementary Figures 2 & 3). Funnel plot asymmetry and potential publication bias across the included cohorts were evaluated using Egger's linear regression tests (EggerTest.R; Extended Data Figure 3). 
In parallel, risk of bias assessments for non-randomized (ROBINS-I) and randomized (RoB 2) studies were visualized using traffic-light and summary plots via robvis, alongside GRADE certainty of evidence profiles (ROBINS.R & Grade.R; Extended Data Figure 3).

**2. Associations between clinical baseline characteristics, treatment response, and adverse events (2_Figure1C-D_EDF4)**

Associations between patient baseline characteristics (including sex, age, BMI, number of FMT administrations, line of therapy, and donor identity) and clinical outcomes (objective response and Grade ≥3 irAEs) were evaluated using Fisher’s exact tests (Fisher_test.R), with distributions represented across proportional stacked bar charts (Figure 1D, Extended Data Figure 4).

**3. Gut microbiome beta-diversity and community dissimilarity (3_Figure2A_EDF5C_EDF7B)**

Gut microbial community structures and inter-individual dissimilarities were assessed using Jaccard and Bray-Curtis dissimilarity matrices, followed by Principal Coordinates Analysis (PCoA) and PERMANOVA (adonis2 via vegan) testing (beta_diversity.R). Compositional differences were evaluated across healthy FMT donors and pre- versus post-FMT recipients, as well as between post-FMT Responders and Non-responders (Figure 2A), pre-FMT Responders and Non-responders (Extended Data Figure 5C), and patients with versus without Grade ≥3 irAEs (Extended Data Figure 7B).

**4. Cohort sampling timeline and donor-to-recipient linkage (4_Figure_EDF5A-B)**

Study-wide donor-to-recipient linkage architectures, cohort allocations, sample sizes, and corresponding clinical response classifications were mapped using circular linkage diagrams (Diagram.R; Extended Data Figure 5A). In addition, longitudinal sample collection density across days since FMT was tracked across all recipients to map temporal sampling coverage (Diagram.R; Extended Data Figure 5B).

**5. Longitudinal strain engraftment, SGB loss, and mixed-effects modeling (5_Figure2B-F_EDF6A-D_EDF7_A_C-D_SF5A)**

Longitudinal microbial transmission and loss—including strain sharing rate, donor strain engraftment rate (DoSER), absolute SGB loss, and delta Bray-Curtis distance to donors—were evaluated using negative binomial GLMMs and linear mixed models (LMMs) with subject random intercepts (1_SSR_DoSER_Lost_comparison.R; Figures 2B–E, Extended Data Figures 7C–D, Supplementary Figure 5A). Independent non-FMT immunotherapy cohorts (PRIMM and TACITO placebo arms) and sensitivity analyses excluding antibiotic/corticosteroid-exposed patients, as well as across varying pre-FMT detection thresholds. Longitudinal trajectories up to 30 days post-FMT were visualized and modeled while controlling for sequencing depth, time points, and baseline richness (2_generate_line_plots.R; Figures 2B–F, Extended Data Figures 6A–D, Extended Data Figure 7A).

**6. Correlations among microbial engraftment, loss, and diversity metrics (6_Figure_EDF6E-H)**

Inter-metric correlations between strain loss rates, strain sharing rates (SSR), and donor engraftment (DoSER) at 1 month post-FMT were quantified using Spearman's rank correlation coefficients (correlation_lr_ssr_doser.R). Scatter plots and regression trajectories were evaluated separately within Responders and Non-responders to assess co-variation patterns (Extended Data Figures 6E–H).

**7. MaAsLin3 Identification of response- and toxicity-associated microbial taxa (7_Figure_EDF5E_EDF8_SF4)**

MaAsLin_taxonomy.R was applied to identify specific SGBs associated with clinical response and Grade ≥3 irAEs, adjusting for study cohort, longitudinal timepoint, sequencing depth, and patient random effects (Extended Data Figure 5E, Extended Data Figure 8, Supplementary Figure 4).

**8. Identification of Persistently Lost Bacterial Taxa in Responders (8_Figure3_SF5B-C_SF6-7)**

Recipient-specific bacterial loss frequencies relative to baseline carriage were tested using hypergeometric enrichment tests (phyper) (heatmap_loss_bacteria.R; Figure 3). A heatmap displaying the top 50 lost bacteria across cohorts in responders was established, and robustness was evaluated via leave-one-out sensitivity analyses, cross-cohort Jaccard similarity matrices, and carriage comparisons between healthy FMT donors and pre-treatment recipients (Figure 3, Supplementary Figure 5B-C, Supplementary Figure 6-7).

**9. MaAsLin3 Functional Metabolic Pathway Analysis (9_Figure4_SF8_SF9)**

HUMAnN unstratified functional pathway profiles were analyzed using MaAsLin3 (maaslin_biocyc.R) to identify differential pathways associated with post-FMT response and Grade ≥3 irAEs. Significant metabolic alterations were presented via volcano plots and Sankey diagrams linking specific metabolic pathways to functional categories (Figure 4, Supplementary Figures 8 & 9).
