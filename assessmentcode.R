#### Load libraries ####
library(ggplot2)
library(ggrepel)
library(reshape2)
library(amap)
library(clusterProfiler)
library(org.Hs.eg.db)
library(STRINGdb)
library(here)

# load tables into the environment 

em = read.table("EM.csv", header=TRUE, row.names=1, sep= "\t")
de_s_v_p = read.table("DE_Senes_vs_Prolif.csv", header=TRUE, row.names=1, sep= "\t")
de_smtd_v_p = read.table("DE_Senes_MtD_vs_Prolif.csv", header=TRUE, row.names=1, sep= "\t")
de_smtd_v_s = read.table("DE_Senes_MtD_vs_Senes.csv", header=TRUE, row.names=1, sep= "\t")
annotations = read.table("Human_Background_GRCh38.p13.csv", header=TRUE, row.names=1, sep= "\t")
ss = read.table("sample_sheet.csv", header=TRUE, row.names=1, sep= "\t")

# rename the column name in the sample_sheet
names(ss) = "sample_group"

# load functions into R as a library
source(here("functions.R"))

# generate plots from the de_workflow function
results_de_s_v_p = run_de_workflow(em, de_s_v_p, ss, annotations, 0.001, 2)
results_de_smtd_v_p = run_de_workflow(em, de_smtd_v_p, ss, annotations, 0.001, 2)
results_de_smtd_v_s =run_de_workflow(em, de_smtd_v_s, ss, annotations, 0.001, 2)

# save plots 
# PCA - same for all 
save_plot(results_de_s_v_p$ggp_pca, "PCA")

# density - slight variations 
save_plot(results_de_s_v_p$ggp_density, "de_svp_density")
save_plot(results_de_smtd_v_p$ggp_density, "de_smtdvp_density")
save_plot(results_de_smtd_v_s$ggp_density, "de_smtdvs_density")

# MA
save_plot(results_de_s_v_p$ggp_MA, "de_svp_ma")
save_plot(results_de_smtd_v_p$ggp_MA, "de_smtdvp_ma")
save_plot(results_de_smtd_v_s$ggp_MA, "de_smtdvs_ma")

# volcano 
save_plot(results_de_s_v_p$ggp_volcano, "de_svp_volcano")
save_plot(results_de_smtd_v_p$ggp_volcano, "de_smtdvp_volcano")
save_plot(results_de_smtd_v_s$ggp_volcano, "de_smtdvs_volcano")

# pathway analysis 
save_plot(results_de_s_v_p$pathway_results_regulated$ggp_up, "de_svp_up")
save_plot(results_de_s_v_p$pathway_results_regulated$ggp_down, "de_svp_down")
save_plot(results_de_smtd_v_p$pathway_results_regulated$ggp_up, "de_smtdvp_up")
save_plot(results_de_smtd_v_p$pathway_results_regulated$ggp_down, "de_smtdvp_down")
save_plot(results_de_smtd_v_s$pathway_results_regulated$ggp_up, "de_smtdvs_up")
save_plot(results_de_smtd_v_s$pathway_results_regulated$ggp_down, "de_smtdvs_down")

# boxplots corresponding to the pathway and volcano - supplementary figures
save_plot(results_de_s_v_p$ggp_top5_up_down$ggp_boxplot_down, "box_de_svp_down")
save_plot(results_de_s_v_p$ggp_top5_up_down$ggp_boxplot_up, "box_de_svp_up")
save_plot(results_de_smtd_v_p$ggp_top5_up_down$ggp_boxplot_down, "box_de_smtdvp_down")
save_plot(results_de_smtd_v_p$ggp_top5_up_down$ggp_boxplot_up, "box_de_smtdvp_up")
save_plot(results_de_smtd_v_s$ggp_top5_up_down$ggp_boxplot_down, "box_de_smtdvs_down")
save_plot(results_de_smtd_v_s$ggp_top5_up_down$ggp_boxplot_up, "box_de_smtdvs_up")

# comparison of differential datasets 
results_svp_smtdvp = run_comparison_workflow(de_s_v_p, de_smtd_v_p, ss, "de_s_v_p", "de_smtd_v_p", 0.001, 2)
results_svp_smtdvs = run_comparison_workflow(de_s_v_p, de_smtd_v_s, ss, "de_s_v_p", "de_smtd_v_s", 0.001, 2)
results_smtdvp_smtdvs = run_comparison_workflow(de_smtd_v_p, de_smtd_v_s, ss, "de_smtd_v_p", "de_smtd_v_s", 0.001, 2)
results_all = plot_signature(em, annotations, de_s_v_p, de_smtd_v_p, de_smtd_v_s, ss)

# fold - v- fold 
save_plot(results_svp_smtdvp$ggp_foldvfold, "svp_smtdvp_fvf")
save_plot(results_svp_smtdvs$ggp_foldvfold, "svp_smtdvs_fvf")
save_plot(results_smtdvp_smtdvs$ggp_foldvfold, "smtdvp_smtdvs_fvf")

results_svp_smtdvp$correlation
results_svp_smtdvs$correlation
results_smtdvp_smtdvs$correlation

# venn diagram all 
save_plot(results_all$venn_all, "venn_all")

# heatmap all 
save_plot(results_all$heatmap_all, "heatmap_all")

# signature counts 
results_all$signature_1
results_all$signature_2
results_all$signature_3
results_all$signature_4
results_all$signature_5
results_all$signature_6
results_all$signature_7
results_all$signature_8
results_all$signature_9
results_all$signature_10

# signatures relevant to this study
save_plot(results_all$results_signature_9$ggp_heatmap, "9_heatmap")
save_plot(results_all$results_signature_9$ggp_metagene, "9_metagene")

save_plot(results_all$results_signature_10$ggp_heatmap, "10_heatmap")
save_plot(results_all$results_signature_10$ggp_metagene, "10_metagene")
save_plot(results_all$results_signature_10$ggp_pathway, "10_pathway")

