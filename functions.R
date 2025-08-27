# This script contains functions for each of the plots created
# This script also contains a function for a workflow which takes the EM, DE, and SS tables and parses/manipulates them to prepare the necessary tables so the data can be used to create the plots 
# this script uses a strict adjusted p cutoff of 0.001 and absolute log2fold of 2

#### Theme ####
my_theme =  theme(
  plot.title = element_text(size = 15, face = "bold"), # font size of the plot title is set to 15 and bold 
  axis.title = element_text(size = 12), # font size of the axis titles are set to 12 
  axis.text = element_text(size = 9), # font size of the axis values are set to 9 
  legend.title = element_text(size = 12, face = "bold"), # font size of the legend title is set to 12 and bold
  legend.text = element_text(size = 9), # font size of the text in the legend is set to 9 
  panel.background = element_rect(fill = "#f2f2f2"), # color of the panel background is set to #f2f2f2
  panel.grid.major = element_line(color = "#cccccc", linetype = "solid"), # major panel lines are solid and set to #cccccc
  panel.grid.minor = element_line(color = "#cccccc", linetype = "solid"), # minor panel lines are solid and set to #cccccc
  plot.background = element_rect(fill = "white"), # background of the entire image is set to white 
  plot.margin = margin(0.1, 0.1, 0.1, 0.1, "cm"), # chart margins are set to 0.1 on all sides 
  plot.title.position = "plot", # title is aligned with the entire plot area
  legend.position = "right", # legend is on the right of the plot 
  legend.key.size = unit(0.5, "cm") # the size between elements in the legend is set to 0.5
)

#### Color Palette ####
# for division by sample group 
palette = colorRampPalette(c("#644618", "#274e13", "#9fc5e8"))
sample_group_colors = palette(3)

# gradient division for expression values 
palette_2 = colorRampPalette(c("#2f1c16", "#e27326", "#e8b443"))
expression_colors = palette_2(3)

# expression levels for significant genes based on sample group 
palette_3 = colorRampPalette(c("#9ce2f2", "#ace9bd", "#7c788b"))
significant_genes_colors = palette_3(3)

#### PCA Function for PC1 vs PC2 ####
make_pc1_pc2 = function(color_groups, e_data)
{
  # scale data using the scale() function 
  em_scaled = na.omit(data.frame(t(scale(t(e_data)))))
  
  # run PCA - get the coordinates 
  xx = prcomp(t(em_scaled))
  pca_coordinates = data.frame(xx$x)
  
  # get the percent variation
  vars = apply(xx$x, 2, var)
  prop_x = round(vars["PC1"] / sum(vars),4) * 100
  prop_y = round(vars["PC2"] / sum(vars),4) * 100
  x_axis_label = paste("PC1 (" ,prop_x, "%)", sep="")
  y_axis_label = paste("PC2 (" ,prop_y, "%)", sep="")
  
  # plot the PCA plot using ggplots
  ggp = ggplot(pca_coordinates, aes(x=PC1, y= PC2, color = color_groups)) +
    geom_point(size = 4) +
    scale_color_manual(values = sample_group_colors) +
    labs(title = "PCA", x= x_axis_label, y= y_axis_label, color = "Color Groups") +
    my_theme
  
  return(ggp)
}

#### Volcano Plot ####
make_volcano = function(master, master_sig, p_threshold, fold_threshold)
{
  # get significant genes 
  master_sig_up = subset(master_sig, log2fold > fold_threshold)
  master_sig_down = subset(master_sig, log2fold < -fold_threshold)
  
  master_non_sig = subset(master, p.adj > p_threshold |(log2fold < fold_threshold & log2fold > -fold_threshold))
  
  # assign significant genes a direction for colors 
  master_non_sig$direction = "A"
  master_sig_up$direction = "B"
  master_sig_down$direction = "C"
  master = rbind(master_non_sig, master_sig_up, master_sig_down)
  
  # get top 5 genes for labels
  master_sig_up_top5 = master_sig_up[1:5,]
  master_sig_down_top5 = master_sig_down[1:5,]
  
  # plot 
  ggp_volcano = ggplot(master, aes(x=log2fold, y=mlog10p)) + 
    geom_point(aes(colour="A"), show.legend = FALSE) + 
    geom_point(data=master_sig_up, aes(colour="B")) +
    geom_point(data=master_sig_down, aes(colour="C")) +
    labs(title= "Volcano Plot", x= "Log 2 Fold", y= "-log10p", color = "Expression") +
    scale_colour_manual(values = expression_colors, labels = c("Not Changed", "Upregulated", "Downregulated")) +
    geom_vline(xintercept= -1, linetype="dashed", color = "#8c8c8c", size=0.5) +
    geom_vline(xintercept= 1, linetype="dashed", color = "#8c8c8c", size=0.5) + 
    geom_hline(yintercept=-log10(0.05), linetype="dashed", color = "#8c8c8c", size=0.5) +
    geom_label_repel(data=master_sig_up_top5, aes(label=rownames(master_sig_up_top5), colour = "A"), show.legend=FALSE, nudge_x = 10, nudge_y = 10) +
    geom_label_repel(data=master_sig_down_top5, aes(label=rownames(master_sig_down_top5), colour = "A"), show.legend=FALSE, nudge_x = -10, nudge_y = -10) +
    my_theme
  
  return(ggp_volcano)
}

#### MA Plot ####
make_MA = function(master, master_sig, p_threshold, fold_threshold)
{
  # get significant genes 
  master_sig_up = subset(master_sig, log2fold > fold_threshold)
  master_sig_down = subset(master_sig, log2fold < -fold_threshold)
  
  master_non_sig = subset(master, p.adj > p_threshold |(log2fold < fold_threshold & log2fold > -fold_threshold))
  
  # assign significant genes a direction 
  master_non_sig$direction = "D"
  master_sig_up$direction = "E"
  master_sig_down$direction = "F"
  master = rbind(master_non_sig, master_sig_up, master_sig_down)
  
  # get top 5 genes for labels
  master_sig_up_top5 = master_sig_up[1:5,]
  master_sig_down_top5 = master_sig_down[1:5,]
  
  #plot
  ggp_MA = ggplot(master, aes(x=log10(mean), y=log2fold)) + 
    geom_point(data=master, aes(colour="D"), show.legend = FALSE) + 
    geom_point(data=master_sig_up, aes(colour= "E")) +
    geom_point(data=master_sig_down, aes(colour="F")) +
    labs(title= "MA Plot", x= "Log10(Mean)", y= "Log 2 Fold", color = "Expression") +
    scale_colour_manual(values = expression_colors, labels = c("Not Changed", "Upregulated", "Downregulated")) +
    geom_hline(yintercept= -1, linetype="dashed", color = "#8c8c8c", size=0.5) +
    geom_hline(yintercept= 1, linetype="dashed", color = "#8c8c8c", size=0.5) + 
    geom_vline(xintercept=-log10(0.05), linetype="dashed", color = "#8c8c8c", size=0.5) +
    geom_label_repel(data=master_sig_up_top5, aes(label=rownames(master_sig_up_top5), colour = "D"), show.legend=FALSE, nudge_y = 5) +
    geom_label_repel(data=master_sig_down_top5, aes(label=rownames(master_sig_down_top5), colour = "D"), show.legend=FALSE, nudge_y = -5) +
    my_theme
  
  return(ggp_MA)
}

#### Expression Density Plot ####
make_density = function(em_symbols)
{
  # top 12 genes
  em_subset = em_symbols[, 1:9]
  
  # melt em table to get the data in the right format
  em.m = melt(em_subset)
  
  # plot 
  ggp_density = ggplot(em.m, aes(x=log10(value+0.001))) +
    facet_wrap(~variable, ncol=3) +
    geom_density(fill= "#9e5100", alpha = 1.5) +
    labs(title = "Density Plot", x = "log10", y = "Density", fill = "Sample Group") + 
    my_theme
  
  return(ggp_density)
}

#### Plot for 1 Gene ####
# this function takes in all tables and manipulates them to get the em_symbols because the rest of the workflow is done in the de_workflow function so in order to get a plot for 1 gene by name the table creation is done internally to this function
make_gene_boxplot = function(em, de, annotations, ss, gene, geom_type)
{
  # create master table by merging the em, de, and annotation tables by column 0 of x and y
  master = merge(em, annotations, by.x=0, by.y=0)
  master = merge(de, master, by.x = 0, by.y = 1)
  
  # change the row names in the master table
  row.names(master) = master[,"SYMBOL"]
  
  # create an em symbols table where the row names are the gene name and not the EnsemblID
  em_symbols = master[,row.names(ss)]
  
  # create em symbols scaled where the transposed data from em_symbols is standardized 
  # the mean = 0 and standard deviation = 1 for each column
  em_scaled = na.omit(data.frame(t(scale(t(em_symbols)))))
  
  
  gene_data = em_scaled[gene,]
  gene_data = data.frame(t(gene_data))
  gene_data$sample_group = ss$sample_group
  names(gene_data) = c("expression","sample_group")
  
  # plot 
  ggp_gene_boxplot = ggplot(gene_data, aes(x = sample_group, y = expression, fill = sample_group)) + 
    geom_type() +
    labs(title = paste("Expression Levels:", gene), x = "Sample Group", y = "Mean Expression", fill = "Sample Group") +
    scale_fill_manual(values = significant_genes_colors) +
    my_theme
  
  return(ggp_gene_boxplot)
}

#### Top 6 Sig Genes Plots ####
make_top6plot = function(em_scaled, ss, master_sig, geom_type)
{
  # get the top 6 genes from the master_sig table 
  candidate_genes = master_sig[1:6,]
  candidate_genes = row.names(candidate_genes)
  
  # get the em_scaled data for each of the candidate genes, make that into a dataframe, and associate it with the sample group values from the ss 
  gene_data = em_scaled[candidate_genes,]
  gene_data = data.frame(t(gene_data))
  gene_data$sample_group = ss$sample_group
  gene_data.m = melt(gene_data, id.vars = "sample_group")
  
  # plot 
  ggp_top6plot = ggplot(gene_data.m, aes(x = sample_group, y = value, fill = sample_group)) + 
    geom_type() +
    labs(title = "Top 6 Significant Genes", x = "Sample Group", y = "Mean Expression", fill = "Sample Group") +
    scale_fill_manual(values = significant_genes_colors) +
    facet_wrap(~variable, ncol=3, scales = "free_y") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), aspect.ratio = 1) +
    my_theme
  
  return(ggp_top6plot)
}

#### Boxplot for Top 5 Up/Downregulated Genes ####
make_top5_up_down = function(master_sig, em_scaled, ss)
{
  # get the top 5 upregulated/downregulated genes in the master sig table by subsetting them
  candidate_genes_up_top_5 = row.names(subset(master_sig, log2fold > 2)[1:5,])
  candidate_genes_down_top_5 = row.names(subset(master_sig, log2fold < 2)[1:5,])
  
  # make boxplots for the upregulated genes 
  gene_data = em_scaled[candidate_genes_up_top_5,]
  gene_data = data.frame(t(gene_data))
  gene_data$sample_group = ss$sample_group
  gene_data.m = melt(gene_data, id.vars = "sample_group")
  
  ggp_boxplot_up = ggplot(gene_data.m, aes(x = reorder(sample_group, + value), y = value, fill = sample_group)) + 
    geom_boxplot() +
    scale_fill_manual(values = significant_genes_colors) +
    labs(title = "Top 5 Upregulated Genes", x = "Sample Group", y = "Mean Expression", fill = "Sample Group") +
    facet_wrap(~variable, ncol=5) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    my_theme 
  
  # make boxplots for the downregulated genes
  gene_data = em_scaled[candidate_genes_down_top_5,]
  gene_data = data.frame(t(gene_data))
  gene_data$sample_group = ss$sample_group
  gene_data.m = melt(gene_data, id.vars = "sample_group")
  
  ggp_boxplot_down = ggplot(gene_data.m, aes(x = reorder(sample_group, -value), y = value, fill = sample_group)) + 
    geom_boxplot() +
    scale_fill_manual(values = significant_genes_colors) +
    labs(title = "Top 5 Downregulated Genes", x = "Sample Group", y = "Mean Expression", fill = "Sample Group") +
    facet_wrap(~variable, ncol=5) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    my_theme 
  
  results = list("ggp_boxplot_up" = ggp_boxplot_up, "ggp_boxplot_down" = ggp_boxplot_down)
  
  return(results)
  
}
#### Heatmap Function ####
make_heatmap = function(e_data, sig_genes)
{
  # get the candidate data from the significant genes in the em_scaled table using the expression table and vector of genes
  e_data_scaled_candidates = na.omit(data.frame(t(scale(t(e_data[sig_genes,])))))
  hm.matrix = as.matrix(e_data_scaled_candidates)
  
  # get the y clustering using spearman 
  y.dist = Dist(hm.matrix, method="spearman")
  y.cluster = hclust(y.dist, method="average")
  y.dd = as.dendrogram(y.cluster)
  y.dd.reorder = reorder(y.dd,0,FUN="average")
  y.order = order.dendrogram(y.dd.reorder)
  hm.matrix_clustered = hm.matrix[y.order,]
  
  # melt the matrix to plot it 
  hm.matrix_clustered = melt(hm.matrix_clustered)
  
  # plot
  ggp_heatmap = ggplot(hm.matrix_clustered, aes(x=Var2, y=Var1, fill=value)) + 
    geom_tile() + 
    scale_fill_gradientn(colors = expression_colors, limits = c(-2, 2)) + # note that this code uses the 3 distinct colors in my color palette created to emphasize the differences in sections of the heatmap; using colors = colorRampPalette(c("#2f1c16", "#e27326", "#e8b443"))(100) would use 100 colors in between those picked but I opted to not do that for this assignment to get more of a clear distunction 
    labs(title = "Heatmap", x = "Sample Group", y = "Gene ID") +
    theme(axis.text.y = element_blank(), axis.text.x = element_blank(), axis.ticks=element_blank(), legend.title = element_blank(), legend.spacing.x = unit(0.25, 'cm')) +
    my_theme
  
  return(ggp_heatmap)
}

#### Rug ####
make_rug = function(ss)
{
  # use as.factor to get the groups from the sample sheet and melt them 
  groups_data = as.matrix(as.numeric(as.factor(ss$sample_group)))
  groups_data = melt(groups_data)
  
  # create rug 
  ggp_rug = ggplot(groups_data, aes(x = Var1, y = Var2, fill = value)) + 
    geom_tile() + 
    scale_fill_gradientn(colors = sample_group_colors) +
    my_theme
  
  return(ggp_rug)
}

#### Fold - v - Fold ####
make_foldvfold = function(de_master, de_1, de_2, de_1_name, de_2_name)
{
  # plot
  ggp_foldvfold = ggplot(de_master, aes(x= log2fold.1, y= log2fold.2)) + 
    geom_point(color = "#006fb1") +
    labs(title = "Fold - vs - Fold", x = paste("log2fold:", de_1_name), y = paste("log2fold:", de_2_name)) +
    my_theme
  
  return(ggp_foldvfold)
}

#### Venn Diagram ####
make_venn = function(de_master, sig_de_1, sig_de_2, de_1_name, de_2_name)
{
  # list of the vectors of significant genes but in a format where the name of the de table is used as the label for the venn diagram circle
  venn_data = setNames(list(sig_de_1, sig_de_2), c(de_1_name, de_2_name))
  
  # plot 
  ggp_venn = plot(euler(venn_data, shape = "ellipse"), quantities = TRUE, fill = c("#00385a", "#f5f4fc"), alpha = 0.5, main = "Venn Diagram")
  
  # correlation and p-value for the plot (spearman correlation coefficient)
  correlation = cor.test(de_master$log2fold.1, de_master$log2fold.2, method = "spearman", exact = FALSE)
  
  # list of all results to return
  results = list("ggp_venn" = ggp_venn, "correlation" = correlation)
  
  return(results)
}

#### Pathway Analysis ####
make_pathway = function(sig_genes, id_type, org.db, ontology, plot_type)
{
  # converts from ensembl Symbols to Entrez - needed for cluster profiler
  sig_genes = bitr(sig_genes, fromType = id_type, toType = "ENTREZID", OrgDb = org.db)
  
  # gets the enrichment
  enriched_gene_sets = enrichGO(gene = sig_genes$ENTREZID,OrgDb = org.db, readable = T,ont = ontology, pvalueCutoff = 0.001, qvalueCutoff = 0.10)
  
  # plot the enriched ontologies in various different ways:
  ggp = plot_type(enriched_gene_sets, showCategory=10) 
  
  # create a list to return
  results = list("top10_barplot" = ggp, "enriched_gene_sets" = enriched_gene_sets)
  
  return(results)
}

#### Pathway - Significance ####
pathway_analysis_significance = function(sig_genes, em_scaled)
  # for simplicity, this function uses the type "SYMBOL" and the OrgDb org.Hs.eg.db
{
  # converts from ensembl Symbols to Entrez - needed for cluster profiler
  sig_genes = bitr(sig_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  
  # gets the enrichment
  ora_result = enrichGO(gene = sig_genes$ENTREZID, OrgDb = org.Hs.eg.db, readable = T,ont = "BP", pvalueCutoff = 0.001, qvalueCutoff = 0.10)
  
  # get a list of the significant genes in the most enriched ORA gene set
  gene_sets = ora_result$geneID
  description = ora_result$Description
  p.adj = ora_result$p.adjust
  
  ora_results_table = data.frame(cbind(gene_sets, p.adj))
  row.names(ora_results_table) = description
  
  enriched_gene_set = as.character(ora_results_table [1,1])
  candidate_genes = unlist(strsplit(enriched_gene_set, "/"))
  
  gene_data_ora = em_scaled[candidate_genes,]
  gene_data_ora = data.frame(t(gene_data_ora))
  gene_data_ora$sample_group = ss$sample_group
  gene_data_ora.m = melt(gene_data_ora, id.vars = "sample_group")
  
  # pathway boxplot 
  pathway_boxplot = ggplot(gene_data_ora.m, aes(x = variable, y = value, fill = sample_group)) + 
    geom_boxplot() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    my_theme
  
  # pathway heatmap
  pathway_heatmap = make_heatmap(em_scaled, candidate_genes)
  
  # string plot data 
  candidate_genes_table = data.frame(candidate_genes)
  names(candidate_genes_table) = "gene"
  
  string_db = STRINGdb$new(version="11.5", species=9606, score_threshold=200, network_type="full", input_directory="")
  string_mapped = string_db$map(candidate_genes_table, "gene", removeUnmappedRows = TRUE )
  string_plot = string_db$plot_network(string_mapped)
  
  # return a list of the results 
  results = list("pathway_boxplot" = pathway_boxplot, "pathway_heatmap" = pathway_heatmap, "string_plot" = string_plot)
  
  return(results)
}

#### Pathway - Up/Downregulated ####
make_pathway_regulated = function(master_sig, id_type, OrgDb, p_threshold, fold_threshold)
{
  # get the significantly up and downregulated genes from the master table
  master_sig_up = subset(master_sig, log2fold > fold_threshold)
  master_sig_down = subset(master_sig, log2fold < -fold_threshold)
  
  # get the names of these genes 
  sig_genes_up = row.names(master_sig_up)
  sig_genes_down = row.names(master_sig_down)
  
  # ORA
  sig_genes_up_entrez = bitr(sig_genes_up, fromType = id_type, toType = "ENTREZID", OrgDb = OrgDb)
  ora_results_sig_genes_up = enrichGO(gene = sig_genes_up_entrez$ENTREZID, OrgDb = OrgDb, readable = T, ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.10)
  
  sig_genes_down_entrez = bitr(sig_genes_down, fromType = id_type, toType = "ENTREZID", OrgDb = OrgDb)
  ora_results_sig_genes_down = enrichGO(gene = sig_genes_down_entrez$ENTREZID, OrgDb = OrgDb, readable = T, ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.10)
  
  # plot
  ggp_up = dotplot(ora_results_sig_genes_up, showCategory=10)
  ggp_down = dotplot(ora_results_sig_genes_down, showCategory=10)

  # create a list to return
  results = list("ggp_up" = ggp_up, "ggp_down" = ggp_down)
  
  return(results)
}

#### GSEA Analysis ####
make_GSEA = function(master, OrgDb)
{
  # get log2fold change from master table 
  gsea_input = master$log2fold
  
  # make a vector of gene names from the master table and omit na values
  names(gsea_input) = row.names(master)
  gsea_input = na.omit(gsea_input)
  
  # sort the list in decreasing order for clusterProfiler
  gsea_input = sort(gsea_input, decreasing = TRUE)
  
  # get the results 
  gse_results = gseGO(geneList=gsea_input, ont ="BP", keyType = "SYMBOL", nPerm = 10000, minGSSize = 3, maxGSSize = 800, pvalueCutoff = 0.001, verbose = TRUE, OrgDb = OrgDb, pAdjustMethod = "none")
  
  ggp_GSEA = ridgeplot(gse_results)
  
  return(ggp_GSEA)
}

#### DE Workflow ####
run_de_workflow = function(em, de, ss, annotations, p_threshold, fold_threshold)
{
  # create master table by merging the em, de, and annotation tables by column 0 of x and y
  master = merge(em, annotations, by.x=0, by.y=0)
  master = merge(de, master, by.x = 0, by.y = 1)
  
  # change the row names in the master table
  row.names(master) = master[,"SYMBOL"]
  
  # remove na’s using na.omit & order by p values
  master = na.omit(master)
  master = master[order(master[,"p.adj"]),]
  
  # create new columns for the mean, significance, and the -log10p
  master$mean = rowMeans(master[,2:10])
  master$sig = as.factor(master$p.adj < p_threshold & abs(master$log2fold) > fold_threshold)
  master$mlog10p = -log10(master$p.adj)
  
  # replace the Inf values in the mlog10p column with 350 (number larger than the largest finite number which already exists in the column)
  master$mlog10p = replace(master$mlog10p, is.infinite(master$mlog10p), 350)
  
  # create the sig_genes table by subsetting the master table where significance is true 
  master_sig = subset(master, sig==TRUE)
  sig_genes = row.names(master_sig)
  
  # create an em symbols table where the row names are the gene name and not the EnsemblID
  em_symbols = master[,row.names(ss)]
  
  # create em symbols scaled where the transposed data from em_symbols is standardized 
  # the mean = 0 and standard deviation = 1 for each column
  em_scaled = na.omit(data.frame(t(scale(t(em_symbols)))))
  
  # create em sig by subsetting the significant genes from em_symbols and do the same for em_scaled
  em_symbols_sig = em_symbols[sig_genes,]
  em_scaled_sig = em_scaled[sig_genes,]
  
  # create PCA Plot 
  ggp_pca = make_pc1_pc2(ss$sample_group, em)
  
  # create volcano plot 
  ggp_volcano = make_volcano(master, master_sig, p_threshold, fold_threshold)
  
  # create boxplots for the up and downregulated genes that are signifincat in the volcano plot 
  ggp_top5_up_down = make_top5_up_down(master_sig, em_scaled, ss)
  
  # create MA plot 
  ggp_MA = make_MA(master, master_sig, p_threshold, fold_threshold)
  
  # create density plot 
  ggp_density = make_density(em_symbols)
  
  # create boxplot for the top 6 significant genes 
  ggp_boxplot = make_top6plot(em_scaled, ss, master_sig, geom_boxplot)
  
  # create violin plot for the top 6 significant genes 
  ggp_violinplot = make_top6plot(em_scaled, ss, master_sig, geom_violin)
  
  # create jitter plot for the top 6 significant genes 
  ggp_jitterplot = make_top6plot(em_scaled, ss, master_sig, geom_jitter)
  
  # create heatmap 
  ggp_heatmap = make_heatmap(em_scaled_sig, sig_genes)
  
  # create a rug for the heatmap
  ggp_rug = make_rug(ss)
  
  # run the pathway analysis using the org.Hs.eg.db for different plot types - keeping BP for the ontology 
  pathway_results_barplot = make_pathway(sig_genes, "SYMBOL", org.Hs.eg.db, "BP", barplot)
  pathway_results_dotplot = make_pathway(sig_genes, "SYMBOL", org.Hs.eg.db, "BP", dotplot)
  pathway_results_goplot = make_pathway(sig_genes, "SYMBOL", org.Hs.eg.db, "BP", goplot)
  
  # pathway analysis for the enriched ORA gene set 
  ORA_significance_plots = pathway_analysis_significance(sig_genes, em_scaled)
  
  # run pathway analysis for up/downregulated genes 
  pathway_results_regulated = make_pathway_regulated(master_sig, "SYMBOL", org.Hs.eg.db, 0.001, 2)
  
  # run GSEA analysis - BP is set as ontology 
  ggp_GSEA = make_GSEA(master, org.Hs.eg.db)
  
  # list of all results to return
  results = list("master" = master, "master_sig" = master_sig , "sig_genes" = sig_genes, "em_symbols" = em_symbols, "em_scaled" = em_scaled, "em_symbols_sig" = em_symbols_sig, "em_scaled_sig" = em_scaled_sig, "ggp_pca" = ggp_pca, "ggp_volcano" = ggp_volcano, "ggp_top5_up_down" = ggp_top5_up_down, "ggp_MA" = ggp_MA, "ggp_density" = ggp_density, "ggp_boxplot" = ggp_boxplot, "ggp_violinplot" = ggp_violinplot, "ggp_jitterplot" = ggp_jitterplot, "ggp_heatmap" = ggp_heatmap, "ggp_rug" = ggp_rug, "pathway_results_barplot" = pathway_results_barplot, "pathway_results_dotplot" = pathway_results_dotplot, "pathway_results_goplot" = pathway_results_goplot, "ORA_significance_plots" = ORA_significance_plots, "pathway_results_regulated" = pathway_results_regulated, "ggp_GSEA" = ggp_GSEA) 
  
  return(results)
}

#### Comparison Workflow ####
run_comparison_workflow = function(de_1, de_2, ss, de_1_name, de_2_name, p_threshold, fold_threshold)
{
  # add significance column to the de tables
  de_1$sig = as.factor(de_1$p.adj < p_threshold & abs(de_1$log2fold) > fold_threshold)
  de_2$sig = as.factor(de_2$p.adj < p_threshold & abs(de_2$log2fold) > fold_threshold)
  
  # merge the data into the master table 
  de_master = merge(de_1, de_2, by.x=0, by.y=0, suffixes=c(".1",".2"))
  
  # remove row names 
  row.names(de_master) = de_master$Row.names
  de_master$Row.names = NULL
  
  # merge the de_master table with the em and annotation tables
  master = merge(em, annotations, by.x=0, by.y=0)
  de_master = merge(de_master, master, by.x = 0, by.y = 1)
  
  # change the row names in de_master to the gene symbols 
  row.names(de_master) = de_master[,"SYMBOL"]
  
  # sig genes for each comparison
  sig_de_1 = row.names(subset(de_master, sig.1 == TRUE ))
  sig_de_2 = row.names(subset(de_master, sig.2 == TRUE ))
  sig_all = row.names(subset(de_master, sig.1 == TRUE & sig.2 == TRUE))
  
  # create fold - v- fold plot 
  ggp_foldvfold = make_foldvfold(de_master, de_1, de_2, de_1_name, de_2_name)
  
  # create venn diagram and correlation number 
  ggp_venn = make_venn(de_master, sig_de_1, sig_de_2, de_1_name, de_2_name)
  
  # list of all results to return
  results = list("ggp_foldvfold" = ggp_foldvfold, "ggp_venn" = ggp_venn$ggp_venn, "correlation" = ggp_venn$correlation)
  
  return(results)
}
#### Metagene ####
make_metagene = function(signature, e_data, ss)
{
  # scaled em of only the genes in signature 1
  signature = e_data[signature,]
  
  # column averages using the colSums() function
  signature_metagene = data.frame(colMeans(signature))
  
  # rename the column 
  names(signature_metagene) = "meta_expression"
  
  # add a new column for sample group
  signature_metagene$group = ss$sample_group
  
  # make a boxplot
  ggp_metagene = ggplot(signature_metagene, aes(x=group, y=meta_expression, fill=group)) + 
    geom_boxplot() +
    scale_fill_manual(values = significant_genes_colors) +
    labs(title = "Metagene Analysis", x = "Group", y = "Metagene Expression", fill = "Group") +
    my_theme
  
  return(ggp_metagene)
}

#### Individual Signature Function ####
make_individual_signature = function(e_data, signature, id_type, org.db) 
{
  ggp_heatmap = make_heatmap(e_data, signature)
  ggp_pathway = make_pathway(signature, id_type, org.db, "BP", barplot)
  ggp_metagene = make_metagene(signature, e_data, ss)
  
  results = list("ggp_heatmap" = ggp_heatmap, "ggp_pathway" = ggp_pathway, "ggp_metagene" = ggp_metagene)
  return(results) 
}

#### Signatures Function ####
plot_signature = function(em, annotations, de_1, de_2, de_3, ss)
{
  # add significance column to the de tables
  de_1$sig = as.factor(de_1$p.adj < 0.001 & abs(de_1$log2fold) > 2)
  de_2$sig = as.factor(de_2$p.adj < 0.001 & abs(de_2$log2fold) > 2)
  de_3$sig = as.factor(de_3$p.adj < 0.001 & abs(de_3$log2fold) > 2)
  
  # merge the data into the master table 
  de_master = merge(de_1, de_2, by.x=0, by.y=0, suffixes=c(".1",".2"))
  
  # remove row names
  row.names(de_master) = de_master$Row.names
  de_master$Row.names = NULL
  
  # merge again 
  de_master = merge(de_master, de_3, by.x=0, by.y=0)
  
  # remove row names
  row.names(de_master) = de_master$Row.names
  de_master$Row.names = NULL
  
  # merge with em 
  master = merge(em, annotations, by.x=0, by.y=0)
  
  # remove row names
  row.names(master) = master$Row.names
  master$Row.names = NULL
  
  # merge again
  de_master = merge(master, de_master, by.x = 0, by.y = 0)
  row.names(de_master) = de_master[,"SYMBOL"]
  
  # and repeat 
  row.names(de_master) = de_master$SYMBOL
  de_master = na.omit(de_master)
  de_master = de_master[, -1]
  
  # em symbols and scaled for de master table
  de_master_em_symbols = de_master[,row.names(ss)]
  de_master_em_symbols.s = na.omit(data.frame(t(scale(t(de_master_em_symbols)))))
  
  # sig genes for each comparison
  sig_1 = row.names(subset(de_master, sig.1 == TRUE ))
  sig_2 = row.names(subset(de_master, sig.2 == TRUE ))
  sig_3 = row.names(subset(de_master, sig == TRUE ))
  sig_all = row.names(subset(de_master, sig.1 == TRUE & sig.2 == TRUE & sig == TRUE))
  
  # venn diagram for all 3 comparisons 
  venn_data = list("Senes_vs_Prolif" = sig_1, "Senes_MtD_vs_Prolif" = sig_2, "Senes_MtD_vs_Senes" = sig_3)
  venn_all = plot(euler(venn_data, shape = "ellipse"), quantities = TRUE, fill = c("#00385a", "#30333f", "#f5f4fc"), alpha = 0.5, main = "Venn Diagram")
  
  # heatmap for any comparison 
  sig_any = row.names(subset(de_master, sig.1 == TRUE | sig.2 == TRUE | sig == TRUE ))
  heatmap_all = make_heatmap(de_master_em_symbols.s, sig_any)
  
  # signatures 
  signature_1 = row.names(subset(de_master, (sig.1 == TRUE & log2fold.1 > 0) & (sig.2 == TRUE & log2fold.2 > 0) & (sig == TRUE & log2fold > 0)))
  signature_2 = row.names(subset(de_master, (sig.1 == TRUE & log2fold.1 < 0) & (sig.2 == TRUE & log2fold.2 < 0) & (sig == TRUE & log2fold < 0)))
  signature_3 = row.names(subset(de_master, (sig.1 == TRUE & log2fold.1 < 0) & (sig.2 == TRUE & log2fold.2 < 0) & (sig == TRUE & log2fold > 0)))
  signature_4 = row.names(subset(de_master, (sig.1 == TRUE & log2fold.1 < 0) & (sig.2 == TRUE & log2fold.2 > 0) & (sig == TRUE & log2fold < 0)))
  signature_5 = row.names(subset(de_master, (sig.1 == TRUE & log2fold.1 < 0) & (sig.2 == TRUE & log2fold.2 > 0)))
  signature_6 = row.names(subset(de_master, (sig.1 == TRUE & log2fold.1 > 0) & (sig.2 == TRUE & log2fold.2 < 0)))
  signature_7 = row.names(subset(de_master, (sig.2 == TRUE & log2fold.2 < 0) & (sig == TRUE & log2fold > 0)))
  signature_8 = row.names(subset(de_master, (sig.2 == TRUE & log2fold.2 > 0) & (sig == TRUE & log2fold < 0)))
  signature_9 = row.names(subset(de_master, (sig.1 == TRUE & log2fold.1 < 0) & (sig == TRUE & log2fold > 0)))
  signature_10 = row.names(subset(de_master, (sig.1 == TRUE & log2fold.1 > 0) & (sig == TRUE & log2fold < 0)))
  
  results_signature_1 = make_individual_signature(de_master_em_symbols.s, signature_1, "SYMBOL", org.Hs.eg.db)
  results_signature_2 = make_individual_signature(de_master_em_symbols.s, signature_2, "SYMBOL", org.Hs.eg.db)
  #results_signature_3 = make_individual_signature(de_master_em_symbols.s, signature_3, "SYMBOL", org.Hs.eg.db)
  #results_signature_4 = make_individual_signature(de_master_em_symbols.s, signature_4, "SYMBOL", org.Hs.eg.db)
  #results_signature_5 = make_individual_signature(de_master_em_symbols.s, signature_5, "SYMBOL", org.Hs.eg.db)
  results_signature_6 = make_individual_signature(de_master_em_symbols.s, signature_6, "SYMBOL", org.Hs.eg.db)
  #results_signature_7 = make_individual_signature(de_master_em_symbols.s, signature_7, "SYMBOL", org.Hs.eg.db)
  results_signature_8 = make_individual_signature(de_master_em_symbols.s, signature_8, "SYMBOL", org.Hs.eg.db)
  results_signature_9 = make_individual_signature(de_master_em_symbols.s, signature_9, "SYMBOL", org.Hs.eg.db)
  results_signature_10 = make_individual_signature(de_master_em_symbols.s, signature_10, "SYMBOL", org.Hs.eg.db)
  
  # get a list of results to return
  results = list("venn_all" = venn_all, "heatmap_all" = heatmap_all, "results_signature_1" = results_signature_1, "results_signature_2" = results_signature_2, "results_signature_6" = results_signature_6, "results_signature_8" = results_signature_8, "results_signature_9" = results_signature_9, "results_signature_10" = results_signature_10, "signature_1" = signature_1, "signature_2" = signature_2, "signature_3" = signature_3, "signature_4" = signature_4, "signature_5" = signature_5, "signature_6" = signature_6, "signature_7" = signature_7, "signature_8" = signature_8, "signature_9" = signature_9, "signature_10" = signature_10)
  
  return(results)
}

#### Save Plots ####
save_plot = function(ggp, plot_name) {
  file_path = here(paste0(plot_name, ".png"))
  png(file_path, height = 2000, width = 2000, res = 300)
  print(ggp)
  dev.off()
}