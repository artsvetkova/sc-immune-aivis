i want you to take ⁠ baseline_predictions_with_datalabels.csv ⁠ and for each model label create barplots with fractions of dataset labels. so we could see how many cells are classified similarly (despite belonging to different labels). how it would be better to make it nice to look at. 

can you remove the cell pictograms next to the bars ? and as a separate plot to try (without editing the cell with the code for this plot, you just copy paste the cell and work in a copy) make it interactive? so we could, for example, point at the bar and it will show the fractions of each dataset type within a bar 

for the last one you send i think i would also refactor the whole html style (font, background page color) to make it less ai-ish 

how we can look deeper into our model’s regression weights and/or model performance in the context of these red ID-annotated cells. for example, how we can look closer into data CMP class (third row from below)? we have a perfect match between dataset label (CMP) and model label (also CMP) + this cell type is marked red and annotated, => should be a perfect match. but we can see that the model classified it competely differently into something unrelated (HSC/MPP, Megacaryocyte precursor, MEMP, etc.) how we can study it in the context of model weights? for more context: that’s my ipynb where i get this plot. model: Celltypist All_Immune_Low 

can maybe look into genes that contribute into each label? some weights and all this 

is it possible to apply the code to compare any label from the model to any label from the dataset? 

4_confusion_matrix.ipynb 

i have this notebook computing confusion matrix 

Can you tell us how we can most optimally determine the confusion matrix, which types are most interesting to look at by gene contributions, etc.? 

mean_gene_contibution.png 

atlas_label pred n pct is_expected reference ref_pct 

- 1504 Transitional B cells Naive B cells 1724 92.7 False Transitional B cells 5.0 

- 1638 central memory CD8-positive, alpha-beta T cell Tem/Trm cytotoxic T cells 1186 49.4 False Tcm/Naive cytotoxic T cells 25.7 

- 1759 effector memory CD8-positive, alpha-beta T cell Tem/Temra cytotoxic T cells 1182 49.2 False Tem/Trm cytotoxic T cells 43.6 

- 1857 gamma-delta T cells MAIT cells 769 32.0 False gamma-delta T cells 0.0 

- 1881 gamma-delta T cells Tem/Temra cytotoxic T cells 677 28.2 False gamma-delta T cells 0.0 

- 1575 central memory CD4-positive, alpha-beta T cell Tem/Effector helper T cells 577 24.0 False Tcm/Naive helper T cells 65.7 

- 1696 effector memory CD4-positive, alpha-beta T cell Tcm/Naive helper T cells 574 23.9 False Tem/Effector helper T cells 63.5 

- 1016 Memory B cells Naive B cells 257 10.7 False Memory B cells 88.3 784 Double-negative thymocytes Tem/Trm cytotoxic T cells 244 46.0 False Double-negative thymocytes 0.0 

- 778 Double-negative thymocytes Regulatory T cells 143 27.0 False Double-negative thymocytes 0.0 

- 1327 T cell Regulatory T cells 124 33.4 False Cycling T cells 16.4 781 Double-negative thymocytes Tcm/Naive helper T cells 87 16.4 False Double-negative thymocytes 0.0 

- 510 CMP HSC/MPP 77 38.9 False CMP 2.5 517 CMP Megakaryocyte precursor 73 36.9 False CMP 2.5 1332 T cell Tem/Temra cytotoxic T cells 72 19.4 False Cycling T cells 16.4 

- 817 ILC ILC3 51 46.8 False ILC 3.7 

label_weight reference_weight mean_scaled_expression label_score_term weight_difference margin_term 

gene_symbol_index TCL1A 0.382503 0.063435 5.476835 2.094908 0.319068 1.747485 IGHD 0.360210 0.098757 5.551810 1.999816 0.261453 1.451536 IGHM 0.308644 0.092914 3.688408 1.138405 0.215730 0.795699 YBX3 0.332101 -0.027331 1.774626 0.589355 0.359432 0.637857 NIBAN3 0.052521 -0.096073 3.464217 0.181945 0.148594 0.514763 PPP1R14A -0.055237 0.064447 4.264526 -0.235559 -0.119684 - 0.510395 

HRK -0.181191 0.087276 1.833349 -0.332186 -0.268467 -0.492193 CD79A-0.049758 0.100892 2.851682 -0.141895 -0.150651 -0.429607 VPREB3 -0.069428 0.074795 2.950472 -0.204844 -0.144222 - 0.425524 FCER2 0.091715 -0.086058 2.130348 0.195384 0.177773 0.378718 

is there any metric or other way to have this picking and comparison process automatized? 

to be honest I don’t like new plots that you suggested. the old plots from first version were clearer. here we can’t really undestand where we get these genes from. the old plots focus better. 

celltypist_correlation_heatmaps.ipynb 

we have this notebook with heatmaps of inter-model correlation between cells. i would like to connect them to our code. do you have ideas how to do it? 

okay it’s getting messy. i want to rebuild the notebook: 

1. we find candidates 

2. we draw for them regression coefficients, decision score difference, mean contribution score differences and mean gene contribution 

3. we save the candidates and related plots 

4. and then i want to connect corrplots for some model classes 

on some plots the legend covers the plot. the titles are also overlapping, and i don’t really understand how to adjust it. can you help me? 



gene_weights_by_label.ipynb
decision_score_difference.png
i just got this baseline prediction notebook, wut my colleague added new code after ## Gene weights for every model label. but right now i don’t really understand how to interpret this plot with Decision score difference. the rest of plots are more or less okay, but if you can also explain very in detail everything, that would be great



confusion_matrix.png
I have this confusion matrix. How else apart from looking at top contributing genes, we can check our model’s performance? 
Typically, I would like to take a look at ambiguous model labels, and inside each label I want to blood heat map with correlations of atlas cells against each other, so that we couldn't find interesting clusters from the original labels. 
Which correlation metric would fit here the best?

Please give me some basic code with an example of such correlation plot. 

my local paths:
# Project paths
root_dir = '/Users/artsvetkova/Studies/_JKU/3rd_semester/AI and Visualization/UE'
sample_ids_path = os.path.join(root_dir, 'data/iha_sample_ids.csv')
output_dir = os.path.join(root_dir, 'output')
# os.makedirs(output_dir, exist_ok = True)

# The dataset is large, => extract by chunks and combine everything into one file
# parts_dir = os.path.join(output_dir, '_iha_extract_parts')
# os.makedirs(parts_dir, exist_ok = True)
# raw_H5AD = os.path.join(output_dir, 'iha_expression_raw.h5ad')
# raw_model_H5AD = os.path.join(output_dir, 'iha_expression_raw_model_genes.h5ad')
prep_model_H5AD = os.path.join(output_dir, 'iha_expression_prepared_model_genes.h5ad')
# prep_all_H5AD = os.path.join(output_dir, 'iha_expression_prepared_all_genes.h5ad')

# Files for the separate model-gene workflow
aux_csvs = os.path.join(output_dir, 'aux_CSVs')
os.makedirs(aux_csvs, exist_ok = True)
# model_genes_csv = os.path.join(aux_csvs, 'model_genes.csv')
# model_genes_match_csv = os.path.join(aux_csvs, 'model_genes_match_csv.csv')
# Relabelling for synonimical dataset labels. Performed manually
label_mapping_csv = os.path.join(aux_csvs, 'dataset_label_mapping.csv')
# Crosswalk candidates to organize cell types
crosswalk_csv = os.path.join(aux_csvs, 'model_crosswalk_candidates.csv')

# outputs
predictions_with_datalabels_path = os.path.join(output_dir, 'baseline_predictions_with_datalabels.csv')
decision_matrix_path = os.path.join(output_dir, 'baseline_decision_matrix.csv')

label_change_dir = os.path.join(output_dir, 'label_change')
os.makedirs(label_change_dir, exist_ok=True)



cell_correlation.ipynb
My table with cell type orders look like this:

celltypist_label	high_hierarchy_group	order
Naive B cells	B cells	0
Memory B cells	B cells	1
Age-associated B cells	B cells	2
Transitional B cells	B cells	3
B cells	B cells	4
Proliferative germinal center B cells	B cells	5
Plasma cells	Plasma cells	6
Plasmablasts	Plasma cells	7

etc. 

and

atlas_label	high_hierarchy_group	order
Naive B cells	B cells	0
Memory B cells	B cells	1
Be cell	B cells	2
Transitional B cells	B cells	3
Plasma cells	Plasma cells	4
Tcm/Naive helper T cells	T cells	5
central memory CD4-positive, alpha-beta T cell	T cells	6
naive regulatory T cell	T cells	7
etc. 

I want to iterate over each celltypist_label and get these correlation heat maps for each label. 




During the sun correctly that for each plot you take only some parts of the cells classified into this model class?



To be honest, I want to have an opportunity to have a look at the whole cluster



Wait, why do you load adata in each iteration? It's too computationally heavy



Yes, and I would also like to remove the information about donors. 



it’s still quite difficult to interpret. 
What if we make our cell order differently? You are doing clusterization right now, but what if we first order sells class by class? I mean, for example, at first we compare between each other only naive B cells, we compare memory B cells, and so on?
