library("ComplexHeatmap")
library("RColorBrewer")
library("viridis")
library("colorRamp2")
library("cluster")
library("ggplot2")

# change directory
working_dir <- "/Users/tipc/Lab/oroshigane/260319_CLR_raw/08_regression"
setwd(working_dir)

# read coefficient file
fname <-"coef_matrix.csv"
df <- read.csv(fname, row.names = 1, header = TRUE, stringsAsFactors = FALSE)

drugs <- c(
    'Gemcitabine', 'Oxaliplatin', 'Nab_Paclitaxel', 'Five_FU', 'Nivolumab', 'Irinotecan',
    'Bevacizumab', 'Cisplatin', 'S_1', 'Abemaciclib', 'Pembrolizumab', 'Carboplatin', 'Levofolinate',
    'Regorafenib', 'Fulvestrant', 'Capecitabine', 'Paclitaxel', 'Panitumumab', 'Cetuximab', 'Olaparib',
    'Trastuzumab', 'Goserelin'
)

mat <- as.matrix(df[drugs,])

# edit col names
colnames(mat) <- sub("^X", "", colnames(mat))
colnames(mat) <- gsub("\\.", "", colnames(mat))
colnames(mat) <- sub("EscherichiaShigella", "Escherichia-Shigella", colnames(mat))

# read phylum file
phylumfile <- "genus_phylum_table.csv"
phylumdf <- read.csv(phylumfile, row.names = 1, header = TRUE, stringsAsFactors = FALSE)
rownames(phylumdf) <- gsub("-", "", rownames(phylumdf))
rownames(phylumdf) <- gsub("\\[", "", rownames(phylumdf))
rownames(phylumdf) <- gsub("\\]", "", rownames(phylumdf))
rownames(phylumdf) <- sub("EscherichiaShigella", "Escherichia-Shigella", rownames(phylumdf))
phylumdf <- phylumdf[colnames(mat), ,drop = FALSE] 
phylum_factor <- factor(phylumdf$Phylum)

# confounders
# choose confounders to plot
confs <- c(
    "Age",
    "Sex",
    #"Pancreatic_cancer",
    #"Breast_cancer",
    #"Colorectal_Cancer",
    #"Head_and_neck_cancer",
    #"Hepatocellular_carcinoma",
    "Penicillin",
    "New_quinolone",
    "Tetracycline",
    "Cephem",
    "Sulfamethoxazole_Trimethoprim",
    "Normal_to_Diarrhea"
)

cmat <- as.matrix(df[confs,])

# edit cols
colnames(cmat) <- sub("^X", "", colnames(cmat))
colnames(cmat) <- gsub("\\.", "", colnames(cmat))
colnames(cmat) <- sub("EscherichiaShigella", "Escherichia-Shigella", colnames(cmat))

# ATC annotation
atcfile <- "/Users/tipc/Lab/oroshigane/atcdf.csv"
atcdf <- read.csv(atcfile, row.names = 1, header = TRUE, stringsAsFactors = FALSE)
atcdf <- atcdf[rownames(mat),]
rownames(atcdf) <- gsub("Five_FU", "5-FU", rownames(atcdf))
rownames(atcdf) <- gsub("S_1", "S-1", rownames(atcdf))
rownames(atcdf) <- gsub("_", "-", rownames(atcdf))

# read p value file
pvalname <-"p_matrix.csv"
pvaldf <- read.csv(pvalname, row.names = 1, header = TRUE, stringsAsFactors = FALSE)
pmat <- as.matrix(pvaldf)
# edit col names
colnames(pmat) <- sub("^X", "", colnames(pmat))
colnames(pmat) <- gsub("\\.", "", colnames(pmat))
colnames(pmat) <- sub("EscherichiaShigella", "Escherichia-Shigella", colnames(pmat))
pmat1 <- pmat[rownames(mat), colnames(mat)]
pmat2 <- pmat[rownames(cmat), colnames(cmat)]

# read silver table
silverfile <- "/Users/tipc/Lab/oroshigane/silver.csv"
silverdf <- read.csv(silverfile, row.names = 1, header = TRUE, stringsAsFactors = FALSE)
silverdf <- silverdf[colnames(mat), colnames(silverdf)]

# define colors
phylum_col <- c('Firmicutes'= '#afeeee', 'Actinobacteriota'= "#f0aa7d", 
                'Bacteroidota' = "#db7093", 'Campilobacterota' = "#ffe4b5", 
                'Desulfobacterota' = "#ee82ee", 'Fusobacteriota' = "#dd6312",
                'Patescibacteria' = "#6495ed", 'Proteobacteria' = "#ecd236",
                'Synergistota' = "#8d8d1d", 'Verrucomicrobiota' = "#dc143c")
gram_col <- c('Gram-'='lightblue', 'Gram+'='lightpink', 'mixed'="lightgrey")
motility_col <- c('mixed'='lightgrey','Motile'="plum", 'Nonmotile'='yellowgreen')
phenotypes_col <- c('mixed'='lightgrey', 'Non-Pathogen'='lightblue', 'Pathogen'='salmon',
                    'Opportunistic Pathogen'='plum', 'Nonfermentative Pathogen'='lightpink',
                    'Commensal Opportunistic Pathogen'='lightsalmon',
                    'Catalase negative'='lightskyblue', 'Beta-hemolytic Catalase negative'='azure')
body_prd_col <- c('Blood'='plum', 'Dental plaque'='lightpink', 'Feces'='navy',
                  'mixed'='lightgrey', 'Saliva'='salmon', 'Sputum'='lightsalmon',
                  'Stool'='steelblue')

atc_colors <- c(
  "Anti_estrogens" = "#f6cedb",
  "Cyclin_dependent_kinase_CDK_inhibitors" = "#ccb28d",
  "Detoxifying_agents_for_antineoplastic_treatment" = "#e0c464",
  "EGFR_Epidermal_Growth_Factor_Receptor_inhibitors" = "#7A473C",  # edited on 251126
  "Gonadotropin_releasing_hormone_analogues" = "#EB7CBD",           # edited on 251126
  "HER2_Human_Epidermal_Growth_Factor_Receptor_2_inhibitors" = "#1A7309",  # edited on 251126
  "Other_protein_kinase_inhibitors" = "#bedb7c",
  "PD_1_PD_L1_Programmed_cell_death_protein_1_death_ligand_1_inhibitors" = "#cfa7b9",
  "Platinum_compounds" = "#e4f4b7",
  "Poly_ADP_ribose_polymerase_PARP_inhibitors" = "#E6A763",         # edited on 251126
  "Pyrimidine_analogues" = "#8dd3c7",
  "Taxanes" = "#dcd9c8",
  "Topoisomerase_1_TOP1_inhibitors" = "#f18379",
  "VEGF_VEGFR_Vascular_Endothelial_Growth_Factor_inhibitors" = "#92a9c4"
)
# convert ATC to factor
atcdf$Forth_level <- factor(atcdf$Forth_level, levels = names(atc_colors))

## rowAnnotation
row_ha <- rowAnnotation(
  ATC = atcdf[["Forth_level"]],
  simple_anno_size = unit(3, "mm"),
  col = list(
    ATC = atc_colors
  ),
  annotation_legend_param = list(
    title_gp = gpar(fontsize = 10, fontface = "bold", col = "black"),
    labels_gp = gpar(fontsize = 10, col = "black"),
    legend_direction = "vertical",
    legend_width = unit(1, "cm"),
    title = "ATC"
  ),
  annotation_name_gp = gpar(fontsize = 0)
)
ha <- HeatmapAnnotation(
  phylum = (phylumdf[["Phylum"]]),
  simple_anno_size = unit(3, "mm"),
  gram = (silverdf[["Gram.Stain"]]),
  # motility = (silverdf[["Motility"]]),
  # commercial = (silverdf[["Commercial.Strain"]]),
  # metabolism = (silverdf[["Metabolism"]]),
  # phenotypes = (silverdf[["Phenotypes"]]),
  # body_prd = (silverdf[["Body.Products"]]),
  col = list(
    phylum = phylum_col,
    gram = gram_col
    # motility = motility_col,
    # phenotypes = phenotypes_col,
    # body_prd = body_prd_col
  ),
  annotation_name_gp= gpar(fontsize = 10),
  na_col = "white", border=FALSE
)

# Edit Five-FU and S_1
rownames(mat) <- gsub("Five_FU", "5-FU", rownames(mat))
rownames(mat) <- gsub("S_1", "S-1", rownames(mat))
rownames(mat) <- gsub("_", "-", rownames(mat))
rownames(pmat1) <- gsub("Five_FU", "5-FU", rownames(pmat1))
rownames(pmat1) <- gsub("S_1", "S-1", rownames(pmat1))
rownames(pmat1) <- gsub("_", "-", rownames(pmat1))
rownames(cmat) <- gsub("_", " ", rownames(cmat))
rownames(pmat2) <- gsub("_", " ", rownames(pmat2))

# color threshold
lower_boundary <- -3
upper_boundary <- 3
col_fun <- colorRamp2(c(lower_boundary, 0, upper_boundary), c("#377EB8", "white", "#E41A1C"))

# plot
set.seed(123)
hm <- Heatmap(mat,
              cell_fun = function(j, i, x, y, w, h, fill) {
                if(pmat1[i, j] < 0.001) {
                  grid.text("***", x, y)
                } else if(pmat1[i, j] < 0.01) {
                  grid.text("**", x, y)
                } else if (pmat1[i, j] < 0.05) {
                  grid.text("*", x, y)
                }
              },
              col = col_fun, 
              name = "Coefficient",

              show_row_names = TRUE,
              show_column_names = TRUE,

              ## change here ##
              #row_km = 6, ##
              #row_km_repeats = 100, ##
              #column_split = phylumdf,
              #row_split = 5,

              row_split = atcdf$Forth_level, ##
              column_km = 2,
              column_km_repeats = 100,
              
              clustering_method_columns = "ward.D2",
              clustering_distance_columns = "euclidean",
              #clustering_method_rows = "ward.D2",  # TODO: change ##
              #clustering_distance_rows = "euclidean", ##

              # column_title = "Coefficient of multivariate model",
              show_column_dend = FALSE,
              show_row_dend = FALSE,

              # row_gap = unit(0.3, "mm"),
              # border = TRUE,
              column_title = " ",
              row_title = " ",
              row_names_gp = gpar(fontsize = 10), 
              column_names_gp = gpar(fontsize = 8), 

              top_annotation = ha,
              left_annotation = row_ha

              #column_names_rot = 45
) %v% Heatmap(cmat,
            cell_fun = function(j, i, x, y, w, h, fill) {
                if(pmat2[i, j] < 0.001) {
                    grid.text("***", x, y)
                } else if(pmat2[i, j] < 0.01) {
                    grid.text("**", x, y)
                } else if (pmat2[i, j] < 0.05) {
                    grid.text("*", x, y)
                }},
            col = col_fun,
            show_row_dend = FALSE,
            # column_names_rot = 45,
            column_title = " ",
            row_title = " ",
            row_names_gp = gpar(fontsize = 10), 
            column_names_gp = gpar(fontsize = 8), 
            row_order = c("Age",
                          "Sex",
                          #"Pancreatic cancer"
                          #"Breast cancer",
                          #"Colorectal Cancer",
                          #"Head and neck cancer",
                          #"Hepatocellular carcinoma",
                          "Penicillin",
                          "New quinolone",
                          "Tetracycline",
                          "Cephem",
                          "Sulfamethoxazole Trimethoprim",
                          "Normal to Diarrhea")
)

# save fig
pdf("coef_catalog_local.pdf", height=8, width=20)
draw(hm)
dev.off()

