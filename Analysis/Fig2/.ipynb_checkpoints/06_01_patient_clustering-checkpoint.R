library("ComplexHeatmap")
library("RColorBrewer")
library("viridis")
library("colorRamp2")
library("cluster")
library("ggplot2")

# move to working directory
##
outdir <- "/Volumes/Project/home/kyokokuri/240730Pre_Post/uniq/260319_CLR_raw/05_clustering"
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
setwd(outdir)

# file names
cluster_file <- "cluster_assignment.txt"
heatmap_file <- "confounders_heatmap.pdf"

# read CLR file
##
fname <-"/Volumes/Project/home/kyokokuri/240730Pre_Post/uniq/260319_CLR_raw/03_clr/04_norm_diff_clr_transformed_264samples_genus_prev01.csv"
df <- read.csv(fname, row.names = 1, header = TRUE, stringsAsFactors = FALSE)
mat <- as.matrix(df)
rownames(mat) <- rownames(df)
colnames(mat) <- colnames(df)
colnames(mat) <- sub("^X", "", colnames(mat))

# read meta file
pfile <- "/Volumes/Project/home/kyokokuri/240730Pre_Post/uniq/260227_final/01_cohort/metatable.csv"
metadata <- read.csv(pfile, row.names = 1, header = TRUE, stringsAsFactors = FALSE)
ctdict <- c(
  "Esophageal cancer" = "EC",
  "Breast cancer" = "BC",
  "Cancer of renal pelvis,ureter,bladder" = "RPUB",
  "Hepatocellular carcinoma" = "HCC",
  "Colorectal Cancer" = "CRC",
  "Primary neuroendocrine tumors/cancers of the digestive tract" = "NETs",
  "Biliary tract cancer" = "BTC",
  "Uterine cancer" = "UC",
  "Renal cell carcinoma" = "RCC",
  "Malignant melanoma" = "MM",
  "Ovarian cancer,fallopian tube cancer,peritoneal cancer" = "OC, FTC, PeC",
  "Merkel cell carcinoma" = "MCC",
  "Cancer of the small intestine" = "SIC",
  "Pancreatic cancer" = "PaC",
  "Stomach cancer" = "GC",
  "Prostate cancer" = "PrC",
  "Gastrointestinal stromal tumor (GIST)" = "GIST",
  "Head and neck cancer" = "HNC"
)
metadata$TD_LOC_1_Cancer_type <- ctdict[metadata$TD_LOC_1_Cancer_type]
metadata <- metadata[match(colnames(mat), rownames(metadata)), ]

# define colors
sex_col <-c("Male" = "#afeeee", "Female" = "#db7093")
bs_col <- c("Constipation" = "#377EB8", "Normal" = "grey", "Dirrhea" = "#E41A1C", 
            "Unknown" = "white")
ynu_col <- c("Yes" = "#b22222", "No" = "#ffe4b5", "Unknown" = "#f5f5f5")
oca_col <-c('Everyday'="#8d8d1d", '4-6/week'="#d5d52b", 
            '1-3/week'="#e2e272",'<1/week'="#f1f1b8", 'Unknown'= "#f5f5f5")
defe_col <-c('≥5/day'="#dd6312", '3-4/day'="#ea945c", '1-2/day'="#f0aa7d",
             '0.5/day'="#f5bf9c", '0.33/day'="#fbd4bb", '<0.25/day'="#ffe5d4",
             'Unknown'="#f5f5f5")
tre_col <-c('CR'="#6495ed", "PR"="#87cefa", 
            "SD"="#dcdcdc", "PD"="#dc143c", 
            "non-CR/non-PD"="#ee82ee", "NE"="#f5f5f5" )
alc_col <-c('Everyday'="#e8c700", '5-6/week'="#ecd236", '3-4/week'="#f0de71", 
            '1-2/week'="#f3e79d",
            '1-2/month'="#f5edbb", '<1/month'="#f7f2d4", 'Unknown'="#f5f5f5")
dia_col <- c('Unknown' ="#f5f5f5",'Normal_to_Normal'="grey", 
             'Normal_to_Diarrhea'="#E41A1C", "Diarrhea_to_Normal"="#377EB8",
             'Diarrhea_to_Diarrhea'="#32cd32")
day_col <- colorRamp2(c(-2, 0, 4), c("#377EB8", "white", "#E41A1C"))
age_col <- colorRamp2(c(24, 86), c( '#ffe5d4', '#dd6312'))
bmi_col <- colorRamp2(c(13, 39), c('#ffe5d4', '#dd6312'))

ct_col <- c(
  'SIC' = '#aaa2f2',
  'NETs' = '#dfb2f4',
  'MM' = '#e9fc88',
  'CRC' = '#f7ccff',
  'BTC' = '#ed7b84',
  'UC' = '#92ed82',
  'GIST' = '#96fff1',
  'RCC' = '#c9efff',
  'BC' = '#f7c3af',
  'HNC' = '#b288f7',
  'PrC' = '#77f4c7',
  'EC' = '#96ff82',
  'OC, FTC, PeC' = '#e0f484',
  'MCC' = '#bdffa3',
  'PaC' = '#7c89ea',
  'GC' = '#9effce',
  'HCC' = '#e0bbf7',
  'RPUB' = '#98bcea'
)

# set annotation
ha <- HeatmapAnnotation(
  Sex = (metadata[["SEX_d"]]),
  Age = (metadata[["age_Star"]]),
  BMI = (metadata[["BMI_q"]]),
  Cancer_type = (metadata[["TD_LOC_1_Cancer_type"]]),
  Bristol_scale = (metadata[["BS_shift"]]),
  PRIM = (metadata[["PRIM_R"]]),
  Antibiotics = (metadata[["YESNOUNK"]]),
  Carbapenem = anno_simple(
    factor(metadata[["Carbapenem"]]),
    col = ynu_col,
    height = unit(0.2, "cm")
  ),
  Cephem = anno_simple(
    factor(metadata[["Cephem"]]),
    col = ynu_col,
    height = unit(0.2, "cm")
  ),
  Macrolide = anno_simple(
    factor(metadata[["Macrolide"]]),
    col = ynu_col,
    height = unit(0.2, "cm")
  ),
  New_quinolone = anno_simple(
    factor(metadata[["New_quinolone"]]),
    col = ynu_col,
    height = unit(0.2, "cm")
  ),
  Penicillin = anno_simple(
    factor(metadata[["Penicillin"]]),
    col = ynu_col,
    height = unit(0.2, "cm")
  ),
  Tetracycline = anno_simple(
    factor(metadata[["Tetracycline"]]),
    col = ynu_col,
    height = unit(0.2, "cm")
  ),
  Sulfamethoxazole_trimethoprim = anno_simple(
    factor(metadata[["Sulfamethoxazole_Trimethoprim"]]),
    col = ynu_col,
    height = unit(0.2, "cm")
  ),
  Other = anno_simple(
    metadata[["Other"]],
    col = ynu_col,
    height = unit(0.2, "cm")
  ),
  col = list(
    Sex = sex_col,
    Age = age_col,
    BMI = bmi_col,
    Bristol_scale = dia_col,
    Cancer_type = ct_col,
    PRIM = ynu_col,
    Antibiotics = ynu_col
  ),
  annotation_name_gp= gpar(fontsize = 8),
  na_col = "white", border=FALSE
)

# plot heatmap
block_colors <- c("#f0c571", "#59a89c", "#0b81a2", "#7E4794", "#e25759", "#9d2c00")
col_fun <- colorRamp2(c(-2, 0, 2), c("#377EB8", "white", "#E41A1C"))
set.seed(123)
hm <- Heatmap(mat, 
              col = col_fun, 
              name = "Normalized ΔCLR",
              clustering_method_columns = "ward.D2",
              show_row_names = FALSE,
              show_column_names = FALSE,
              column_km = 6,
              column_km_repeats = 100,
              clustering_distance_rows = "euclidean",
              column_title = " ",
              row_title = "genus",
              row_names_gp = gpar(fontsize = 3), 
              column_names_gp = gpar(fontsize = 3),
              show_row_dend = FALSE,
              top_annotation = HeatmapAnnotation(
                foo = anno_block(
                  gp = gpar(fill = block_colors, col=NA),
                  labels = as.character(1:6),  ## 
                  labels_gp = gpar(col = "black", fontsize = 10, fontface = "bold"),
                ), height = unit(8, "mm")
              ),
              bottom_annotation = ha,
)

# save clustering
sink(cluster_file)
lapply(column_order(hm),function(indices) colnames(mat)[indices])
sink()

# save as pdf
pdf(heatmap_file, height=6, width=12)
draw(hm)
dev.off()