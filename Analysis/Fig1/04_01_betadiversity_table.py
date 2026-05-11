from pathlib import Path
import pandas as pd
pd.set_option('future.no_silent_downcasting', True)
import numpy as np
from skbio.stats.composition import clr
from scipy.stats import zscore

# ======================
# CONFIG (Input/Output)
# ======================
# output
RUN_NAME = "03_clr"
basepath = "/Volumes/Project/home/kyokokuri/240730Pre_Post/uniq/260319_CLR_raw"
BASE_OUTDIR = Path(basepath)
OUTDIR = BASE_OUTDIR / RUN_NAME
GENUS_TABLE = OUTDIR / "01_read_count_264samples_genus_prev01.csv"
CLR_TRANSFORMED_TABLE = OUTDIR / "02_clr_transformed_264samples_genus_prev01.csv"
DIFF_TABLE = OUTDIR / "03_diff_clr_transformed_264samples_genus_prev01.csv"
NORM_DIFF_TABLE = OUTDIR / "04_norm_diff_clr_transformed_264samples_genus_prev01.csv"
PHYLUM_TABLE = OUTDIR / "taxonomy_phylum.csv"
# input
COHORT_NAME = "01_cohort"
SAVE_CSV_NAME = "pre_post_14_0_0_0_28_status_uniq.csv"
COHORT_FILE = BASE_OUTDIR / COHORT_NAME / SAVE_CSV_NAME
META_TABLE_NAME = "metatable.csv"
META_TABLE =  BASE_OUTDIR / COHORT_NAME / META_TABLE_NAME

## TODO:::choose
## MICROBIOME_DATA = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/exclude_nega_collapsed_table_level7_rarefied.tsv"
MICROBIOME_DATA = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/exclude_nega_collapsed_table_level7.tsv"

# ======================
# helper funcs
# ======================
def up_taxonomy_level(df):
    '''
    sum up reads to genus level.
    '''
    df_out = df.copy()
    # column name
    df_out.columns = [";".join(i.split(";")[:-1]) for i in df.columns]
    # sum up
    df_out = df_out.T.reset_index().groupby("index", sort=False).sum().T
    df_out.columns.name = "Taxonomy" 
    return df_out

def clr_replacement(df):
    '''
    perform CLR.
    '''
    df = pd.DataFrame(clr(df), 
                      index=df.index, 
                      columns=df.columns)
    return df

# ======================
# Pipeline
# ======================
def main():
    ## output directory
    OUTDIR.mkdir(parents=True, exist_ok=True)
    
    ## read microbiome table
    mbdf = pd.read_table(MICROBIOME_DATA, skiprows=1, index_col='#OTU ID')
    # read sample table
    df = pd.read_csv(COHORT_FILE)
    # extract samples
    lst = df.Pre_MBID.to_list() + df.Post_MBID.to_list()
    mbdf2 = mbdf[lst].T
    # edit
    mbdf2.columns.name = None
    mbdf2 = mbdf2.map(float)
    
    ## sum up to genus level
    mbdf_g = up_taxonomy_level(mbdf2)
    
    ## prevalene filter (>=10%)
    proportion_non_zero = (mbdf_g != 0).sum() / mbdf_g.shape[0]
    mask_prev = proportion_non_zero >= 0.10
    mbdf_g = mbdf_g.loc[:, mask_prev]
    mbdf_g.to_csv(GENUS_TABLE)
    print(f"Saved: {GENUS_TABLE}")
    
    ## CLR transform
    # pseudocount
    mbdf_g_pse = mbdf_g + 1.0
    # proportion
    normalized_mbdf_g = mbdf_g_pse.div(mbdf_g_pse.sum(axis=1), axis=0)
    # CLR
    mbdf_g_clr = clr_replacement(normalized_mbdf_g)
    mbdf_g_clr.to_csv(CLR_TRANSFORMED_TABLE)
    print(f"Saved: {CLR_TRANSFORMED_TABLE}")
    
    ## difference between post - pre
    ppdf = df[['SUBJID_line', 'Pre_MBID', 'Post_MBID']]
    diffdf = mbdf_g_clr.loc[ppdf["Post_MBID"]].reset_index(drop=True) - mbdf_g_clr.loc[ppdf["Pre_MBID"]].reset_index(drop=True)
    diffdf.index = ppdf["SUBJID_line"]
    diffdf.T.to_csv(DIFF_TABLE)
    print(f"Saved: {DIFF_TABLE}")
    
    ## normalize
    diffdf_std = diffdf.apply(lambda x: zscore(x))
    diffdf_std = diffdf_std = diffdf_std.T
    diffdf_std.to_csv(NORM_DIFF_TABLE)
    print(f"Saved: {NORM_DIFF_TABLE}")
    
    ## phylum map table
    phylumdf = diffdf_std.reset_index().copy()
    phylumdf['Phylum'] = phylumdf.Taxonomy.apply(lambda x: x.split(';')[1][3:])
    phylumdf = phylumdf[['Taxonomy', 'Phylum']]
    phylumdf.columns.name = None
    phylumdf = phylumdf.set_index('Taxonomy')
    phylumdf.to_csv(PHYLUM_TABLE)
    print(f"Saved: {PHYLUM_TABLE}")

if __name__ == "__main__":
    main()