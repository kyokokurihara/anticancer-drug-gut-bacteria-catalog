from pathlib import Path
import pandas as pd
pd.set_option('future.no_silent_downcasting', True)
import numpy as np
from skbio.diversity.alpha import shannon
from skbio.diversity.alpha import pielou_e

# ======================
# CONFIG (Input/Output)
# ======================
# output
RUN_NAME = "02_diverstiy"
basepath = "/Volumes/Project/home/kyokokuri/240730Pre_Post/uniq/260319_CLR_raw"
BASE_OUTDIR = Path(basepath)
OUTDIR = BASE_OUTDIR / RUN_NAME
ASV_OUT_TABLE = OUTDIR / "alpha_diversity_output.tsv"

# input
COHORT_NAME = "01_cohort"
SAVE_CSV_NAME = "pre_post_14_0_0_0_28_status_uniq.csv"
COHORT_FILE = BASE_OUTDIR / COHORT_NAME / SAVE_CSV_NAME
META_TABLE_NAME = "metatable.csv"
META_TABLE =  BASE_OUTDIR / COHORT_NAME / META_TABLE_NAME
ATC_FILE = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/241106regimen_ATC_annoatation_v3.csv"
ASV_TABLE = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/exclude_nega_asv_readcount_rarefied.tsv"

# ======================
# Pipeline
# ======================
def main():
    ## output directory
    OUTDIR.mkdir(parents=True, exist_ok=True)

    ## read metatable
    metadf = pd.read_csv(META_TABLE)
    # change data types for further analysis
    metadf.Defecation = metadf.Defecation.replace({'Unknown': np.nan, '≥5/day': 6, '1-2/day': 4, '3-4/day': 5, '<0.25/day': 1, '0.33/day': 2, '0.5/day': 3}).astype(float)
    metadf.Alcohol = metadf.Alcohol.replace({'Unknown': np.nan, '5-6/week': 5, '3-4/week': 4, '1-2/month': 2, '<1/month': 1, 'Everyday': 6, '1-2/week': 3}).astype(float)
    metadf.Natto = metadf.Natto.replace({'Unknown': np.nan, 'Everyday': 4, '<1/week': 1, '4-6/week': 3, '1-3/week': 2}).astype(float)
    metadf.Kimchi = metadf.Kimchi.replace({'Unknown': np.nan, 'Everyday': 4, '<1/week': 1, '4-6/week': 3, '1-3/week': 2}).astype(float)
    metadf.Tsukemono = metadf.Tsukemono.replace({'Unknown': np.nan, 'Everyday': 4, '<1/week': 1, '4-6/week': 3, '1-3/week': 2}).astype(float)
    metadf.Yogurt = metadf.Yogurt.replace({'Unknown': np.nan, 'Everyday': 4, '<1/week': 1, '4-6/week': 3, '1-3/week': 2}).astype(float)
    metadf.LABD = metadf.LABD.replace({'Unknown': np.nan, 'Everyday': 4, '<1/week': 1, '4-6/week': 3, '1-3/week': 2}).astype(float)
    metadf.Cheese = metadf.Cheese.replace({'Unknown': np.nan, 'Everyday': 4, '<1/week': 1, '4-6/week': 3, '1-3/week': 2}).astype(float)
    metadf.Miso = metadf.Miso.replace({'Unknown': np.nan, 'Everyday': 4, '<1/week': 1, '4-6/week': 3, '1-3/week': 2}).astype(float)
    metadf.Supplement = metadf.Supplement.replace({'Unknown': np.nan, 'Everyday': 4, '<1/week': 1, '4-6/week': 3, '1-3/week': 2}).astype(float)
    metadf.PFS_event = metadf.PFS_event.replace({0: 'No', 1: 'Yes'})
    metadf.OS_event = metadf.OS_event.replace({0: 'No', 1: 'Yes'})
    # metadf = metadf.drop('Regimen', axis=1)
    # metadf = metadf.drop('ATC4th', axis=1)  ## Change
    # add columns of first line
    metadf.loc[:, 'First_line'] = metadf.Line_of_therapy.apply(lambda x: 'Yes' if x == 1 else 'No')
    metadf = metadf.drop('Line_of_therapy', axis=1)
    # replace 'Unknown' with NaN
    metadf2 = metadf.copy().replace({'Unknown': np.nan})
    # rename columns name
    metadf2 = metadf2.rename(columns={
        'TD_LOC_1_Cancer_type': 'Cancer_type', 'BMI_q': 'BMI', 'SEX_d': 'Sex', 'age_Star': 'Age',
        'YESNOUNK': 'Antibiotics_use', '5-FU': 'Five_FU', 'Nab-Paclitaxel': 'Nab_Paclitaxel', 'S-1': 'S_1',
        'Immune checkpoint inhibitor': 'Immune_checkpoint_inhibitor',
        'Cytotoxic anticancer agent': 'Cytotoxic_anticancer_agent',
        'Molecular targeting agent': 'Molecular_targeting_agent',
        'Other': 'Other_AB', 'Unknown': 'Unknown_AB'
    })
    
    ## read asv count table
    mbdf = pd.read_table(ASV_TABLE, skiprows=1, index_col='#OTU ID')
    # read sample table
    df = pd.read_csv(COHORT_FILE)
    # extract samples
    lst = df.Pre_MBID.to_list() + df.Post_MBID.to_list()
    mbdf2 = mbdf[lst].T
    
    # calculate Shannon entropy for each sample
    mbdf2['Shannon'] = mbdf2.apply(lambda row: shannon(row), axis=1)
    mbdf2['Pielou'] = mbdf2.apply(lambda row: pielou_e(row), axis=1)
    mbdf2['ASV_count'] = mbdf2.astype(bool).sum(axis=1)
    mbdf2['Pre_Post'] = mbdf2.index.map(lambda x: "Pre" if x in df.Pre_MBID.to_list() else ("Post" if x in df.Post_MBID.to_list() else np.nan)).astype('category')
    # extract columns
    mbdf_shannon = mbdf2[['Shannon', 'Pielou', 'ASV_count', 'Pre_Post']]
    # merge shannon data with clinilcal information
    df2 = metadf2.merge(mbdf_shannon, left_on='Pre_MBID', right_index=True, how='left')
    df3 = df2.merge(mbdf_shannon, left_on='Post_MBID', right_index=True, how='left', suffixes=('_Pre', '_Post'))
    df3['Shannon_diff'] = df3['Shannon_Post'] - df3['Shannon_Pre']
    ## save
    df3.to_csv(ASV_OUT_TABLE, sep="\t")
    print(f"Saved: {ASV_OUT_TABLE}")

if __name__ == "__main__":
    main()