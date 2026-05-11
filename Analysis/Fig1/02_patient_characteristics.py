from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from collections import defaultdict

# ======================
# CONFIG (Input/Output)
# ======================
# output
RUN_NAME = "01_cohort"
basepath = "/Volumes/Project/home/kyokokuri/240730Pre_Post/uniq/260319_CLR_raw"
BASE_OUTDIR = Path(basepath)
OUTDIR = BASE_OUTDIR / RUN_NAME
META_TABLE_NAME = "metatable.csv"
REGIMEN_COUNT = "count_regimen.csv"

# input
COHORT_NAME = "01_cohort"
SAVE_CSV_NAME = "pre_post_14_0_0_0_28_status_uniq.csv"
COHORT_FILE = BASE_OUTDIR / COHORT_NAME / SAVE_CSV_NAME
CHEMHIS_FILE = "/Volumes/Project/home/kyokokuri/240626Data/datasets/SCRUM_JAPAN_All_Forms_CSV_2023_10_31_20_38/CHEM_HIS.csv"
ANTIBIO_FILE = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/antibio_ref.txt"
ANTIBIOOJP_FILE = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/antibio_ref_level2.txt"
PRIM_FILE = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/prim_yn.txt"
QUESTIONARY_OUT_NAME = "questionary_edited.csv"
QUESTIONALY_FILE_EDITED = BASE_OUTDIR / COHORT_NAME / QUESTIONARY_OUT_NAME
BRISTOL_FILE = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/240711MB_Info_con_removed.csv"
DRUG_ANNOT_FILE = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/drug_annotation_by_horasawa.txt"
ATC_FILE = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/241106regimen_ATC_annoatation_v3.csv"

# ======================
# helper funcs
# ======================
def select_day(st, ex, en) -> int:
    res = np.nan
    # if status is 20
    if st == 20:
        res = int(ex)
    # if status is 30
    if st == 30:
        res = int(en)
    if res != res:
        print('returning nan')
    return res

def convert_to_name(n, df):
    if n != n:
        return np.nan
    return df.loc[int(n), 'ANT']

def sulfamethoxazole(cl, name):
    """
    makes new class of Sulfamethoxazole
    """
    if name == 'スルファメトキサゾール・トリメトプリム':
        return 'Sulfamethoxazole_Trimethoprim'
    else:
        return cl

def add_bs(mbid, df):
    s = df.loc[mbid, 'BS_SCORE']
    return s

def add_bs_tag(s):
    s = float(s)
    if s < 3:
        return 'Constipation'
    elif s < 6:
        return 'Normal'
    elif s <= 7:
        return 'Dirrhea'
    else:
        return 'Unknown'

def diarrhea(pre, post):
    if pre > 7 or post > 7:
        return 'Unknown'
    if pre < 6 and post < 6:
        return 'Normal_to_Normal'
    elif pre < 6 and post >= 6:
        return 'Normal_to_Diarrhea'
    elif pre >= 6 and post < 6:
        return 'Diarrhea_to_Normal'
    elif pre >= 6 and post >= 6:
        return 'Diarrhea_to_Diarrhea'

def yn(n):
    if n != n or n is None:
        return 'Unknown'
    if n == 1:
        return 'Yes'
    if n == 0:
        return 'No'


def yn_ant(n, ynu):
    if ynu == 'Unknown':
        return 'Unknown'
    if n != n:
        return 'Unknown'
    if n >= 1:
        return 'Yes'
    if n == 0:
        return 'No'


def ynunk(n):
    if n != n:
        return 'Unknown'
    if n == 1:
        return 'Yes'
    if n == 2:
        return 'No'
    if n == 3:
        return 'Unknown'

def zscore(x):
    return (x - x.mean()) / x.std()

def extract_regimen(sentence: str, drug: str) -> str:
    """
    Input:
    sentence (str) : "Gemcitabine,Nab-Paclitaxel"
    drug     (str) : "Olaparib"
    ===
    Output:
    res      (str) : "Yes" or "No"
    """
    elms = sentence.split(',')
    if drug in elms:
        return "Yes"
    else:
        return "No"

def add_drug_cat(lst, cat, df, cons):
    lst = lst.split(',')
    for r in lst:
        if r == 'Levofolinate':
            continue
        if r not in cons:
            continue
        if df.loc[r, 'Category 1'] == cat:
            return 'Yes'
    return 'No'

def add_forth_level(line, ref, level):
    regs = line.split(',')
    res = []
    for reg in regs:
        res.append(ref.loc[reg, level])
    return ','.join(res)

# ======================
# Pipeline
# ======================
def main():
    ## output directory
    OUTDIR.mkdir(parents=True, exist_ok=True)
    ## read sample info
    metadf = pd.read_csv(COHORT_FILE).set_index('SUBJID_line')
    print('original PFS dataset size:', metadf.shape)
    
    # fix text error in Regimen column
    metadf.loc[metadf[metadf.Regimen == 'Nivolumab, Ipilimumab'].index, 'Regimen'] = 'Nivolumab,Ipilimumab'
    metadf.Regimen = metadf.Regimen.str.replace('_', '')
    metadf.Regimen = metadf.Regimen.str.replace('\u200e', '')
    
    # add columns of post sampling date
    metadf.loc[:, 'Post_sampling_day'] = metadf.apply(lambda x: select_day(x.Therapy_status, x.Post_exhausti_diff, x.Post_end_diff), axis=1)
    
    ## antibiotics annotation ##
    # read chemhis
    chemdf = pd.read_csv(CHEMHIS_FILE, low_memory=False)
    
    # add SUBJID_LINE column and set as index
    chemdf['SUBJID_LINE'] = chemdf.apply(lambda x: str(x.SUBJID) + '_' + str(x.TRE_LINE), axis=1)
    chemdf = chemdf.set_index('SUBJID_LINE')
    
    # read reference table
    antidf = pd.read_table(ANTIBIO_FILE, header=None).rename(columns={0: 'NUM', 1: 'ANT'}).set_index('NUM')
    # read reference table (in Japanese)
    antidf_jp = pd.read_table(ANTIBIOOJP_FILE, header=None).rename(columns={0: 'NUM', 1: 'ANT'}).set_index('NUM')
    
    # replace number with name
    cols_to_choose = [
        'age_Star', 'PS_Start', 'YESNOUNK', 'ANTBIO_T', 
        'AB_T_OTH', 'ANTBIO_2', 'Route_of', 
        'LAX_ICI', 'MET_ICI', 'PPI_ICI', 'ST_ICI'
    ]
    chemdf2 = chemdf[cols_to_choose]
    chemdf3 = chemdf2.copy()
    freq = {
        10: 'Regular_use',
        15: 'On_demand_use',
        20: 'Unused',
        30: 'Unknown'
    }
    chemdf3.ANTBIO_T = chemdf3.ANTBIO_T.apply(convert_to_name, df=antidf)
    chemdf3.ANTBIO_2 = chemdf3.ANTBIO_2.apply(convert_to_name, df=antidf_jp)
    chemdf3.Route_of = chemdf3.Route_of.replace({1: 'OM', 2: 'IV'})
    chemdf3.LAX_ICI = chemdf3.LAX_ICI.replace(freq)
    chemdf3.MET_ICI = chemdf3.MET_ICI.replace(freq)
    chemdf3.PPI_ICI = chemdf3.PPI_ICI.replace(freq)
    chemdf3.ST_ICI = chemdf3.ST_ICI.replace(freq)
    
    # make a group with Sulfonamide-trimethoprim-combinations スルファメトキサゾール・トリメトプリム
    chemdf3.ANTBIO_T = chemdf3.apply(lambda x: sulfamethoxazole(x.ANTBIO_T, x.ANTBIO_2), axis=1)
    
    # # show
    # for col in chemdf3.columns:
    #     print(chemdf3[col].value_counts())
    #     print()
    
    # get dummies
    chemdf4 = pd.get_dummies(chemdf3[['ANTBIO_T', 'AB_T_OTH', 'ANTBIO_2', 'Route_of', 'LAX_ICI', 'MET_ICI', 'PPI_ICI', 'ST_ICI']], columns=['ANTBIO_T', 'AB_T_OTH', 'ANTBIO_2', 'Route_of'], prefix='', prefix_sep='', drop_first=False, dtype=int)
    chemdf4 = pd.get_dummies(chemdf4, columns=['LAX_ICI', 'MET_ICI', 'PPI_ICI', 'ST_ICI'], drop_first=False, dtype=int)
    chemdf4.columns = chemdf4.columns.str.replace('ICI_', '')
    antibio_cols = chemdf4.columns.to_list()
    
    # sum to one row for one patient
    chemdf5 = chemdf4.groupby('SUBJID_LINE').sum()
    
    # take the first col for (supposed to be) identical parts
    chemdf6 = chemdf3[['age_Star', 'PS_Start', 'YESNOUNK']]
    chemdf7 = chemdf6.groupby('SUBJID_LINE').first()
    chemdf8 = chemdf7.merge(chemdf5, left_index=True, right_index=True, how='outer')
    
    # merge to metadata
    metadf2 = metadf.merge(chemdf8, left_on='SUBJID_line', right_index=True, how='left')
    
    ## primary region annotation ##
    # read primary region table
    prdf = pd.read_table(PRIM_FILE)
    # clean up table
    prdf = prdf.rename(columns={'Unique Subject Identifier': 'MSID', '原発巣の有無': 'PRIM_R'})
    prdf.MSID = prdf.MSID.str.replace('MONSTAR-', '')
    prdf.PRIM_R = prdf.PRIM_R.apply(lambda x: 1 if x == 'あり' else 0)
    prdf = prdf.set_index('MSID')
    
    # merge to metadata
    metadf5 = metadf2.merge(prdf, left_on='Monstar_id', right_index=True, how='left')
    
    ## questionary annotation ##
    qmeddf = pd.read_table(QUESTIONALY_FILE_EDITED, index_col=0)
    metadf11 = metadf5.reset_index().merge(qmeddf, left_on='QNID', right_on='QNID', how='left', suffixes=['', '_q']).copy()  ## KEY: QNID
    
    ## Bristol scale annotation ##
    # read bristol scale table
    brdf = pd.read_csv(BRISTOL_FILE)
    # choose columns
    brdf2 = brdf[['SUBJID', 'LBNUM_MB', 'BS_SCORE']]
    
    # plot distribution of BS
    prevc = brdf2.BS_SCORE.value_counts().sort_index()
    plt.figure(dpi=300, figsize=(3, 2))
    prevc.plot(kind='bar', color='teal')
    plt.xlabel('Value')
    plt.ylabel('Frequency')
    plt.title('BS_score of all MBIDs')
    plt.savefig(OUTDIR / 'bristol_scale_dist.pdf')
    plt.close()
    
    # choose not NaN rows
    brdf3 = brdf2[brdf2.LBNUM_MB.notna()]
    # choose rows
    brdf3 = brdf2[(brdf2.LBNUM_MB.isin(metadf11.Pre_MBID.to_list())) | (brdf2.LBNUM_MB.isin(metadf11.Post_MBID.to_list()))]
    # take the first row to annotate BS
    brdf5 = brdf3.groupby('LBNUM_MB').first()
    
    # merge BS table to metadata
    metadf11['Pre_BS'] = metadf11.Pre_MBID.apply(add_bs, df=brdf5)
    metadf11['Post_BS'] = metadf11.Post_MBID.apply(add_bs, df=brdf5)
    # print('BS not merged (pre)', metadf11[metadf11.Pre_BS.isna()].shape[0])
    # print('BS not merged (post)', metadf11[metadf11.Post_BS.isna()].shape[0])
    
    # calculate BS shift
    metadf11['BS_shift'] = metadf11.apply(lambda x: diarrhea(x.Pre_BS, x.Post_BS), axis=1)
    
    ## retrive age
    # since therapy star date was within one week from cohort registration date for the patiens, use ICFAGE_M for subject [2148, 2681, 93396]
    age_idxs = metadf11[metadf11.age_Star.isna()].index
    for age_idx in age_idxs:
        metadf11.loc[age_idx, 'age_Star'] = metadf11.loc[age_idx, 'ICFAGE_M']
    
    ## choose cols
    not_dropped_cols = []
    for col in antibio_cols:
        if metadf11[col].sum() == 0:
            metadf11.drop(col, axis=1, inplace=True)
        else:
            not_dropped_cols.append(col)
    
    cols_to_metadata = [
        'SUBJID_line', 'Pre_MBID', 'Post_MBID', 'age_Star',
        'SEX_d', 'BMI_q', 'TD_LOC_1_Cancer_type', 'BS_shift', 'Defecation', 
        # 'IN1_07',
        'PRIM_R', 'Line_of_therapy', 'Chem_Treatment_desc', 'Regimen', 'PFS_day', 'PFS_event',
        'OS_day', 'OS_event', 'Pre_time_diff', 'Post_sampling_day', 'Post_time_diff',
        'YESNOUNK', 'Carbapenem', 'Cephem', 'Macrolide', 'New quinolone', 'Penicillin', 
        'Tetracycline', 'Sulfamethoxazole_Trimethoprim', 'Other', 'Unknown',
        'Alcohol', 'Smoking', 'Smoking_NUM',  
        'Natto', 'Kimchi', 'Tsukemono', 'Yogurt', 'LABD', 'Cheese', 'Miso', 
        'Supplement', 'Antibiotics', 'Menstruation', 'Intestinal regulator', 
        'Aspirin', 'Acetaminophen', 'Statin', 'Ezetimibe', 'Antiallergics', 
        'Urso', 'PPI', 'IV', 'OM', 
        'LAX_On_demand_use', 'LAX_Regular_use', 'LAX_Unknown', 'LAX_Unused', 
        'MET_Regular_use', 'MET_Unknown', 'MET_Unused', 
        'PPI_Regular_use', 'PPI_Unknown', 'PPI_Unused', 
        'ST_Regular_use', 'ST_Unknown', 'ST_Unused'
    ]
    metadf12 = metadf11.reset_index()[cols_to_metadata].set_index('SUBJID_line')
    
    ## adjust types
    metadf12.age_Star = metadf12.age_Star.astype(float)
    metadf12.BMI_q = metadf12.BMI_q.astype(float)
    metadf12.PRIM_R = metadf12.PRIM_R.apply(yn)
    
    ## convert to Yes/No/Unknown format
    metadf12.YESNOUNK = metadf12.YESNOUNK.apply(ynunk)
    cas = ['Carbapenem', 'Cephem', 'Macrolide', 'New quinolone', 'Penicillin', 'Tetracycline', 'Sulfamethoxazole_Trimethoprim', 'Other', 'Unknown']
    for ca in cas:
        metadf12[ca] = metadf12.apply(lambda x: yn_ant(x[ca], x.YESNOUNK), axis=1)
    metadf12['Intestinal regulator'] = metadf12['Intestinal regulator'].apply(yn)
    metadf12.Aspirin = metadf12.Aspirin.apply(yn)
    metadf12.Acetaminophen = metadf12.Acetaminophen.apply(yn)
    metadf12.Statin = metadf12.Statin.apply(yn)
    metadf12.Ezetimibe = metadf12.Ezetimibe.apply(yn)
    metadf12.Antiallergics = metadf12.Antiallergics.apply(yn)
    metadf12.Urso = metadf12.Urso.apply(yn)
    metadf12.PPI = metadf12.PPI.apply(yn)
    metadf12.Smoking_NUM = metadf12.Smoking_NUM.replace('Unknown', np.nan)
    metadf12.Smoking_NUM = metadf12.Smoking_NUM.astype(float)
    metadf12 = metadf12.replace({None: 'Unknown'})  ## todo: 理由
    metadf12 = metadf12.rename(columns={'New quinolone': 'New_quinolone','Intestinal regulator': 'Intestinal_regulator' })
    
    ## PFS z score by cancer
    metadf12[['PFS_day_z', 'OS_day_z']] = metadf12.groupby('TD_LOC_1_Cancer_type')[['PFS_day', 'OS_day']].transform(zscore)
    
    ## add regeimen tag
    metadf13 = metadf12.copy()
    regs_dict = defaultdict(str)
    for regimen in metadf13.Regimen.to_list():
        rs = regimen.split(',')
        for r in rs:
            if r not in regs_dict:
                regs_dict[r] = 1
            else:
                regs_dict[r] += 1
    
    # count drug use
    regs = dict(sorted(regs_dict.items(), key=lambda item: item[1], reverse=True))
    regs2 = pd.Series(regs).to_frame(name='count')
    regs3 = regs2[regs2['count'] >= 5].copy() ## TODO change here
    regs_to_consider = regs3.index.to_list()
    for reg_to_cons in regs_to_consider:
        metadf13[reg_to_cons] = metadf13.Regimen.apply(extract_regimen, drug=reg_to_cons)
    # save drug cont
    regs2.to_csv(OUTDIR / REGIMEN_COUNT)
    
    ## add drug categpry annotation
    metadf14 = metadf13.copy()
    # read drug annotation table
    drugdf = pd.read_table(DRUG_ANNOT_FILE).set_index('Drug')
    cats = list(set(drugdf['Category 1'].to_list()))
    
    for cat in cats:
        metadf14[cat] = metadf14.Regimen.apply(add_drug_cat, cat=cat, df=drugdf, cons=regs_to_consider)
        # if total is 0, drop the category
        if metadf14[metadf14[cat] == 'Yes'].shape[0] == 0:
            metadf14 = metadf14.drop(cat, axis=1)
    
    ## add ATC 4th annotation
    atcdf = pd.read_csv(ATC_FILE)
    # rename columns
    atcdf2 = atcdf.copy().rename(columns={'4th_level': 'Forth_level', '3rd_level': 'Third_level', 'Unnamed: 0': 'Fifth_level'})
    # extract necessary columns
    atcdf3 = atcdf2[['Fifth_level', 'Forth_level', 'Third_level']].copy().set_index('Fifth_level')
    # replace '-' and ' ' and nan
    atcdf3.Forth_level = atcdf3.Forth_level.str.replace('-', '_').str.replace(' ', '_').str.replace('(', '_').str.replace(')', '_').str.replace('/', '_').str.replace('__', '_')
    atcdf3.Third_level = atcdf3.Third_level.str.replace('-', '_').str.replace(' ', '_')
    atcdf3.Forth_level = atcdf3.Forth_level.replace('_', 'Unknown')
    atcdf3.Third_level = atcdf3.Third_level.replace(np.nan, 'Unknown')
    
    # merge
    metadf15 = metadf14.copy()
    metadf15['ATC4th'] = metadf15.Regimen.apply(add_forth_level, ref=atcdf3, level='Forth_level')
    atc_dict = defaultdict(int)
    for line in metadf15.ATC4th.to_list():
        atcs = line.split(',')
        for atc in atcs:
            atc_dict[atc] += 1
    
    # count ATC use
    atcdict2 = dict(sorted(atc_dict.items(), key=lambda item: item[1], reverse=True))
    atccountdf = pd.Series(atcdict2).to_frame(name='count')
    atcs_to_consider = atccountdf[atccountdf['count'] >= 5].copy().index.to_list()
    atcs_to_consider.remove('Unknown')
    
    # add ATC yes no column
    for atc_to_cons in atcs_to_consider:
        metadf15[atc_to_cons] = metadf15.ATC4th.apply(lambda x: 'Yes' if atc_to_cons in x else 'No')
    
    # save
    print("size of output:", metadf15.shape)
    metadf15.to_csv(OUTDIR / META_TABLE_NAME)
    print(f"Saved: {OUTDIR / META_TABLE_NAME}")

if __name__ == "__main__":
    main()