from pathlib import Path
import pandas as pd
import numpy as np
from collections import defaultdict

# ======================
# CONFIG (Input/Output)
# ======================
# output
RUN_NAME = "01_cohort"
basepath = "/Volumes/Project/home/kyokokuri/240730Pre_Post/uniq/260319_CLR_raw"
BASE_OUTDIR = Path(basepath)
OUTDIR = BASE_OUTDIR / RUN_NAME
QUESTIONARY_OUT_NAME = "questionary_edited.csv"

# input
QUESTIONARY_FILE = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/240715QuestionarywithBMI.csv"
SURVEY_FILE = "/Volumes/Project/home/kyokokuri/240626Data/datasets/SCRUM_JAPAN_All_Forms_CSV_2023_10_31_20_38/SURVEY_I.csv"
MED_FILE = "/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/20220715_medication_new.txt"

# ======================
# helper funcs
# ======================
def get_MBID(qnid, df):
    return df.set_index('LB_NUM_2').loc[qnid, 'LBNUM_MB']

def qtwelve(d5, d3, d1, d05, d03, d025):
    f = 0
    if d5 == '1':
        f +=1
        return '≥5/day'
    if d3 == '1':
        f +=1
        return '3-4/day'
    if d1 == '1':
        f +=1
        return '1-2/day'
    if d05 == '1':
        f +=1
        return '0.5/day'
    if d03 == '1':
        f +=1
        return '0.33/day'
    if d025 == '1':
        f +=1
        return '<0.25/day'
    if f > 1:
        print('duped')
    return 'Unknown'

def qthirteen(eday, w4, w1, few):
    f = 0
    if eday == '1':
        f += 1
        return 'Everyday'
    if w4 == '1':
        f += 1
        return '4-6/week'
    if w1 == '1':
        f += 1
        return '1-3/week'
    if few == '1':
        f += 1
        return '<1/week'
    if f > 1:
        print('duped')
    return 'Unknown'

def qfifteen(y, n):
    f = 0
    if y == '1':
        f += 1
        return 'Yes'
    if n == '1':
        f += 1
        return 'No'
    if f > 1:
        print ('duped')
    return 'Unknown'

def qeight(ed, w5, w3, w1, m1, m05):
    f = 0
    res = 'Unknown'
    if ed == '1':
        f += 1
        res = 'Everyday'
    if w5 == '1':
        f += 1
        res = '5-6/week'
    if w3 == '1':
        f += 1
        res = '3-4/week'
    if w1 == '1':
        f += 1
        res = '1-2/week'
    if m1 == '1':
        f += 1
        res = '1-2/month'
    if m05 == '1':
        f += 1
        res = '<1/month'
    if f > 1:
        print('duped')
    return res

def qnine(n, has):
    f = 0
    res = 'Unknown'
    if n == '1':
        f += 1
        res = 'No'
    if has == '1':
        f += 1
        res = 'Has_been'
    if f > 1:
        print('duped')
    return res
# ======================
# Pipeline
# ======================
def main():
    ## output directory
    OUTDIR.mkdir(parents=True, exist_ok=True)
    # read questionary result file
    qdf = pd.read_csv(QUESTIONARY_FILE)
    
    ## retrive MBID in questionary file from SUBJID
    # read questionary info file
    retdf = pd.read_csv(SURVEY_FILE)
    # choose columns
    retdf = retdf[['SUBJID', 'LB_NUM_2', 'LBNUM_MB']]
    # check the empty cell in MBID
    # qdf[qdf['検体番号(Mb)'].isna()]
    # get index for empty MBID cells
    idx = qdf[qdf['検体番号(Mb)'].isna()].index
    # retrive MBID from survey info file
    qdf.loc[idx, '検体番号(Mb)'] = qdf.loc[idx, 'アンケート番号'].apply(get_MBID, df=retdf)
    
    ## questionary file clean up
    # print list of columns
    # print(qdf.columns.to_list())
    # make list to choose columns
    cols = [
        'SUBJID', '検体番号(Mb)', 'アンケート番号', 'LBDAT_SU', 'BMI', 
        '8. 全体として、アルコール類を飲む頻度は平均どのくらいですか。',
        '8. 全体として、アルコール類を飲む頻度は平均どのくらいですか。.1',
        '8. 全体として、アルコール類を飲む頻度は平均どのくらいですか。.2',
        '8. 全体として、アルコール類を飲む頻度は平均どのくらいですか。.3',
        '8. 全体として、アルコール類を飲む頻度は平均どのくらいですか。.4',
        '8. 全体として、アルコール類を飲む頻度は平均どのくらいですか。.5',
        '10. 喫煙についておたずねします。',
        '10. 喫煙についておたずねします。.1',
        '10. 喫煙についておたずねします。/吸ったことがある/・1日何本吸いますか。/本',
        '12. あなたの普段の排便状況はいかがですか。', 
        '12. あなたの普段の排便状況はいかがですか。.1', 
        '12. あなたの普段の排便状況はいかがですか。.2', 
        '12. あなたの普段の排便状況はいかがですか。.3', 
        '12. あなたの普段の排便状況はいかがですか。.4', 
        '12. あなたの普段の排便状況はいかがですか。.5', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/納豆', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/納豆.1', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/納豆.2', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/納豆.3', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/キムチ', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/キムチ.1', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/キムチ.2', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/キムチ.3', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/漬物', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/漬物.1', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/漬物.2', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/漬物.3', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/ヨーグルト', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/ヨーグルト.1', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/ヨーグルト.2', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/ヨーグルト.3', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/乳酸菌飲料', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/乳酸菌飲料.1', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/乳酸菌飲料.2', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/乳酸菌飲料.3', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/チーズ類', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/チーズ類.1', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/チーズ類.2', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/チーズ類.3', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/味噌（味噌汁を含む）', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/味噌（味噌汁を含む）.1', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/味噌（味噌汁を含む）.2', 
        '13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/味噌（味噌汁を含む）.3', 
        '14. 健康食品やサプリメントをどのくらい摂取されていますか。', 
        '14. 健康食品やサプリメントをどのくらい摂取されていますか。.1', 
        '14. 健康食品やサプリメントをどのくらい摂取されていますか。.2', 
        '14. 健康食品やサプリメントをどのくらい摂取されていますか。.3', 
        '15. 便提出まで3ヶ月以内に抗菌薬（抗生物質）の内服をされましたか。', 
        '15. 便提出まで3ヶ月以内に抗菌薬（抗生物質）の内服をされましたか。.1',
        '22. 女性の方へお聞きします。月経は今もありますか。',
        '22. 女性の方へお聞きします。月経は今もありますか。.1'
    ]
    
    # make dict to rename columns
    dic = defaultdict()
    for col in cols:
        ncol = col.replace('12. あなたの普段の排便状況はいかがですか。', 'Q12_Defecation')
        ncol = ncol.replace('8. 全体として、アルコール類を飲む頻度は平均どのくらいですか。', 'Q08_Alcohol')
        ncol = ncol.replace('10. 喫煙についておたずねします。/吸ったことがある/・1日何本吸いますか。/本', 'Smoking_NUM')
        ncol = ncol.replace('10. 喫煙についておたずねします。', 'Q10_Smoking')
        # ncol = ncol.replace('/吸ったことがある/・1日何本吸いますか。/本', '_NUM')
        ncol = ncol.replace('13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/納豆', 'Q13_Natto')
        ncol = ncol.replace('13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/キムチ', 'Q13_Kimchi')
        ncol = ncol.replace('13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/漬物', 'Q13_Tsukemono')
        ncol = ncol.replace('13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/ヨーグルト', 'Q13_Yogurt')
        ncol = ncol.replace('13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/乳酸菌飲料', 'Q13_LABD')
        ncol = ncol.replace('13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/チーズ類', 'Q13_Cheese')
        ncol = ncol.replace('13. 発酵食品をどのくらい摂取されていますか。○に?チェックを記入して下さい。/味噌（味噌汁を含む）', 'Q13_Miso')
        ncol = ncol.replace('14. 健康食品やサプリメントをどのくらい摂取されていますか。', 'Q14_Supplement')
        ncol = ncol.replace('15. 便提出まで3ヶ月以内に抗菌薬（抗生物質）の内服をされましたか。', 'Q15_Antibiotics')
        ncol = ncol.replace('22. 女性の方へお聞きします。月経は今もありますか。', 'Q22_Menstruation')
        ncol = ncol.replace('検体番号(Mb)', 'MBID')
        ncol = ncol.replace('アンケート番号', 'QNID')
        dic[col] = ncol
    
    # get only necessary cols
    qdf2 = qdf[cols]
    # rename columns
    qdf3 = qdf2.rename(columns=dic)
    
    # merge dummy cols to one col
    qdf6 = qdf3.copy()
    qdf6['Q12_Defecation_C'] = qdf6.apply(lambda x: qtwelve(x['Q12_Defecation'], x['Q12_Defecation.1'], x['Q12_Defecation.2'], x['Q12_Defecation.3'], x['Q12_Defecation.4'], x['Q12_Defecation.5']), axis=1)
    qdf6['Q13_Natto_C'] = qdf6.apply(lambda x: qthirteen(x['Q13_Natto'], x['Q13_Natto.1'], x['Q13_Natto.2'], x['Q13_Natto.3']), axis=1)
    qdf6['Q13_Kimchi_C'] = qdf6.apply(lambda x: qthirteen(x['Q13_Kimchi'], x['Q13_Kimchi.1'], x['Q13_Kimchi.2'], x['Q13_Kimchi.3']), axis=1)
    qdf6['Q13_Tsukemono_C'] = qdf6.apply(lambda x: qthirteen(x['Q13_Tsukemono'], x['Q13_Tsukemono.1'], x['Q13_Tsukemono.2'], x['Q13_Tsukemono.3']), axis=1)
    qdf6['Q13_Yogurt_C'] = qdf6.apply(lambda x: qthirteen(x['Q13_Yogurt'], x['Q13_Yogurt.1'], x['Q13_Yogurt.2'], x['Q13_Yogurt.3']), axis=1)
    qdf6['Q13_LABD_C'] = qdf6.apply(lambda x: qthirteen(x['Q13_LABD'], x['Q13_LABD.1'], x['Q13_LABD.2'], x['Q13_LABD.3']), axis=1)
    qdf6['Q13_Cheese_C'] = qdf6.apply(lambda x: qthirteen(x['Q13_Cheese'], x['Q13_Cheese.1'], x['Q13_Cheese.2'], x['Q13_Cheese.3']), axis=1)
    qdf6['Q13_Miso_C'] = qdf6.apply(lambda x: qthirteen(x['Q13_Miso'], x['Q13_Miso.1'], x['Q13_Miso.2'], x['Q13_Miso.3']), axis=1)
    qdf6['Q14_Supplement_C'] = qdf6.apply(lambda x: qthirteen(x['Q14_Supplement'], x['Q14_Supplement.1'], x['Q14_Supplement.2'], x['Q14_Supplement.3']), axis=1)
    qdf6['Q15_Antibiotics_C'] = qdf6.apply(lambda x: qfifteen(x['Q15_Antibiotics'], x['Q15_Antibiotics.1']), axis=1)
    qdf6['Q22_Menstruation_C'] = qdf6.apply(lambda x: qfifteen(x['Q22_Menstruation'], x['Q22_Menstruation.1']), axis=1)
    qdf6['Q08_Alcohol_C'] = qdf6.apply(lambda x: qeight(x['Q08_Alcohol'], x['Q08_Alcohol.1'], x['Q08_Alcohol.2'], x['Q08_Alcohol.3'], x['Q08_Alcohol.4'], x['Q08_Alcohol.5']), axis=1)
    qdf6['Q10_Smoking_C'] = qdf6.apply(lambda x: qnine(x['Q10_Smoking'], x['Q10_Smoking.1']), axis=1)
    qdf6 = qdf6.fillna({'Smoking_NUM': 'Unknown'})
    
    # choose columns
    qdf7 = qdf6[[
        'SUBJID', 'MBID', 'QNID', 'LBDAT_SU', 'BMI', 'Q08_Alcohol_C', 'Q10_Smoking_C', 'Smoking_NUM',
        'Q12_Defecation_C', 'Q13_Natto_C', 'Q13_Kimchi_C', 'Q13_Tsukemono_C', 
        'Q13_Yogurt_C', 'Q13_LABD_C', 'Q13_Cheese_C', 'Q13_Miso_C', 'Q14_Supplement_C', 'Q15_Antibiotics_C', 'Q22_Menstruation_C'
    ]]
    
    # rename columns
    qdf7 = qdf7.drop(0).reset_index(drop=True)
    newcols2 = [x[4:-2] if x.endswith('_C') else x for x in qdf7.columns]
    qdf7.columns = newcols2
    
    # questionary drug annotation
    # read a table
    meddf = pd.read_table(MED_FILE, index_col="#SampleID")
    # rename cols from Japanese to English
    meddf = meddf.rename(columns={
        "整腸剤": "Intestinal regulator", 
        "アスピリン": "Aspirin", 
        "アセトアミノフェン": "Acetaminophen", 
        "スタチン": "Statin", 
        "ゼチーア": "Ezetimibe", 
        "抗アレルギー": "Antiallergics", 
        "ウルソ": "Urso"
    })
    
    # merge to questionary table
    qmeddf = qdf7.merge(meddf, left_on='MBID', right_index=True, how='left')
    qdf7 = qdf7.fillna({"Intestinal regulator": "Unknown", "Aspirin": "Unknown", "Acetaminophen": "Unknown", 
                        "Statin": "Unknown", "Ezetimibe": "Unknown", "Antiallergics": "Unknown", "Urso": "Unknown"})
    
    # fixed error in MBIDs
    err_idx = qmeddf[(qmeddf.QNID == 'QN104485') | (qmeddf.QNID == 'QN105473')].index
    qmeddf.loc[err_idx, 'MBID'] = qmeddf.loc[err_idx, 'QNID'].apply(get_MBID, df=retdf)  ##
    
    # SUBJID	MBID	QNID
    # 2134	"MB004073
    # MB008141"	QN104485
    # 2033	"MB000515
    # MB000477"	QN105473
    
    # save
    qmeddf.to_csv(OUTDIR / QUESTIONARY_OUT_NAME, sep="\t")
    print(f"Saved: {OUTDIR / QUESTIONARY_OUT_NAME}")

if __name__ == "__main__":
    main()