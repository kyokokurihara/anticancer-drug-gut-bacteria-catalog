from pathlib import Path
from datetime import date
from typing import Any
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ======================
# CONFIG (Input/Output)
# ======================
RUN_NAME = "01_cohort"
basepath = "/Volumes/Project/home/kyokokuri/240730Pre_Post/uniq/260319_CLR_raw"
BASE_OUTDIR = Path(basepath)
OUTDIR = BASE_OUTDIR / RUN_NAME

METAFILE = Path("/Volumes/Project/home/kyokokuri/240730Pre_Post/dataset/240801PFS_MBID_QNID_231031EDC.csv")

# cohort definition
PRE_MIN_DAYS = -14          # keep rows with Pre_time_diff >= -14
POST_WIN_MIN = 0            # 0 <= (end/exhausti - post) <= 28
POST_WIN_MAX = 28

SAVE_CSV_NAME = "pre_post_14_0_0_0_28_status_uniq.csv"


# ======================
# helper funcs
# ======================
def time_diff(the_date: str, lb_date: str) -> Any:
    """
    time diff = LB date - therapy date (days)
    """
    if the_date == "_":
        return "_"
    if "unk" in the_date or lb_date == "_":
        return "_"
    if "UNK" in the_date or lb_date == "_":
        return "_"

    # therapy start date
    thedate = date.fromisoformat(the_date)

    # facal sampling date
    lb_date = lb_date.split(" ")[0]
    lbdate = date.fromisoformat(lb_date)

    # difference
    dt = lbdate - thedate

    return dt.days


def time_mask(status: Any, end: Any, exhausti: Any) -> bool:
    """
    True if:
      - status==20 and 0<=exhausti<=28
      - status==30 and 0<=end<=28
    else False
    """
    if status != status:
        print("Warning: status NaN")

    if status == 30:
        if end == "_":
            print("Warning: status 30 but not Disconti date")
            return False
        return (end >= POST_WIN_MIN) and (end <= POST_WIN_MAX)

    if status == 20:
        if exhausti == "_":
            print("Warning: status 20 but no Exhausti date")
            return False
        return (exhausti >= POST_WIN_MIN) and (exhausti <= POST_WIN_MAX)

    return False


def to_int_list_excluding_underscore(series: pd.Series) -> list[int]:
    s = series[series != "_"]
    s = s.dropna()
    return s.apply(int).to_list()


# ======================
# Pipeline
# ======================
def choose_sample(metafile: Path) -> pd.DataFrame:
    metadf = pd.read_csv(metafile)
    print("original dataset size:", metadf.shape)

    # drop column
    if "BMI_CAT" in metadf.columns:
        metadf = metadf.drop(columns=["BMI_CAT"])

    # fill NaN with '_' only for Disconti_date_tre_t_en
    metadf.fillna({"Disconti_date_tre_t_en": "_"}, inplace=True)

    # unify date format for end date
    metadf.loc[:, "Disconti_date_tre_t_en"] = metadf["Disconti_date_tre_t_en"].apply(lambda x: x if x == "_" else x.replace("/", "-"))

    # calc post - (end/exhausti)
    metadf.loc[:, "Post_end_diff"] = metadf.apply(
        lambda x: time_diff(x.Disconti_date_tre_t_en, x.Post_LBDAT), axis=1
    )
    metadf.loc[:, "Post_exhausti_diff"] = metadf.apply(
        lambda x: time_diff(x.Exhausti_date, x.Post_LBDAT), axis=1
    )

    # keep pre & post samples
    ppdf = metadf[(metadf.Pre_time_diff != "_") & (metadf.Post_time_diff != "_")].copy()
    print("# with pre and post samples:", ppdf.shape)

    # dtype to int
    ppdf.loc[:, "Pre_time_diff"] = ppdf["Pre_time_diff"].astype(int)
    ppdf.loc[:, "Post_time_diff"] = ppdf["Post_time_diff"].astype(int)

    # pre threshold
    ppdf2 = ppdf[ppdf.Pre_time_diff >= PRE_MIN_DAYS].copy()
    print(f"# with pre samples taken within {PRE_MIN_DAYS} days:", ppdf2.shape)

    # require at least one of end/exhausti diff not '_'
    ppdf3 = ppdf2[(ppdf2.Post_end_diff != "_") | (ppdf2.Post_exhausti_diff != "_")].copy()
    print(f"# with post samples with date:", ppdf3.shape)

    # status-aware 0-28 window
    mask = ppdf3.apply(lambda x: time_mask(x.Therapy_status, x.Post_end_diff, x.Post_exhausti_diff), axis=1)
    ppdf4 = ppdf3[mask].copy()
    print(f"# with post samples taken within {POST_WIN_MAX} days:", ppdf4.shape)

    # one per patient
    ppdf5 = ppdf4.groupby("SUBJID").first().reset_index().drop("SUBJID", axis=1)
    print(f"# uniq patient:", ppdf5.shape)

    return ppdf5


def save_hist_from_lst(lst: list[int], title: str, outpath: Path) -> None:
    if len(lst) == 0:
        print(f"Skip histogram (empty): {title}")
        return
    plt.style.use('seaborn-v0_8-dark-palette')
    bins = np.arange(min(lst)-1, max(lst)+1, 1)
    plt.figure(dpi=300)
    plt.hist(lst, bins=bins)
    plt.title(f"{title} (n={len(lst)})")
    plt.tight_layout()
    plt.savefig(outpath)
    plt.close()


def main() -> None:
    # output directory
    OUTDIR.mkdir(parents=True, exist_ok=True)

    # create table
    resdf = choose_sample(METAFILE)
    print("output table shape:", resdf.shape)
    # save
    out_csv = OUTDIR / SAVE_CSV_NAME
    resdf.to_csv(out_csv, index=False)
    print("Saved:", out_csv)

    # plot
    # pre
    lst_pre = to_int_list_excluding_underscore(resdf["Pre_time_diff"])
    save_hist_from_lst(
        lst_pre,
        "Pre-Treatment start",
        OUTDIR / "daydist_pre_14_0_0_28_st_uniq.pdf"
    )
    # exhausti
    lst_exh = to_int_list_excluding_underscore(resdf.loc[resdf["Therapy_status"]==20, "Post_exhausti_diff"])  ##
    save_hist_from_lst(
        lst_exh,
        "Exhausti-Post",
        OUTDIR / "daydist_exhausti_14_0_0_28_st_uniq.pdf"
    )
    # end
    lst_end = to_int_list_excluding_underscore(resdf.loc[resdf["Therapy_status"]==30, "Post_end_diff"])
    save_hist_from_lst(
        lst_end,
        "End-Post",
        OUTDIR / "daydist_end_14_0_0_28_st_uniq.pdf"
    )


if __name__ == "__main__":
    main()