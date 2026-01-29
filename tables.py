\
import pandas as pd
import numpy as np

def build_table_1(case_id, group_PD, neurons_px, pts_du_mm, pca_signed_mm, loess_signed_mm, vsnc_um, inside):
    rows = []
    for i,n in enumerate(neurons_px):
        rows.append({
            "CaseID": case_id,
            "group": group_PD,
            "idx": i,
            "subtype": n["Subtype"],
            "x_um": int(round(pts_du_mm[i,0]*1000.0)),
            "y_um": int(round(pts_du_mm[i,1]*1000.0)),
            "PCA_um": int(round(pca_signed_mm[i]*1000.0)),
            "Loess_um": int(round(loess_signed_mm[i]*1000.0)),
            "vSNc_um": int(vsnc_um[i]),
            "in_snc": bool(inside[i])
        })
    return pd.DataFrame(rows, columns=["CaseID","group","idx","subtype","x_um","y_um","PCA_um","Loess_um","vSNc_um","in_snc"])

def _agg_stats_int_um(vals):
    if len(vals)==0:
        return dict(N=0, mean=0, sd=0, median=0, sem=0)
    arr = np.array(vals, dtype=float)
    return dict(
        N = int(arr.size),
        mean = int(round(arr.mean())),
        sd = int(round(arr.std(ddof=1))) if arr.size>1 else 0,
        median = int(round(np.median(arr))),
        sem = int(round(arr.std(ddof=1)/np.sqrt(arr.size))) if arr.size>1 else 0
    )

def build_table_2(case_id, group_PD, t1: pd.DataFrame, in_only=False):
    df = t1.copy()
    if in_only:
        df = df[df["in_snc"]==True]
    rows = []

    groups = sorted(df["subtype"].unique()) if not df.empty else []
    for st in groups + (["all"] if not df.empty else []):
        sub = df if st=="all" else df[df["subtype"]==st]
        frac = float((df["in_snc"].sum()/len(df))) if len(df)>0 else 0.0
        stats_pca   = _agg_stats_int_um(sub["PCA_um"].values if len(sub)>0 else [])
        stats_loess = _agg_stats_int_um(sub["Loess_um"].values if len(sub)>0 else [])
        stats_vsnc  = _agg_stats_int_um(sub["vSNc_um"].values if len(sub)>0 else [])
        rows.append({
            "CaseID": case_id,
            "group": group_PD,
            "subtype": st,
            "N": stats_pca["N"],
            "frac_in_snc": (round(frac, 3) if st=="all" else round( (sub['in_snc'].sum()/len(sub)) if len(sub)>0 else 0.0, 3)),
            "PCA_mean_um": stats_pca["mean"], "PCA_sd_um": stats_pca["sd"], "PCA_median_um": stats_pca["median"], "PCA_sem_um": stats_pca["sem"],
            "Loess_mean_um": stats_loess["mean"], "Loess_sd_um": stats_loess["sd"], "Loess_median_um": stats_loess["median"], "Loess_sem_um": stats_loess["sem"],
            "vSNc_mean_um": stats_vsnc["mean"], "vSNc_sd_um": stats_vsnc["sd"], "vSNc_median_um": stats_vsnc["median"], "vSNc_sem_um": stats_vsnc["sem"]
        })
    cols = ["CaseID", "group", "subtype","N","frac_in_snc",
            "PCA_mean_um","PCA_sd_um","PCA_median_um","PCA_sem_um",
            "Loess_mean_um","Loess_sd_um","Loess_median_um","Loess_sem_um",
            "vSNc_mean_um","vSNc_sd_um","vSNc_median_um","vSNc_sem_um"]
    return pd.DataFrame(rows, columns=cols)
