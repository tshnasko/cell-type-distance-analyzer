import pandas as pd
import yaml
import os
import numpy as np
import math
import argparse

def load_config(config_path):
    with open(config_path, "r") as f:
        return yaml.safe_load(f)

def read_csv(file_path):
    return pd.read_csv(file_path)

def build_per_key_compare_report(
    merged: pd.DataFrame,
    key_col: str,
    compare_cols: list,
    output_path: str,
    error_mode: str = "abs"):
    os.makedirs(output_path, exist_ok=True)

    out = merged[[key_col]].copy()

    # Status: missing_in_pred if ALL pred cols are NaN (or missing)
    pred_cols_existing = [f"{c}_pred" for c in compare_cols if f"{c}_pred" in merged.columns]
    if pred_cols_existing:
        out["status"] = np.where(merged[pred_cols_existing].isna().all(axis=1), "missing_in_pred", "ok")
    else:
        out["status"] = "missing_in_pred"

    for col in compare_cols:
        true_col = f"{col}_true"
        pred_col = f"{col}_pred"

        true = pd.to_numeric(merged.get(true_col), errors="coerce").fillna(0.0)
        pred = pd.to_numeric(merged.get(pred_col), errors="coerce")

        out[true_col] = true
        out[pred_col] = pred

        diff = (pred.fillna(0.0) - true)

        if error_mode == "abs":
            out[f"{col}_error"] = diff.abs()
        else:
            out[f"{col}_error"] = round(diff / true, 2)

    out_path = os.path.join(output_path, "per_key_compare_report_wide.csv")
    out.to_csv(out_path, index=False)
    print("✅ Per-key compare report saved to:", out_path)

    # Adding Missing Keys
    missing_keys = out.loc[out["status"] == "missing_in_pred", [key_col]]
    missing_path = os.path.join(output_path, "missing_in_pred_keys.csv")
    missing_keys.to_csv(missing_path, index=False)
    print("✅ Missing-in-pred key list saved to:", missing_path)

    return out


def reshape_long_to_wide(df, cfg):

    case_col = cfg["case_id_col"]
    axis_col = cfg["axis_col"]
    value_col = cfg["value_col"]

    print(df)
    
    df_wide = df.pivot(index=case_col, columns=axis_col, values=value_col)
    df_wide = df_wide.fillna(0).astype(float)

    df_wide = df_wide.reset_index()
    df_wide.columns.name = None  

    return df_wide

def rename_axis_columns(df, axis_mapping):
    """Rename columns from axis names (X, Y, Z) to target column names."""
    return df.rename(columns=axis_mapping)

def compare_csvs(df_pred, df_true, config_path="config.yaml", output_path=None):
    cfg = load_config(config_path)

    df_long = df_pred
    df_wide_true = df_true

    df_wide = reshape_long_to_wide(df_long, cfg)
    df_wide = rename_axis_columns(df_wide, cfg["axis_mapping"])

    key_col = cfg["case_id_col"]
    cmp_cols = cfg["compare_columns"]

    merged = pd.merge(
        df_wide_true,
        df_wide,
        on=key_col,
        how="left",
        suffixes=("_true", "_pred")
    )

    pd.set_option("display.max_columns", None)

    build_per_key_compare_report(
        merged=merged,
        key_col=key_col,
        compare_cols=cmp_cols,
        output_path=output_path,
        error_mode="percent"
    )

def compare(df_pred, df_true):
    df_pred['key_id'] = df_pred['CaseID'].str.split("_", n=1).str[0]
    df_pred = df_pred[df_pred['subtype'] != 'all']
    df_true['key_id'] = df_true['Subject'].str.split("-", n=1).str[0]

    compare_csvs(df_pred, df_true, config_path="config_rna.yaml", output_path="./validation/rna_scope_comparisons")

if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Validate RNA-scope cell counts: predicted vs true"
    )

    parser.add_argument(
        "--pred",
        required=True,
        help="Path to predicted (long-format) CSV"
    )

    parser.add_argument(
        "--true",
        required=True,
        help="Path to true (wide-format) CSV"
    )

    parser.add_argument(
        "--config",
        required=True,
        help="Path to YAML config file (e.g. config_rna.yaml)"
    )

    parser.add_argument(
        "--out",
        required=True,
        help="Output directory for comparison reports"
    )

    args = parser.parse_args()
    df1 = read_csv(args.pred)
    df2 = read_csv(args.true)
    compare(df1, df2)


"""
python validate_cell_count.py \
  --pred ../outputs/data/processed_v3_1/results_collated/rna_scope/TABLE_2_all.csv \
  --true ./inputs/lotfi_rna_scope_true_results.csv \
  --config config_rna.yaml \
  --out ./validation/rna_scope_comparisons
"""