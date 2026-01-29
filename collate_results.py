import pandas as pd
import pathlib
import argparse

def collate_tables(path: str, out_dir: str):
    root = pathlib.Path(path)
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Define which groups to collect
    patterns = {
        "TABLE_1": "Table_1*.csv",
        "TABLE_2_all": "Table_2_all*.csv",
        "TABLE_2_in": "Table_2_in*.csv",
    }

    for name, pattern in patterns.items():
        all_dfs = []

        for case_dir in root.iterdir():
            if case_dir.is_dir():
                for csv_file in case_dir.glob(pattern):
                    try:
                        df = pd.read_csv(csv_file)
                        all_dfs.append(df)
                        print(f"[INFO] Added {csv_file} to {name}")
                    except Exception as e:
                        print(f"[WARN] Failed to read {csv_file}: {e}")

        if not all_dfs:
            print(f"[INFO] No files found for {name}")
            continue

        final_df = pd.concat(all_dfs, ignore_index=True)
        out_path = out_dir / f"{name}.csv"
        final_df.to_csv(out_path, index=False)
        print(f"[DONE] Saved collated {name} → {out_path}")


def pivot_group(df):
    metrics = ["PCA_um", "Loess_um", "vSNc_um"]
    groups = ["nonPD", "PD"]
    row1 = []  
    row2 = []  
    row3 = []  

    columns = {}  

    col_index = 0

    for group in groups:
        df_group = df[df["group"] == group]

        for metric in metrics:
            for subtype in df_group["subtype"].unique():

                values = df_group.loc[df_group["subtype"] == subtype, metric].reset_index(drop=True)

                col_name = f"{metric.replace('_um', '')}_{subtype}_{group}_{col_index}"
                col_index += 1

                columns[col_name] = values

                row1.append(metric.replace("_um", ""))
                row2.append(subtype)
                row3.append(group)
    colnames = list(columns.keys()) 
    header_df = pd.DataFrame([row1, row2, row3], columns=colnames)
    data_df = pd.DataFrame(columns)

    result = pd.concat([header_df, data_df], ignore_index=True)
    result.columns = [""] * result.shape[1]
    return result

def main():
    parser = argparse.ArgumentParser(description="Merge CSV files across case_ids for Table_1, Table_2_all, Table_2_in")
    parser.add_argument("--path", type=str, required=True, help="Root path containing case_id subfolders")
    parser.add_argument("--output", type=str, required=True, help="Directory to save collated CSV files")

    args = parser.parse_args()
    collate_tables(args.path, args.output)
    df_pivot = pd.read_csv(pathlib.Path(args.output) / "TABLE_1.csv")
    df_pivot_in = df_pivot[df_pivot["in_snc"] == True]
    assert len(df_pivot) > len(df_pivot_in), "Filtered in_snc data should be smaller than full data"
    pivot_final = pivot_group(df_pivot)
    pivot_final.to_csv(pathlib.Path(args.output) / "TABLE_1_pivoted.csv", index=False)

    pivot_final_in = pivot_group(df_pivot_in)
    pivot_final_in.to_csv(pathlib.Path(args.output) / "TABLE_1_pivoted_in.csv", index=False)

if __name__ == "__main__":
    main()
