#######################################################################
#  Immuno Distance Analysis GUI – FULL UPDATED FILE (0-decimal trunc)
#######################################################################

import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

from scipy import stats
from statsmodels.stats.anova import AnovaRM
from statsmodels.stats.multicomp import MultiComparison
import statsmodels.api as sm

sns.set(style="whitegrid")

#######################################################################
#  GLOBAL TRUNCATION HELPERS
#######################################################################

def trunc(x, digits=0):
    """Truncate x to <digits> decimal places without rounding."""
    if pd.isnull(x):
        return x
    factor = 10 ** digits
    return np.trunc(x * factor) / factor

def trunc_p(x):
    """Truncate p-values to plain decimal, no scientific notation."""
    if pd.isnull(x):
        return x
    return trunc(x, 4)   # keep 4 decimals for p-values


#######################################################################
#                            MAIN GUI CLASS
#######################################################################

class ImmunoGUI(tk.Tk):
    def __init__(self):
        super().__init__()

        self.title("Immuno Distance Analysis GUI")
        self.geometry("1100x750")

        self.df = None
        self.group_values = []
        self.subtype_values = []
        self.distance_cols = ["vSNc_um", "Loess_um", "PCA_um"]

        self.create_widgets()


#######################################################################
#                            WIDGETS / TABS
#######################################################################

    def create_widgets(self):
        """Create file loader + tabs."""
        top = ttk.Frame(self)
        top.pack(fill="x", padx=10, pady=5)

        ttk.Button(top, text="Load CSV File", command=self.load_file).pack(side="left")
        self.file_label = ttk.Label(top, text="No file loaded")
        self.file_label.pack(side="left", padx=10)

        self.notebook = ttk.Notebook(self)
        self.notebook.pack(fill="both", expand=True, padx=10, pady=10)

        self.create_summary_tab()
        self.create_barplot_tab()
        self.create_violin_tab()
        self.create_stats_tab()


#######################################################################
#                           LOAD FILE
#######################################################################

    def load_file(self):
        path = filedialog.askopenfilename(
            title="Select CSV",
            filetypes=[("CSV", "*.csv")]
        )
        if not path:
            return

        try:
            self.df = pd.read_csv(path)
        except Exception as e:
            messagebox.showerror("Error", f"Could not read CSV:\n{e}")
            return

        # Clean boolean
        if "in_snc" in self.df.columns:
            self.df["in_snc"] = self.df["in_snc"].astype(str).str.upper().isin(["TRUE","1","T"])

        self.file_label.config(text=f"Loaded: {path.split('/')[-1]}")
        self.update_options()
        messagebox.showinfo("Loaded!", "File loaded successfully.")


#######################################################################
#                      UPDATE COMBO OPTIONS
#######################################################################

    def update_options(self):
        if self.df is None:
            return

        # Unique group/subtype options
        self.group_values = sorted(self.df["group"].dropna().unique()) if "group" in self.df.columns else []
        self.subtype_values = sorted(self.df["subtype"].dropna().unique()) if "subtype" in self.df.columns else []

        #### SUMMARY TAB
        self.summary_group_combo["values"] = ["All"] + self.group_values
        self.summary_group_combo.set("All")
        self.summary_subtype_combo["values"] = ["All"] + self.subtype_values
        self.summary_subtype_combo.set("All")

        #### BAR TAB
        self.bar_group_combo["values"] = ["PD", "nonPD", "Both"]
        self.bar_group_combo.set("Both")
        self.bar_y_metric_combo["values"] = ["fraction_in_snc", "mean_distance"]
        self.bar_y_metric_combo.set("fraction_in_snc")
        self.bar_distance_combo["values"] = self.distance_cols
        self.bar_subtype_listbox.delete(0, tk.END)
        for s in self.subtype_values:
            self.bar_subtype_listbox.insert(tk.END, s)

        #### VIOLIN TAB
        self.violin_group_combo["values"] = ["PD", "nonPD", "Both"]
        self.violin_distance_combo["values"] = self.distance_cols
        self.violin_subtype_listbox.delete(0, tk.END)
        for s in self.subtype_values:
            self.violin_subtype_listbox.insert(tk.END, s)

        #### STATS TAB
        self.ttest_subtype_combo["values"] = self.subtype_values
        if self.subtype_values:
            self.ttest_subtype_combo.set(self.subtype_values[0])
        self.ttest_distance_combo["values"] = self.distance_cols

        self.anova_group_combo["values"] = ["PD", "nonPD"]
        self.anova_group_combo.set("nonPD")
        self.anova_distance_combo["values"] = self.distance_cols
        self.anova_subtype_listbox.delete(0, tk.END)
        for s in self.subtype_values:
            self.anova_subtype_listbox.insert(tk.END, s)

        self.rm_group_combo["values"] = ["PD", "nonPD", "Both"]
        self.rm_subtype_combo["values"] = self.subtype_values


#######################################################################
#                         SUMMARY TAB
#######################################################################

    def create_summary_tab(self):
        frame = ttk.Frame(self.notebook)
        self.notebook.add(frame, text="Summary Stats")

        ctrl = ttk.LabelFrame(frame, text="Options")
        ctrl.pack(fill="x", padx=5, pady=5)

        ttk.Label(ctrl, text="Group:").grid(row=0, column=0)
        self.summary_group_combo = ttk.Combobox(ctrl, state="readonly", width=12)
        self.summary_group_combo.grid(row=0, column=1)

        ttk.Label(ctrl, text="Subtype:").grid(row=0, column=2)
        self.summary_subtype_combo = ttk.Combobox(ctrl, state="readonly", width=12)
        self.summary_subtype_combo.grid(row=0, column=3)

        self.summary_in_snc_var = tk.BooleanVar()
        ttk.Checkbutton(ctrl, text="Only in SNc", variable=self.summary_in_snc_var)\
            .grid(row=1, column=0)

        ttk.Button(ctrl, text="Generate Summary", command=self.run_summary_stats)\
            .grid(row=1, column=3)

        out = ttk.Frame(frame)
        out.pack(fill="both", expand=True)
        self.summary_text = tk.Text(out)
        self.summary_text.pack(fill="both", expand=True)

    def run_summary_stats(self):
        if self.df is None:
            messagebox.showwarning("Missing", "Load CSV first.")
            return

        df = self.df.copy()

        # Filters
        gsel = self.summary_group_combo.get()
        ssel = self.summary_subtype_combo.get()
        snc = self.summary_in_snc_var.get()

        if gsel != "All":
            df = df[df["group"] == gsel]
        if ssel != "All":
            df = df[df["subtype"] == ssel]
        if snc:
            df = df[df["in_snc"] == True]

        # Remove Anxa1-only cells
        df = df[df["subtype"] != "Anxa1"]

        if df.empty:
            messagebox.showwarning("Empty", "No data after filtering.")
            return

        group_cols = ["group", "subtype"]

        # fraction_in_snc = (# True) / (total) --> NO TRUNCATION
        def frac_snc(g):
            if "in_snc" not in g:
                return 0.0
            return float(g["in_snc"].mean())   # keep real fraction

        # Build long-format summary rows
        rows = []
        for (grp, st), g in df.groupby(group_cols):

            count = int(g.shape[0])
            fraction = frac_snc(g)

            for dcol in ["vSNc_um", "Loess_um", "PCA_um"]:

                if dcol not in g.columns:
                    continue

                mean_val = int(g[dcol].mean())     # truncate
                std_raw = g[dcol].std()
                std_val = 0 if pd.isna(std_raw) else int(std_raw)
                
                rows.append({
                    "group": grp,
                    "subtype": st,
                    "distance_type": dcol.replace("_um", ""),
                    "count": count,
                    "fraction_in_snc": round(fraction,2),    # not truncated!
                    "mean": mean_val,
                    "std": std_val
                })

        summary = pd.DataFrame(rows)

        # ---- A) Print to text box ----
        self.summary_text.delete("1.0", tk.END)
        self.summary_text.insert(tk.END, summary.to_string(index=False))

        # ---- B) Save to CSV ----
        try:
            summary.to_csv("summary_stats_long_format.csv", index=False)
        except Exception as e:
            print("Could not write CSV:", e)

#######################################################################
#                         BAR PLOT TAB
#######################################################################

    def create_barplot_tab(self):
        frame = ttk.Frame(self.notebook)
        self.notebook.add(frame, text="Bar Plots")

        ctrl = ttk.LabelFrame(frame, text="Options")
        ctrl.pack(fill="x", padx=5, pady=5)

        ttk.Label(ctrl, text="Y metric:").grid(row=0, column=0)
        self.bar_y_metric_combo = ttk.Combobox(ctrl, state="readonly", width=15)
        self.bar_y_metric_combo.grid(row=0, column=1)

        ttk.Label(ctrl, text="Distance:").grid(row=0, column=2)
        self.bar_distance_combo = ttk.Combobox(ctrl, state="readonly", width=15)
        self.bar_distance_combo.grid(row=0, column=3)

        ttk.Label(ctrl, text="Group:").grid(row=1, column=0)
        self.bar_group_combo = ttk.Combobox(ctrl, state="readonly", width=15)
        self.bar_group_combo.grid(row=1, column=1)

        ttk.Label(ctrl, text="Subtypes:").grid(row=2, column=0)
        self.bar_subtype_listbox = tk.Listbox(ctrl, selectmode="multiple", height=6)
        self.bar_subtype_listbox.grid(row=2, column=1)

        ttk.Button(ctrl, text="Generate Bar Plot", command=self.run_bar_plot)\
            .grid(row=3, column=3)

    def run_bar_plot(self):
        if self.df is None:
            messagebox.showwarning("Missing", "Load file first.")
            return

        df = self.df.copy()

        y_metric = self.bar_y_metric_combo.get()
        dist = self.bar_distance_combo.get()
        gsel = self.bar_group_combo.get()

        df = df[df["subtype"] != "Anxa1"]

        if gsel in ["PD", "nonPD"]:
            df = df[df["group"] == gsel]

        # subtype filter
        sel = self.bar_subtype_listbox.curselection()
        if sel:
            sts = [self.bar_subtype_listbox.get(i) for i in sel]
            df = df[df["subtype"].isin(sts)]

        if df.empty:
            messagebox.showwarning("Empty", "No data after filtering.")
            return

        # summary
        gb = []
        if gsel == "Both":
            gb.append("group")
        gb.append("subtype")

        def frac(x):
            return x["in_snc"].mean() if "in_snc" in x.columns else np.nan

        summary = (
            df.groupby(gb)
              .apply(lambda g: pd.Series({
                  "fraction_in_snc": trunc(frac(g), 0),
                  "mean_distance": trunc(g[dist].mean(), 0)
              }))
              .reset_index()
        )

        plt.figure(figsize=(9,7))
        val = "fraction_in_snc" if y_metric=="fraction_in_snc" else "mean_distance"

        sns.barplot(data=summary, x="subtype", y=val,
                    hue=("group" if gsel=="Both" else None),
                    ci=None)

        plt.title(f"Bar Plot – {val}")
        plt.xticks(rotation=30)
        plt.tight_layout()
        plt.show()


#######################################################################
#                           VIOLIN PLOT TAB
#######################################################################

    def create_violin_tab(self):
        frame = ttk.Frame(self.notebook)
        self.notebook.add(frame, text="Violin Plots")

        ctrl = ttk.LabelFrame(frame, text="Options")
        ctrl.pack(fill="x", padx=5, pady=5)

        ttk.Label(ctrl, text="Group:").grid(row=0, column=0)
        self.violin_group_combo = ttk.Combobox(ctrl, state="readonly", width=15)
        self.violin_group_combo.grid(row=0, column=1)

        ttk.Label(ctrl, text="Distance:").grid(row=0, column=2)
        self.violin_distance_combo = ttk.Combobox(ctrl, state="readonly", width=15)
        self.violin_distance_combo.grid(row=0, column=3)

        ttk.Label(ctrl, text="Subtypes:").grid(row=1, column=0)
        self.violin_subtype_listbox = tk.Listbox(ctrl, selectmode="multiple", height=6)
        self.violin_subtype_listbox.grid(row=1, column=1)

        self.violin_in_snc_var = tk.BooleanVar()
        ttk.Checkbutton(ctrl, text="Only in SNc", variable=self.violin_in_snc_var)\
            .grid(row=2, column=0)

        self.violin_swarm_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(ctrl, text="Add scatter", variable=self.violin_swarm_var)\
            .grid(row=2, column=1)

        ttk.Button(ctrl, text="Generate Violin Plot", command=self.run_violin_plot)\
            .grid(row=3, column=3)


#######################################################################
#                      VIOLIN PLOT FUNCTION
#######################################################################

    def run_violin_plot(self):
        if self.df is None:
            messagebox.showwarning("Missing", "Load CSV first.")
            return

        df = self.df.copy()
        gsel = self.violin_group_combo.get()
        dist = self.violin_distance_combo.get()
        snc = self.violin_in_snc_var.get()
        add_swarm = self.violin_swarm_var.get()

        if gsel in ["PD", "nonPD"]:
            df = df[df["group"] == gsel]

        sel = self.violin_subtype_listbox.curselection()
        if sel:
            sts = [self.violin_subtype_listbox.get(i) for i in sel]
            df = df[df["subtype"].isin(sts)]

        if snc:
            df = df[df["in_snc"] == True]

        df = df[df["subtype"] != "Anxa1"]

        if df.empty:
            messagebox.showwarning("Empty", "No data for plot.")
            return

        plt.figure(figsize=(10,7))
        sns.set_theme(style="whitegrid", context="talk")

        # Palette
        subtypes = df["subtype"].unique()
        palette = sns.color_palette("husl", len(subtypes))

        # Base violin
        sns.violinplot(
            data=df, x="subtype", y=dist,
            palette=palette,
            inner=None, linewidth=1.3
        )

        # Darker pastel scatter
        def pastelize(color, factor=0.25):
            r, g, b = sns.color_palette([color])[0]
            return (r + (1-r)*factor, g + (1-g)*factor, b + (1-b)*factor)

        pastel_map = {st: pastelize(palette[i]) for i, st in enumerate(subtypes)}

        if add_swarm:
            for st in subtypes:
                ss = df[df["subtype"] == st]
                sns.stripplot(
                    data=ss, x="subtype", y=dist,
                    jitter=0.22, size=4,
                    color=pastel_map[st],
                    alpha=0.85
                )

        # Summary stats
        summary = df.groupby("subtype")[dist].agg(["mean", "std"])
        summary["mean"] = summary["mean"].apply(lambda x: trunc(x, 0))
        summary["std"] = summary["std"].apply(lambda x: trunc(x, 0))

        # Mean + SD overlay
        for i, st in enumerate(summary.index):
            m = summary.loc[st, "mean"]
            s = summary.loc[st, "std"]
            plt.scatter(i, m, color="red", s=130, marker="D", zorder=9)
            plt.plot([i,i], [m-s, m+s], color="red", linewidth=2)

        # Text box summary
        txt = "\n".join([
            f"{st}: mean={summary.loc[st,'mean']}, std={summary.loc[st,'std']}"
            for st in summary.index
        ])

        plt.gca().text(
            1.02, 0.5, txt,
            transform=plt.gca().transAxes,
            va="center",
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.9),
            fontsize=12
        )

        plt.title(f"Enhanced Violin Plot – {dist}")
        plt.xticks(rotation=30)
        plt.tight_layout()
        plt.show()


#######################################################################
#                         STATS TAB
#######################################################################

    def create_stats_tab(self):
        frame = ttk.Frame(self.notebook)
        self.notebook.add(frame, text="Parametric Tests")

        top = ttk.Frame(frame)
        top.pack(fill="x")

        ###############################################################
        # t-test frame
        ###############################################################
        tframe = ttk.LabelFrame(top, text="Welch t-test (PD vs nonPD)")
        tframe.grid(row=0, column=0, padx=5, pady=5, sticky="nsew")

        ttk.Label(tframe, text="Subtype:").grid(row=0, column=0)
        self.ttest_subtype_combo = ttk.Combobox(tframe, width=12, state="readonly")
        self.ttest_subtype_combo.grid(row=0, column=1)

        ttk.Label(tframe, text="Distance:").grid(row=1, column=0)
        self.ttest_distance_combo = ttk.Combobox(tframe, width=12, state="readonly")
        self.ttest_distance_combo.grid(row=1, column=1)

        self.ttest_in_snc_var = tk.BooleanVar()
        ttk.Checkbutton(tframe, text="Only in SNc", variable=self.ttest_in_snc_var)\
            .grid(row=2, column=0)

        ttk.Button(tframe, text="Run t-test", command=self.run_ttest)\
            .grid(row=3, column=1)

        ###############################################################
        # ANOVA frame
        ###############################################################
        aframe = ttk.LabelFrame(top, text="One-way ANOVA")
        aframe.grid(row=0, column=1, padx=5, pady=5)

        ttk.Label(aframe, text="Group:").grid(row=0, column=0)
        self.anova_group_combo = ttk.Combobox(aframe, width=12, state="readonly")
        self.anova_group_combo.grid(row=0, column=1)

        ttk.Label(aframe, text="Distance:").grid(row=1, column=0)
        self.anova_distance_combo = ttk.Combobox(aframe, width=12, state="readonly")
        self.anova_distance_combo.grid(row=1, column=1)

        ttk.Label(aframe, text="Subtypes:").grid(row=2, column=0)
        self.anova_subtype_listbox = tk.Listbox(aframe, selectmode="multiple", height=6)
        self.anova_subtype_listbox.grid(row=2, column=1)

        self.anova_in_snc_var = tk.BooleanVar()
        ttk.Checkbutton(aframe, text="Only SNc", variable=self.anova_in_snc_var)\
            .grid(row=3, column=0)

        ttk.Button(aframe, text="Run ANOVA + Tukey", command=self.run_anova)\
            .grid(row=4, column=1)

        ###############################################################
        # RM-ANOVA frame
        ###############################################################
        rframe = ttk.LabelFrame(top, text="Repeated Measures ANOVA")
        rframe.grid(row=0, column=2, padx=5)

        ttk.Label(rframe, text="Group:").grid(row=0, column=0)
        self.rm_group_combo = ttk.Combobox(rframe, width=12, state="readonly")
        self.rm_group_combo.grid(row=0, column=1)

        ttk.Label(rframe, text="Subtype:").grid(row=1, column=0)
        self.rm_subtype_combo = ttk.Combobox(rframe, width=12, state="readonly")
        self.rm_subtype_combo.grid(row=1, column=1)

        self.rm_in_snc_var = tk.BooleanVar()
        ttk.Checkbutton(rframe, text="Only SNc", variable=self.rm_in_snc_var)\
            .grid(row=2, column=0)

        ttk.Button(rframe, text="Run RM-ANOVA", command=self.run_rm_anova)\
            .grid(row=3, column=1)

        ###############################################################
        # OUTPUT BOX
        ###############################################################
        outf = ttk.LabelFrame(frame, text="Results")
        outf.pack(fill="both", expand=True)

        self.stats_text = tk.Text(outf)
        self.stats_text.pack(fill="both", expand=True)


#######################################################################
#                          T-TEST FUNCTION
#######################################################################

    def run_ttest(self):
        if self.df is None:
            messagebox.showwarning("Missing", "Load file first.")
            return

        df = self.df.copy()
        subtype = self.ttest_subtype_combo.get()
        dist = self.ttest_distance_combo.get()
        snc = self.ttest_in_snc_var.get()

        df = df[df["subtype"] == subtype]
        df = df[df["subtype"] != "Anxa1"]
        if snc:
            df = df[df["in_snc"] == True]

        pd_vals = df[df["group"]=="PD"][dist].dropna()
        non_vals = df[df["group"]=="nonPD"][dist].dropna()

        t, p = stats.ttest_ind(pd_vals, non_vals, equal_var=False)

        # Cohen d
        pool = np.sqrt( ((pd_vals.var()* (len(pd_vals)-1)) +
                         (non_vals.var()* (len(non_vals)-1))) /
                        (len(pd_vals)+len(non_vals)-2) )
        d = (pd_vals.mean() - non_vals.mean()) / pool if pool!=0 else 0

        out = []
        out.append(f"Welch t-test (PD vs nonPD) – subtype {subtype}, dist {dist}")
        out.append(f"PD: n={len(pd_vals)}, mean={trunc(pd_vals.mean(),0)}, std={trunc(pd_vals.std(),0)}")
        out.append(f"nonPD: n={len(non_vals)}, mean={trunc(non_vals.mean(),0)}, std={trunc(non_vals.std(),0)}")
        out.append(f"t-stat = {trunc(t,0)}, p = {trunc_p(p)}")
        out.append(f"Cohen's d = {trunc(d,0)}")
        out.append("-"*60)

        self.stats_text.insert(tk.END, "\n".join(out) + "\n\n")
        self.stats_text.see(tk.END)


#######################################################################
#                       ANOVA FUNCTION
#######################################################################

    def run_anova(self):
        if self.df is None:
            messagebox.showwarning("Missing", "Load file first.")
            return

        df = self.df.copy()
        gsel = self.anova_group_combo.get()
        dist = self.anova_distance_combo.get()
        snc = self.anova_in_snc_var.get()

        df = df[df["group"] == gsel]
        df = df[df["subtype"] != "Anxa1"]
        if snc: df = df[df["in_snc"] == True]

        sel = self.anova_subtype_listbox.curselection()
        if sel:
            sts = [self.anova_subtype_listbox.get(i) for i in sel]
            df = df[df["subtype"].isin(sts)]

        if df.empty:
            messagebox.showwarning("Empty", "No data.")
            return

        groups = [g[dist].dropna().values for _, g in df.groupby("subtype")]
        names = [name for name,_ in df.groupby("subtype")]

        f, p = stats.f_oneway(*groups)

        allvals = df[dist].dropna()
        grand = allvals.mean()
        ss_between = sum(len(g) * (g.mean()-grand)**2 for g in groups)
        ss_total = ((allvals-grand)**2).sum()
        eta = ss_between/ss_total if ss_total>0 else np.nan

        out = []
        out.append(f"One-way ANOVA – Group {gsel}, Distance {dist}")
        out.append("Subtypes: " + ", ".join(names))
        out.append(f"F = {trunc(f,0)}, p = {trunc_p(p)}")
        out.append(f"Eta² = {trunc(eta,0)}")
        out.append("")

        # Tukey
        mc = MultiComparison(df[dist], df["subtype"])
        tuk = mc.tukeyhsd()

        out.append("Tukey HSD:")
        out.append(str(tuk.summary()))
        out.append("-"*60)

        self.stats_text.insert(tk.END, "\n".join(out) + "\n\n")
        self.stats_text.see(tk.END)


#######################################################################
#                       REPEATED MEASURES ANOVA
#######################################################################

    def run_rm_anova(self):
        if self.df is None:
            messagebox.showwarning("Missing", "Load file first.")
            return

        df = self.df.copy()
        gsel = self.rm_group_combo.get()
        subtype = self.rm_subtype_combo.get()
        snc = self.rm_in_snc_var.get()

        if gsel != "Both":
            df = df[df["group"] == gsel]

        df = df[df["subtype"] == subtype]
        df = df[df["subtype"] != "Anxa1"]
        if snc: df = df[df["in_snc"] == True]

        cols = [c for c in self.distance_cols if c in df.columns]
        if len(cols) < 2:
            messagebox.showerror("Missing", "Need at least 2 distance columns.")
            return

        df = df.dropna(subset=["idx"] + cols)

        long = df.melt(id_vars=["idx"], value_vars=cols,
                       var_name="method", value_name="value")

        try:
            model = AnovaRM(long, depvar="value", subject="idx", within=["method"])
            res = model.fit()
        except Exception as e:
            messagebox.showerror("Error", f"RM-ANOVA failed:\n{e}")
            return

        # Clean summary extraction
        aov_table = res.anova_table
        f = trunc(aov_table["F Value"][0], 0)
        p = trunc_p(aov_table["Pr > F"][0])

        out = []
        out.append(f"Repeated Measures ANOVA – Group {gsel}, Subtype {subtype}")
        out.append(str(res))
        out.append("")
        out.append("Clean summary:")
        out.append(f"F = {f}, p = {p}")
        out.append("-"*60)

        self.stats_text.insert(tk.END, "\n".join(out) + "\n\n")
        self.stats_text.see(tk.END)


#######################################################################
#                            MAIN EXECUTION
#######################################################################

if __name__ == "__main__":
    app = ImmunoGUI()
    app.mainloop()
