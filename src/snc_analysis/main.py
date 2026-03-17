import argparse, zipfile, pathlib, os
import numpy as np
from io_module.svg_io import load_svg
from geometry.geometry import mm_from_px, center_on_snc, compute_pca_best_fit, compute_pca_line_endpoints, \
                     signed_distance_to_pca, compute_loess_polyline, signed_distance_to_polyline, \
                     point_in_polygon, vsnc_from_snc
from visualization.plotting import Plotter, to_rgb
from visualization.tables import build_table_1, build_table_2
from PIL import Image, ImageDraw
import yaml
import csv
import matplotlib.pyplot as plt
import matplotlib as mpl
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
import matplotlib.font_manager as fm
from visualization.export_svg import save_vsnc_svg, save_pca_svg, save_loess_svg
from visualization.tables import build_table_2

def init_qc():
    return {
        "qc_subtypes": True,
        "qc_snc_exists": True,
        "qc_vsnc_exists": True,
        "qc_scale_fill": True,
        "qc_aspect": True,
        "qc_distance": True,
        "qc_nonwhite": True,
    }
qc = init_qc()

"""
    QC-1: both subtypes exist (+ and -)
"""
def _assert_has_required_layers(subtypes, snc_du, vsnc_full):
    

    if len(subtypes) < 2:
        qc["qc_subtypes"] = False
    
    if snc_du is None or len(snc_du) < 2:
        qc["qc_snc_exists"] = False

    if vsnc_full is None or len(vsnc_full) < 2:
        qc["qc_vsnc_exists"] = False


"""
 Set limits tightly around plotted geometry to avoid the 'tiny plot in huge canvas' issue
"""
def _tighten_limits_to_bbox(ax, XY, margin_frac=0.08):
   
    xmin, ymin = XY.min(axis=0)
    xmax, ymax = XY.max(axis=0)
    w = max(xmax - xmin, 1e-9)
    h = max(ymax - ymin, 1e-9)
    mx = w * margin_frac
    my = h * margin_frac
    ax.set_xlim(xmin - mx, xmax + mx)
    ax.set_ylim(ymin - my, ymax + my)

"""
    QC-3: geometry should occupy a reasonable fraction of canvas (fill ratio)
"""
def _assert_geometry_scale(ax, XY, min_fill_ratio=0.25):
    xmin, ymin = XY.min(axis=0)
    xmax, ymax = XY.max(axis=0)
    gw = max(xmax - xmin, 1e-9)
    gh = max(ymax - ymin, 1e-9)

    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    cw = max(x1 - x0, 1e-9)
    ch = max(y1 - y0, 1e-9)

    fill_ratio = max(gw / cw, gh / ch)
    if fill_ratio >= min_fill_ratio:
        qc['qc_scale_fill'] = True
    else:
        qc['qc_scale_fill'] = False

    assert fill_ratio >= min_fill_ratio, f"QC FAIL: bad scale (fill_ratio={fill_ratio:.3f} < {min_fill_ratio})"
    return fill_ratio

"""
    QC-4: bbox aspect ratio sanity
"""
def _assert_aspect_ratio(XY, lo=0.2, hi=5.0):
    xmin, ymin = XY.min(axis=0)
    xmax, ymax = XY.max(axis=0)
    gw = max(xmax - xmin, 1e-9)
    gh = max(ymax - ymin, 1e-9)
    aspect = gw / gh
    if  lo <= aspect <= hi:
        qc['qc_aspect'] = True
    else:
        qc['qc_aspect'] = False
    
    assert lo <= aspect <= hi, f"QC FAIL: weird aspect ratio (aspect={aspect:.2f}, bbox_w={gw:.3g}, bbox_h={gh:.3g})"
    return aspect

"""
    QC-5: biology-aware distance sanity (tune bounds if needed)
"""
def _assert_distance_sanity(dists_mm, lo=0.005, hi=10.0):
    if len(dists_mm) == 0:
        return
    med = float(np.median(dists_mm))
    if lo <= med <= hi:
        qc['qc_distance'] = True
    else:
        qc['qc_distance'] = False
    assert lo <= med <= hi, f"QC FAIL: median distance out of range (median={med:.4f} mm)"
    return med

"""
    QC-6: raster-level "not empty" check
"""
def _assert_nonwhite_png(png_path, white_thresh=245, min_nonwhite=0.01):
    im = Image.open(png_path).convert("RGB")
    arr = np.asarray(im)
    nonwhite = float(np.mean(np.any(arr < white_thresh, axis=-1)))
    if nonwhite >= min_nonwhite:
        qc['qc_nonwhite'] = True
    else:
        qc['qc_nonwhite'] = False
    assert nonwhite >= min_nonwhite, f"QC FAIL: image too empty (nonwhite={nonwhite:.4f})"
    return nonwhite

"""
    QC-7: legend contains required labels
"""
def _assert_legend_contains(ax, required_labels):
    leg = ax.get_legend()
    assert leg is not None, "QC FAIL: legend missing"
    labels = [t.get_text() for t in leg.get_texts()]
    for r in required_labels:
        assert r in labels, f"QC FAIL: legend missing label '{r}' (found={labels})"


"""
    Axes setup 
"""
def setup_ax(title, xlabel="x (mm)", ylabel="y (mm)", scalebar_mm=5.0, centroid = None):
    fig, ax = plt.subplots(figsize=(7, 8), dpi=200)
    # Make the Layout a Square
    ax.set_box_aspect(1)

    if centroid is not None:
        x_cent, y_cent = centroid
        ax.set_xlim(x_cent - 8, x_cent + 8)   # 14 mm span in x
        ax.set_ylim(y_cent - 8, y_cent + 8)   # 14 mm span in y

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)

    ax.set_title(title, pad=12)
    ax.grid(True, which="major", alpha=0.4)
    ax.minorticks_on()

    return fig, ax

def nearest_point_on_poly(p, poly):
    import numpy as np
    best = 1e18; q_best=None
    for j in range(len(poly)-1):
        a = poly[j]; b = poly[j+1]; ab = b - a
        ab2 = float(ab.dot(ab))
        if ab2<=0: qq=a
        else:
            t = np.clip(float((p-a).dot(ab)/ab2), 0.0, 1.0)
            qq = a + t*ab
        d2 = float(((p-qq)**2).sum())
        if d2 < best: 
            best = d2; 
            q_best = qq
    
    dist = float(np.sqrt(best))
    if q_best is None:
        return None, dist  
    sign = float(np.sign(p[1] - q_best[1]))
    return q_best, sign * dist

def process_one(svg_path: pathlib.Path, case_id: str, cfg: dict, out_root: pathlib.Path):
    """
        a) Loaded SVG data using some logic
        b) Convert neuron and SNc coordinates from px to mm using mm_from_px()

        pts_du : points-dorsal on SNc-centered coords (mm)
        snc_du : SNc-border-dorsal on SNc-centered coords (mm)

    """
    data = load_svg(svg_path)
    um_per_px = data["scale_um_per_px"]
    print(f"Scale: {um_per_px} um/px")

    pts_mm, snc_mm    = mm_from_px(data["neurons_px"], data["snc_border_px"], um_per_px)

    pts_du, snc_du, _ = center_on_snc(pts_mm, snc_mm, do_center = False)

    combined = np.vstack([pts_du, snc_du])
    centroid = combined.mean(axis=0)

    vsnc_full, vsnc_segs = vsnc_from_snc(snc_du)
    subtypes = sorted(set([n["Subtype"] for n in data["neurons_px"]]))

    _assert_has_required_layers(subtypes, snc_du, vsnc_full)


    def color_from_name(name):
        return cfg.get(name + "_color", "#ff00ff")
    subtype_colors = {st: color_from_name(st) for st in subtypes}

    outdir = out_root/case_id
    outdir.mkdir(parents=True, exist_ok=True)

    q_list = []
    for i,n in enumerate(data["neurons_px"]):
        p = pts_du[i]       
        q, dist = nearest_point_on_poly(p, vsnc_full)
        q_list.append(q)
        subtypes.append(n["Subtype"]) 
    q_du = np.asarray(q_list)

    save_vsnc_svg(
            out_path=outdir/"QC_vSNc.svg",
            snc_du=snc_du,
            vsnc_full=vsnc_full,
            pts_du=pts_du,
            q_du=q_du,
            subtypes=subtypes,
            subtype_colors=subtype_colors,
            title=f"{case_id}_{data['group']}"
    )   

    save_pca_svg(
            out_path=outdir / "QC_vSNc_pca.svg",
            snc_du=snc_du,
            pts_du=pts_du,
            subtypes=subtypes,
            subtype_colors=subtype_colors,
            title=f"{case_id}_{data['group']}"
        )       

    save_loess_svg(
        out_path=outdir / "QC_vSNC_LOESS.svg",
        snc_du=snc_du,
        pts_du=pts_du,
        neurons_px=data["neurons_px"],
        subtype_colors=subtype_colors,
        title=f"{case_id}_{data['group']}_LOESS",
        loess_span=cfg.get("loess_span", 0.3)
    )           

    """
        Plotting vSNc
    """
    def plot_vsnc(case_id, data, pts_du, snc_du, vsnc_full, vsnc_segs, subtype_colors, outdir):

        fig, ax = setup_ax(f"{case_id} - {data['group']}", centroid = centroid)
        dists_mm = []
        subtypes = []
        q_list = []

        # SNc and vSNc outlines
        ax.plot(snc_du[:,0], snc_du[:,1], color="black", lw=2.0, label="SNc")
        ax.plot(vsnc_full[:,0], vsnc_full[:,1], color="lightgreen", lw=2.0, label="vSNc")

        for i,n in enumerate(data["neurons_px"]):
            p = pts_du[i]       
            q, dist = nearest_point_on_poly(p, vsnc_full)
            q_list.append(q)
            subtypes.append(n["Subtype"])
            dists_mm.append(dist)
            col = subtype_colors[n["Subtype"]]       
            ax.plot([p[0], q[0]], [p[1], q[1]], color=col, lw=0.8, alpha=0.6)
            ax.scatter(p[0], p[1], color=col, s=12, edgecolors="none")          

                
        handles = [
                plt.Line2D([], [], color="lightgreen", lw=2, label="vSNc"),
                plt.Line2D([], [], color="black", lw=2, label="SNc")]
        for st, col in subtype_colors.items():
            handles.append(plt.Line2D([], [], marker="o", color="w", markerfacecolor=col, markersize=6, label=st))
        ax.legend(handles=handles, loc="upper left", framealpha=0.9)

        # ---- QC while plotting ----
        all_geom = np.vstack([snc_du, vsnc_full, pts_du])

        _tighten_limits_to_bbox(ax, all_geom, margin_frac=0.08)

        # QC-3: fill ratio after tightening (should pass unless geometry itself is broken)
        fill_ratio = _assert_geometry_scale(ax, all_geom, min_fill_ratio=0.25)

        # QC-4: bbox aspect ratio sanity
        aspect = _assert_aspect_ratio(all_geom, lo=0.2, hi=5.0)

        # QC-5: median distance sanity (tune bounds for your tissue/units)
        med_dist = _assert_distance_sanity(dists_mm, lo=0.001, hi=20.0)

        # QC-7: legend must include these labels
        _assert_legend_contains(ax, ["vSNc", "SNc"] + subtypes)

        fig.tight_layout()
        fig.savefig(outdir/"QC_vSNc.png", dpi=200)
        plt.close(fig)


    plot_vsnc(case_id, data, pts_du, snc_du, vsnc_full, vsnc_segs, subtype_colors, outdir)


    """
        Plotting PCA 
        PCA stands for Principal Component Analysis
    """
    def plot_pca(case_id, data, pts_du, snc_du, subtype_colors, outdir):
        fig, ax = setup_ax(f"{case_id} - PCA", centroid = centroid)

        ax.plot(snc_du[:,0], snc_du[:,1], color="black", lw=2, label="SNc")

        if pts_du.shape[0] >= 2:
            mu, pc1 = compute_pca_best_fit(pts_du)
            p1, p2 = compute_pca_line_endpoints(mu, pc1, length=10)
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color="blue", lw=2, label="PCA best-fit")
            for i,n in enumerate(data["neurons_px"]):
                p = pts_du[i]; t = float((p-mu).dot(pc1)); q = mu + t*pc1
                col = subtype_colors[n["Subtype"]]
                ax.plot([p[0], q[0]], [p[1], q[1]], color=col, lw=0.8, alpha=0.6)
                ax.scatter(p[0], p[1], color=col, s=12, edgecolors="none")

        ##### legend
        handles = [plt.Line2D([], [], color="black", lw=2, label="SNc")]
        for st, col in subtype_colors.items():
            handles.append(plt.Line2D([], [], marker="o", color="w", markerfacecolor=col, markersize=6, label=st))
        ax.legend(handles=handles, loc="upper left", framealpha=0.9)

        fig.tight_layout()
        fig.savefig(outdir/"QC_PCA.png", dpi=200)
        plt.close(fig)
        
   
    plot_pca(case_id, data, pts_du, snc_du, subtype_colors, outdir)
 


    """ Plotting Loess
        LOESS stands for Locally Estimated Scatterplot Smoothing

        LOESS Span : Fraction of points used to fit each local regression, default = 0.3

    """
    def plot_loess(case_id, data, pts_du, snc_du, subtype_colors, cfg, outdir):
        fig, ax = setup_ax(f"{case_id} - LOESS", centroid = centroid)

        ax.plot(snc_du[:,0], snc_du[:,1], color="black", lw=2, label="SNc")

        if pts_du.shape[0] >= 2:
            loess_poly = compute_loess_polyline(pts_du, frac=float(cfg.get("loess_span",0.3)))
            ax.plot(loess_poly[:,0], loess_poly[:,1], color="green", lw=2, label="LOESS (f=0.3)")
            for i,n in enumerate(data["neurons_px"]):
                p = pts_du[i]
                q, dist = nearest_point_on_poly(p, loess_poly)
                col = subtype_colors[n["Subtype"]]
                ax.plot([p[0], q[0]], [p[1], q[1]], color=col, lw=0.8, alpha=0.6)
                ax.scatter(p[0], p[1], color=col, s=12, edgecolors="none")

        ##### legend
        handles = [plt.Line2D([], [], color="black", lw=2, label="SNc")]
        for st, col in subtype_colors.items():
            handles.append(plt.Line2D([], [], marker="o", color="w", markerfacecolor=col, markersize=6, label=st))
        ax.legend(handles=handles, loc="upper left", framealpha=0.9)

        fig.tight_layout()
        fig.savefig(outdir/"QC_LOESS.png", dpi=200)
        plt.close(fig)

    plot_loess(case_id, data, pts_du, snc_du, subtype_colors, cfg, outdir)


    """
        Construct Tables
    """
    if pts_du.shape[0] >= 1:

        if pts_du.shape[0] >= 2:
            mu, pc1 = compute_pca_best_fit(pts_du)
            pca_signed_mm, _ = signed_distance_to_pca(pts_du, mu, pc1)
            loess_poly = compute_loess_polyline(pts_du, frac=float(cfg.get("loess_span",0.3)))
            loess_signed_mm = signed_distance_to_polyline(pts_du, loess_poly)
        else:
            pca_signed_mm = np.zeros((pts_du.shape[0],), float)
            loess_signed_mm = np.zeros((pts_du.shape[0],), float)

        vsnc_um = np.zeros((pts_du.shape[0],), int)
        for i in range(pts_du.shape[0]):
            q,dist = nearest_point_on_poly(pts_du[i], vsnc_full)
            vsnc_um[i] = int(round(dist*1000.0))
        inside = point_in_polygon(pts_du, snc_du)
        t1 = build_table_1(case_id, data['group'], data["neurons_px"], pts_du, pca_signed_mm, loess_signed_mm, vsnc_um, inside)
    else:
        import pandas as pd
        t1 = pd.DataFrame(columns=["CaseID","group", "idx","subtype","x_um","y_um","PCA_um","Loess_um","vSNc_um","in_snc"])
    (outdir/f"Table_1_{case_id}.csv").write_text(t1.to_csv(index=False))


    
    t2_all = build_table_2(case_id, data['group'], t1, in_only=False)
    t2_in  = build_table_2(case_id, data['group'], t1, in_only=True)
    (outdir/f"Table_2_all_{case_id}.csv").write_text(t2_all.to_csv(index=False))
    (outdir/f"Table_2_inSNc_{case_id}.csv").write_text(t2_in.to_csv(index=False))

    qc["qc_all_pass"] = all(qc.values())

    qc_csv = outdir / "qc_flags.csv"
    with open(qc_csv, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["case_id"] + list(qc.keys())
        )
        writer.writeheader()
        writer.writerow({"case_id": case_id, **qc})

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--svg", type=str, default=None, help="Path to layered SVG")
    ap.add_argument("--svg-zip", type=str, default=None, help="Zip containing a layered SVG")
    ap.add_argument("--case-id", type=str, required=True, help="Case ID")
    ap.add_argument("--config", type=str, default=None, help="Path to config.yaml (optional)")
    args = ap.parse_args()

    cfg_path = pathlib.Path(args.config) if args.config else pathlib.Path(__file__).with_name("config.yaml")
    with open(cfg_path, "r") as f:
        cfg = yaml.safe_load(f)

    svg_path = None
    if args.svg:
        svg_path = pathlib.Path(args.svg)
    elif args.svg_zip:
        tmpdir = pathlib.Path("/mnt/data/_v3_1_tmp")/args.case_id
        tmpdir.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(args.svg_zip, 'r') as z:
            z.extractall(tmpdir)
        svgs = list(tmpdir.rglob("*.svg"))
        if not svgs:
            raise SystemExit("No .svg found in zip")
        svg_path = svgs[0]
    else:
        raise SystemExit("Provide --svg or --svg-zip")

    out_root = pathlib.Path("./outputs/data/processed_v3_1/immuno_analysis")
    
    process_one(svg_path, args.case_id, cfg, out_root)

if __name__ == "__main__":
    main()
