import svgwrite
import numpy as np
import math
from .legend_box import add_legend_box
from geometry.geometry import mm_from_px, center_on_snc, compute_pca_best_fit, compute_pca_line_endpoints, \
                     signed_distance_to_pca, compute_loess_polyline, signed_distance_to_polyline, \
                     point_in_polygon, vsnc_from_snc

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
        if d2 < best: best = d2; q_best = qq
    return q_best, np.sqrt(best)

def _make_svg_transform(all_xy, margin=10, flip_y=True):
    """
    Returns transform functions x->x_svg, y->y_svg and canvas size.
    flip_y=True keeps the same orientation as matplotlib (y up).
    """
    minx, miny = np.min(all_xy[:,0]), np.min(all_xy[:,1])
    maxx, maxy = np.max(all_xy[:,0]), np.max(all_xy[:,1])

    w = (maxx - minx) + 2 * margin
    h = (maxy - miny) + 2 * margin

    def tx(x): return (x - minx) + margin
    if flip_y:
        def ty(y): return (maxy - y) + margin
    else:
        def ty(y): return (y - miny) + margin

    return tx, ty, w, h

def add_mm_axes(dwg, tx, ty, xmin, xmax, ymin, ymax,
                tick_step=1.0, axis_w=0.12, tick_w=0.10,
                tick_len=0.8, font_size_mm=0.1):
    """
    Draws axes and ticks in mm data units.
    tick_len and font_size_mm are also in mm because SVG is in mm.
    """

    g_axes = dwg.g(id="axes", stroke="#222", fill="none", stroke_width=axis_w)
    g_ticks = dwg.g(id="ticks", stroke="#222", fill="none", stroke_width=tick_w)
    g_text  = dwg.g(id="tick_labels", fill="#222")

    """Place axes at x=0/y=0 if inside bounds, else at min edges
    """
    x_axis_y = 0.0 if (ymin <= 5.0 <= ymax) else ymin - 1
    y_axis_x = 0.0 if (xmin <= 5.0 <= xmax) else xmin - 1


    """ Axis lines
    """
    g_axes.add(dwg.line((tx(xmin), ty(x_axis_y)), (tx(xmax), ty(x_axis_y))))
    g_axes.add(dwg.line((tx(y_axis_x), ty(ymin)), (tx(y_axis_x), ty(ymax))))

    """ Tick ranges (aligned to step)
    """
    xs = math.floor(xmin / tick_step) * tick_step
    xe = math.ceil(xmax / tick_step) * tick_step
    ys = math.floor(ymin / tick_step) * tick_step
    ye = math.ceil(ymax / tick_step) * tick_step

    """ X ticks """
    x = xs
    while x <= xe + 1e-9:
        if xmin - 1e-9 <= x <= xmax + 1e-9:
            X = tx(x); Y = ty(x_axis_y)
            g_ticks.add(dwg.line((X, Y), (X, Y + tick_len)))
            g_text.add(dwg.text(f"{x:g}",
                                insert=(X, Y + tick_len + 0.4),
                                text_anchor="middle",
                                style=f"font-size:{font_size_mm}mm; font-family:Arial;"))
        x += tick_step

    """ Y ticks """
    y = ys
    while y <= ye + 1e-9:
        if ymin - 1e-9 <= y <= ymax + 1e-9:
            X = tx(y_axis_x); Y = ty(y)
            g_ticks.add(dwg.line((X, Y), (X - tick_len, Y)))
            g_text.add(dwg.text(f"{y:g}",
                                insert=(X - tick_len - 0.4, Y),
                                text_anchor="end",
                                style=f"font-size:{font_size_mm}mm; font-family:Arial;"))
        y += tick_step

    """ Axis labels """
    g_text.add(dwg.text("x (mm)", insert=(tx(xmax), ty(x_axis_y) + 2 * font_size_mm),
                        text_anchor="end",
                        style=f"font-size:{font_size_mm}mm; font-family:Arial;"))
    g_text.add(dwg.text("y (mm)", insert=(tx(y_axis_x) + 2 * font_size_mm, ty(ymax)),
                        text_anchor="start",
                        style=f"font-size:{font_size_mm}mm; font-family:Arial;"))

    dwg.add(g_axes); dwg.add(g_ticks); dwg.add(g_text)


def save_vsnc_svg(
    out_path,
    snc_du, vsnc_full,
    pts_du, q_du,
    subtypes,     
    subtype_colors,
    title=None
):
    """
    Save an SVG of the SNc/vSNc outlines, rays, and points.
    """
    all_xy = np.vstack([snc_du, vsnc_full, pts_du, q_du])
    minx, miny = np.min(all_xy[:,0]), np.min(all_xy[:,1])
    maxx, maxy = np.max(all_xy[:,0]), np.max(all_xy[:,1])

    tx, ty, W, H = _make_svg_transform(all_xy, margin=12, flip_y=True)

    dwg = svgwrite.Drawing(str(out_path), size=(f"{W}px", f"{H}px"),
                           viewBox=f"0 0 {W} {H}")

    add_mm_axes(
        dwg, tx, ty,
        xmin=minx, xmax=maxx,
        ymin=miny, ymax=maxy,
        tick_step=1.0
    ) 
    
    add_legend_box(
        dwg, tx, ty,
        xmin=minx, xmax=maxx,
        ymin=miny, ymax=maxy,
        subtype_colors=subtype_colors,
        add_snc_label=True,
        add_vsnc_label=True,
        add_ray_label=True
    )

    g_snc   = dwg.g(id="SNc_outline")
    g_vsnc  = dwg.g(id="vSNc_outline")
    g_rays  = dwg.g(id="rays")
    g_cells = dwg.g(id="cells")

    VSNC_W = 0.02
    SNC_W = 0.02
    POINT_R = 0.04
    RAY_W   = 0.02
    RAY_OP  = 0.15


    """ --- SNc polyline --- """
    snc_pts = [(tx(x), ty(y)) for x, y in snc_du]
    g_snc.add(dwg.polyline(
        points=snc_pts,
        fill="none",
        stroke="black",
        stroke_width=SNC_W
    ))

    """ --- vSNc polyline --- """
    vsnc_pts = [(tx(x), ty(y)) for x, y in vsnc_full]
    g_vsnc.add(dwg.polyline(
        points=vsnc_pts,
        fill="none",
        stroke="lightgreen",
        stroke_width=VSNC_W
    ))

    """ --- RAYS and POINTS --- """
    subtype_groups = {st: dwg.g(id=f"cells_{st}") for st in sorted(set(subtypes))}
    ray_groups     = {st: dwg.g(id=f"rays_{st}")  for st in sorted(set(subtypes))}

    for (p, q, st) in zip(pts_du, q_du, subtypes):
        col = subtype_colors[st]
        """ ----- PLOT RAY ----- """
        ray_groups[st].add(dwg.line(
            start=(tx(p[0]), ty(p[1])),
            end=(tx(q[0]), ty(q[1])),
            stroke=col,
            stroke_width=RAY_W,
            stroke_opacity=RAY_OP
        ))
        """ ----- PLOT POINT ----- """
        subtype_groups[st].add(dwg.circle(
            center=(tx(p[0]), ty(p[1])),
            r=POINT_R,
            fill=col,
            stroke="none"
        ))

    for st in sorted(set(subtypes)):
        g_rays.add(ray_groups[st])
        g_cells.add(subtype_groups[st])

    dwg.add(g_snc)
    dwg.add(g_vsnc)
    dwg.add(g_rays)
    dwg.add(g_cells)

    if title:
        dwg.add(dwg.text(
            title,
            insert=(W / 2, 2.5),   # smaller y = closer to top (try 2–6)
            text_anchor="middle",
            style="font-size:1px; font-family:Arial; fill:#111;"
        ))

    dwg.save()

def save_pca_svg(
    out_path,
    pts_du,              # (N,2) points in mm
    snc_du,              # (M,2) outline in mm
    subtypes,            # list/array length N, subtype per point
    subtype_colors,      # dict subtype -> color string
    pca_length=10.0,     # same as your plot
    tick_step=1.0,
    title=None,
):
    """
    Save PCA QC plot as SVG (similar to matplotlib plot_pca).
    """

    # ---- bounds / transform ----
    all_xy = np.vstack([snc_du, pts_du]) if pts_du.size else snc_du
    minx, miny = np.min(all_xy[:, 0]), np.min(all_xy[:, 1])
    maxx, maxy = np.max(all_xy[:, 0]), np.max(all_xy[:, 1])

    tx, ty, W, H = _make_svg_transform(all_xy, margin=12, flip_y=True)

    dwg = svgwrite.Drawing(str(out_path), size=(f"{W}px", f"{H}px"),
                           viewBox=f"0 0 {W} {H}")

    # ---- axes ----
    add_mm_axes(dwg, tx, ty, xmin=minx, xmax=maxx, ymin=miny, ymax=maxy, tick_step=tick_step)

    # ---- legend (same signature you used) ----
    # You might want a PCA line entry too; simplest is to add it inside add_legend_box
    # or just include it as text in the title. For now: keep SNc + subtypes.
    add_legend_box(
        dwg, tx, ty,
        xmin=minx, xmax=maxx,
        ymin=miny, ymax=maxy,
        subtype_colors=subtype_colors,
        add_snc_label=True,
    )

    # ---- groups ----
    g_snc  = dwg.g(id="SNc_outline")
    g_pca  = dwg.g(id="PCA_best_fit")
    g_proj = dwg.g(id="PCA_projections")
    g_pts  = dwg.g(id="cells")

    # ---- styling ----
    SNC_W = 0.10         # thicker than your anatomy svg, like matplotlib lw=2
    PCA_W = 0.10
    PROJ_W = 0.05
    PROJ_OP = 0.6
    POINT_R = 0.12       # circle radius in your data-mm-ish coordinate system

    # ---- SNc outline ----
    snc_pts = [(tx(x), ty(y)) for x, y in snc_du]
    g_snc.add(dwg.polyline(points=snc_pts, fill="none", stroke="black", stroke_width=SNC_W))

    # ---- PCA + projections + points ----
    if pts_du.shape[0] >= 2:
        mu, pc1 = compute_pca_best_fit(pts_du)
        p1, p2 = compute_pca_line_endpoints(mu, pc1, length=pca_length)

        # PCA best-fit line (blue)
        g_pca.add(dwg.line(
            start=(tx(p1[0]), ty(p1[1])),
            end=(tx(p2[0]), ty(p2[1])),
            stroke="blue",
            stroke_width=PCA_W
        ))

        # projection lines + points colored by subtype
        # subtypes can be list[str] or numpy array; just index into it
        for p, st in zip(pts_du, subtypes):
            col = subtype_colors[st]

            # projection q = mu + t * pc1 where t = (p-mu)·pc1
            t = float((p - mu).dot(pc1))
            q = mu + t * pc1

            # projection segment
            g_proj.add(dwg.line(
                start=(tx(p[0]), ty(p[1])),
                end=(tx(q[0]), ty(q[1])),
                stroke=col,
                stroke_width=PROJ_W,
                stroke_opacity=PROJ_OP
            ))

            # point
            g_pts.add(dwg.circle(
                center=(tx(p[0]), ty(p[1])),
                r=POINT_R,
                fill=col,
                stroke="none"
            ))

    if title:
        dwg.add(dwg.text(
            title,
            insert=(W / 2, 2.5),   # smaller y = closer to top (try 2–6)
            text_anchor="middle",
            style="font-size:1px; font-family:Arial; fill:#111;"
        ))

    dwg.add(g_snc)
    dwg.add(g_pca)
    dwg.add(g_proj)
    dwg.add(g_pts)
    dwg.save()


def save_loess_svg(
    out_path,
    snc_du,
    pts_du,
    neurons_px,
    subtype_colors,
    loess_span=0.3,
    tick_step=1.0,
    title=None,
):
    """
    Save LOESS QC plot as SVG (structured like save_vsnc_svg/save_pca_svg).
    - SNc outline
    - LOESS polyline
    - rays from points to nearest point on LOESS
    - points colored by subtype
    """

    if pts_du is None or pts_du.shape[0] < 2:
        return

    # ---- compute LOESS curve ----
    loess_poly = compute_loess_polyline(pts_du, frac=float(loess_span))

    # ---- bounds / transform (match other exporters) ----
    all_xy = np.vstack([snc_du, pts_du, loess_poly])
    minx, miny = np.min(all_xy[:, 0]), np.min(all_xy[:, 1])
    maxx, maxy = np.max(all_xy[:, 0]), np.max(all_xy[:, 1])

    tx, ty, W, H = _make_svg_transform(all_xy, margin=12, flip_y=True)

    dwg = svgwrite.Drawing(
        str(out_path),
        size=(f"{W}px", f"{H}px"),
        viewBox=f"0 0 {W} {H}"
    )

    # ---- axes + legend (consistent placement logic) ----
    add_mm_axes(dwg, tx, ty, xmin=minx, xmax=maxx, ymin=miny, ymax=maxy, tick_step=tick_step)

    # Legend: add SNc + subtypes. If your legend_box supports ray label toggles, enable it too.
    add_legend_box(
        dwg, tx, ty,
        xmin=minx, xmax=maxx,
        ymin=miny, ymax=maxy,
        subtype_colors=subtype_colors,
        add_snc_label=True,

    )

    # ---- groups (match style of other svg exports) ----
    g_snc   = dwg.g(id="SNc_outline")
    g_loess = dwg.g(id="LOESS_curve")
    g_rays  = dwg.g(id="rays")
    g_cells = dwg.g(id="cells")
    
    SNC_W   = 0.02
    LOESS_W = 0.02
    RAY_W   = 0.02
    RAY_OP  = 0.15
    POINT_R = 0.04   

    # ---- SNc outline ----
    g_snc.add(dwg.polyline(
        points=[(tx(x), ty(y)) for x, y in snc_du],
        fill="none",
        stroke="black",
        stroke_width=SNC_W
    ))

    # ---- LOESS polyline ----
    g_loess.add(dwg.polyline(
        points=[(tx(x), ty(y)) for x, y in loess_poly],
        fill="none",
        stroke="green",
        stroke_width=LOESS_W
    ))

    # ---- rays + points grouped by subtype (like save_vsnc_svg) ----
    subtypes = [n["Subtype"] for n in neurons_px]
    uniq_subtypes = sorted(set(subtypes), key=lambda x: str(x))

    subtype_groups = {st: dwg.g(id=f"cells_{st}") for st in uniq_subtypes}
    ray_groups     = {st: dwg.g(id=f"rays_{st}")  for st in uniq_subtypes}

    for p, n in zip(pts_du, neurons_px):
        st = n["Subtype"]
        col = subtype_colors[st]

        q, _ = nearest_point_on_poly(p, loess_poly)

        # ray: p -> q
        ray_groups[st].add(dwg.line(
            start=(tx(p[0]), ty(p[1])),
            end=(tx(q[0]), ty(q[1])),
            stroke=col,
            stroke_width=RAY_W,
            stroke_opacity=RAY_OP
        ))

        # point at p
        subtype_groups[st].add(dwg.circle(
            center=(tx(p[0]), ty(p[1])),
            r=POINT_R,
            fill=col,
            stroke="none"
        ))

    for st in uniq_subtypes:
        g_rays.add(ray_groups[st])
        g_cells.add(subtype_groups[st])

    dwg.add(g_snc)
    dwg.add(g_loess)
    dwg.add(g_rays)
    dwg.add(g_cells)

    # ---- title (optional; use W, not width_px) ----
    if title:
        dwg.add(dwg.text(
            title,
            insert=(W / 2, 2.5),   # smaller y = closer to top (try 2–6)
            text_anchor="middle",
            style="font-size:1px; font-family:Arial; fill:#111;"
        ))

    dwg.save()