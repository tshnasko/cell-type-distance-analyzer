import svgwrite
import numpy as np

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
    tx, ty, W, H = _make_svg_transform(all_xy, margin=12, flip_y=True)

    dwg = svgwrite.Drawing(str(out_path), size=(f"{W}px", f"{H}px"),
                           viewBox=f"0 0 {W} {H}")

    # Groups/layers (these show up nicely in editors)
    g_snc   = dwg.g(id="SNc_outline")
    g_vsnc  = dwg.g(id="vSNc_outline")
    g_rays  = dwg.g(id="rays")
    g_cells = dwg.g(id="cells")

    VSNC_W = 0.02
    SNC_W = 0.02
    POINT_R = 0.04
    RAY_W   = 0.02
    RAY_OP  = 0.15


    # --- SNc polyline ---
    snc_pts = [(tx(x), ty(y)) for x, y in snc_du]
    g_snc.add(dwg.polyline(
        points=snc_pts,
        fill="none",
        stroke="black",
        stroke_width=SNC_W
    ))

    # --- vSNc polyline ---
    vsnc_pts = [(tx(x), ty(y)) for x, y in vsnc_full]
    g_vsnc.add(dwg.polyline(
        points=vsnc_pts,
        fill="none",
        stroke="lightgreen",
        stroke_width=VSNC_W
    ))

  
    # create subtype groups for better editing
    subtype_groups = {st: dwg.g(id=f"cells_{st}") for st in sorted(set(subtypes))}
    ray_groups     = {st: dwg.g(id=f"rays_{st}")  for st in sorted(set(subtypes))}

    for (p, q, st) in zip(pts_du, q_du, subtypes):
        col = subtype_colors[st]
        # PLOT RAY
        ray_groups[st].add(dwg.line(
            start=(tx(p[0]), ty(p[1])),
            end=(tx(q[0]), ty(q[1])),
            stroke=col,
            stroke_width=RAY_W,
            stroke_opacity=RAY_OP
        ))
        # PLOT POINT
        subtype_groups[st].add(dwg.circle(
            center=(tx(p[0]), ty(p[1])),
            r=POINT_R,              # tune to match your scatter size visually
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

    # Optional title as text (editable)
    # if title:
    #     dwg.add(dwg.text(
    #         title,
    #         insert=(10, 24),
    #         font_size="18px",
    #         font_family="Arial"
    #     ))

    dwg.save()