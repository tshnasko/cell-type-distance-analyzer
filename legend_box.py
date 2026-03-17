import numpy as np

def add_legend_box(
    dwg,
    tx, ty,
    xmin, 
    xmax, 
    ymin, 
    ymax,
    subtype_colors,
    add_snc_label=False,
    add_vsnc_label=False,
    add_ray_label=False,
    box_padding=0.4,
    row_h=0.8,
    font_size_mm=0.08,
    swatch_len=3.0,
    circle_r=0.25,
    box_opacity=0.85,
):
    """
    Add a legend box in data-units (mm) and convert via tx/ty.
    Legend shows:
      - SNc outline (line sample)
      - vSNc outline (line sample)
      - ray sample (thin line)
      - each subtype as colored circle + text
    """

    # --- assemble legend entries (label, kind, color) ---
    entries = []
    if add_snc_label:
        entries.append(("Snc",  "line", "black"))
    if add_vsnc_label:
        entries.append(("VSnc", "line", "lightgreen"))
    if add_ray_label:
        entries.append(("Ray",  "ray",  "#666"))

    # stable order for subtypes
    for st in sorted(subtype_colors.keys(), key=lambda x: str(x)):
        entries.append((str(st), "circle", subtype_colors[st]))

    """
    --- legend box placement (top-right) in data coords ---
    We'll put the box near (xmax, ymax). Because your ty() flips y,
    the "top" in screen space corresponds to larger y in data space.
    """


    # --- measure box size in data coords ---
    # Rough width estimate: swatch + gap + text length * factor.
    # SVG doesn't give easy text measuring here, so keep it simple.
    print("Debugging ", entries)
    max_label_len = max(len(lbl) for lbl, _, _ in entries)

    text_pad = 0.8          # matches where you place text
    right_pad = 0.8   
    text_w_est = 0.70 * font_size_mm * max_label_len 
    box_w = box_padding + swatch_len + text_pad + text_w_est + right_pad
    box_h = box_padding + row_h * len(entries) + box_padding


    x0 = xmin - 2*box_w - box_padding
    y0 = ymax + box_w - box_padding

    # top-right anchor -> convert to top-left in data coords:
    # We want the legend box to extend left/down from (x0, y0).
    # x_left = x0 - box_w
    x_left = x0
    y_top  = y0  # in data coords "top" for screen is still y_top=y0, we will convert with ty()

    # --- convert the rectangle corners to SVG space ---
    # Rectangle needs x,y in SVG coordinates (top-left). Since ty flips, the top-left y in SVG
    # corresponds to ty(y_top) and height should be measured in SVG coords. Easiest is to compute
    # y_bottom in data coords and map both.
    y_bottom = y_top - box_h  # move "down" in screen -> smaller y in data when flip_y=True

    x_svg_left = tx(x_left)
    y_svg_top  = ty(y_top)
    x_svg_right = tx(x_left + box_w)
    y_svg_bottom = ty(y_bottom)

    rect_w = x_svg_right - x_svg_left
    rect_h = y_svg_bottom - y_svg_top  # should be positive

    g = dwg.g(id="legend")

    # background box
    g.add(dwg.rect(
        insert=(x_svg_left, y_svg_top),
        size=(rect_w, rect_h),
        fill="white",
        fill_opacity=box_opacity,
        stroke="#222",
        stroke_width=0.2
    ))

    # draw rows
    # Start inside the box: (x_left + padding, y_top - padding)
    cur_x = x_left + box_padding
    cur_y = y_top - box_padding - 0.5 * row_h  # first row baseline-ish

    for (lbl, kind, col) in entries:
        y_row = cur_y
        x_swatch0 = cur_x
        x_swatch1 = cur_x + swatch_len

        if kind in ("line", "ray"):
            sw_w = 0.25 if kind == "line" else 0.15
            g.add(dwg.line(
                start=(tx(x_swatch0), ty(y_row)),
                end=(tx(x_swatch1), ty(y_row)),
                stroke=col,
                stroke_width=sw_w,
                stroke_opacity=0.9
            ))
        elif kind == "circle":
            g.add(dwg.circle(
                center=(tx(x_swatch0 + 0.5 * swatch_len), ty(y_row)),
                r=circle_r,
                fill=col,
                stroke="none"
            ))

        # label text
        g.add(dwg.text(
            lbl,
            insert=(tx(x_swatch1 + 0.8), ty(y_row) + 0.35),  # tiny nudge for baseline
            text_anchor="start",
            style=f"font-size:{font_size_mm}mm; font-family:Arial; fill:#111;"
        ))

        cur_y -= row_h

    dwg.add(g)