import re
import math
import xml.etree.ElementTree as ET

import numpy as np
from svgpathtools import parse_path

SVG_NS = "http://www.w3.org/2000/svg"
INK_NS = "http://www.inkscape.org/namespaces/inkscape"
NS = {"svg": SVG_NS}


def _get_label(elem):
    for k in (f"{{{INK_NS}}}label", "label", "id"):
        if k in elem.attrib:
            return (elem.attrib[k] or "").strip()
    return ""


def _build_parent_map(root):
    return {c: p for p in root.iter() for c in p}


def _parse_transform(tval: str):
    M = np.eye(3)
    if not tval:
        return M

    for cmd, args in re.findall(r"([a-zA-Z]+)\s*\(([^)]*)\)", tval):
        vals = [float(v) for v in re.split(r"[,\s]+", args.strip()) if v.strip()]
        c = cmd.lower()

        if c == "translate":
            tx = vals[0] if len(vals) >= 1 else 0.0
            ty = vals[1] if len(vals) >= 2 else 0.0
            T = np.array([[1, 0, tx], [0, 1, ty], [0, 0, 1]], float)
            M = M @ T

        elif c == "scale":
            sx = vals[0] if len(vals) >= 1 else 1.0
            sy = vals[1] if len(vals) >= 2 else sx
            S = np.array([[sx, 0, 0], [0, sy, 0], [0, 0, 1]], float)
            M = M @ S

        elif c == "rotate":
            ang = math.radians(vals[0] if len(vals) >= 1 else 0.0)
            cos_a, sin_a = math.cos(ang), math.sin(ang)
            R = np.array([[cos_a, -sin_a, 0], [sin_a, cos_a, 0], [0, 0, 1]], float)

            if len(vals) >= 3:
                cx, cy = vals[1], vals[2]
                T1 = np.array([[1, 0, -cx], [0, 1, -cy], [0, 0, 1]], float)
                T2 = np.array([[1, 0, cx], [0, 1, cy], [0, 0, 1]], float)
                M = M @ T2 @ R @ T1
            else:
                M = M @ R

        elif c == "matrix" and len(vals) == 6:
            a, b, c_, d, e, f = vals
            A = np.array([[a, c_, e], [b, d, f], [0, 0, 1]], float)
            M = M @ A

    return M


def _apply_M(M, x, y):
    v = np.array([x, y, 1.0], float)
    r = M @ v
    return float(r[0]), float(r[1])


def _float_first(attr_val, default=None):
    if attr_val is None:
        return default
    tok = [t for t in re.split(r"[,\s]+", attr_val.strip()) if t]
    if not tok:
        return default
    try:
        return float(tok[0])
    except Exception:
        return default


def _parse_points_attr(points_str):
    nums = [float(x) for x in points_str.replace(",", " ").split() if x.strip()]
    return [(nums[i], nums[i + 1]) for i in range(0, len(nums) - 1, 2)]


def _parse_path_nums_centroid(d: str):
    nums = [float(v) for v in re.findall(r"[-+]?[0-9]*\.?[0-9]+", d)]
    if len(nums) < 4:
        return None

    xs = nums[0::2]
    ys = nums[1::2]
    n = min(len(xs), len(ys))
    if n == 0:
        return None

    xs = xs[:n]
    ys = ys[:n]
    return (sum(xs) / n, sum(ys) / n, n)


def find_scale_um_per_px(root):
    parent_map = _build_parent_map(root)
    best = 0.0

    for g in root.findall(".//svg:g", NS):
        if not _get_label(g).lower().startswith("scale"):
            continue

        M = np.eye(3)
        cur = g
        chain = []
        while cur is not None:
            chain.append(cur)
            cur = parent_map.get(cur)

        for node in reversed(chain):
            if "transform" in node.attrib:
                M = M @ _parse_transform(node.attrib["transform"])

        for tag in ("line", "polyline", "path"):
            for el in g.findall(f".//svg:{tag}", NS):
                if tag == "line":
                    x1 = _float_first(el.attrib.get("x1"), 0)
                    y1 = _float_first(el.attrib.get("y1"), 0)
                    x2 = _float_first(el.attrib.get("x2"), 0)
                    y2 = _float_first(el.attrib.get("y2"), 0)
                    x1, y1 = _apply_M(M, x1, y1)
                    x2, y2 = _apply_M(M, x2, y2)
                    best = max(best, math.hypot(x2 - x1, y2 - y1))

                elif tag == "polyline":
                    pts = _parse_points_attr(el.attrib.get("points", ""))
                    for i in range(len(pts) - 1):
                        x1, y1 = _apply_M(M, *pts[i])
                        x2, y2 = _apply_M(M, *pts[i + 1])
                        best = max(best, math.hypot(x2 - x1, y2 - y1))

                else:
                    d = el.attrib.get("d")
                    if not d:
                        raise RuntimeError("Scale layer path has no 'd' attribute")
                    path = parse_path(d)
                    length = path.length(error=1e-3)
                    best = max(best, length)

    if best <= 0:
        raise RuntimeError("Scale layer not found")

    return 2000.0 / best


def get_group_text(root):
    for g in root.findall(".//svg:g", NS):
        label = _get_label(g)
        if label and label.lower().startswith("group"):
            texts = g.findall(".//svg:text", NS)
            if texts and texts[0].text and texts[0].text.strip():
                text = texts[0].text.strip()
            else:
                text = label[5:].strip(" :_-")
            if text:
                return text

    raise ValueError("GROUP LABEL VALUE NOT FOUND")


def defining_points_from_path(d):
    p = parse_path(d)
    pts = []

    for seg in p:
        pts.append((seg.start.real, seg.start.imag))
        pts.append((seg.end.real, seg.end.imag))

    out = []
    last = None
    for xy in pts:
        if xy != last:
            out.append(xy)
        last = xy
    return out


def get_snc_points_px(root):
    parent_map = _build_parent_map(root)

    for g in root.findall(".//svg:g", NS):
        if _get_label(g).lower().startswith("snc"):
            M = np.eye(3)
            cur = g
            chain = []

            while cur is not None:
                chain.append(cur)
                cur = parent_map.get(cur)

            for node in reversed(chain):
                if "transform" in node.attrib:
                    M = M @ _parse_transform(node.attrib["transform"])

            poly = g.find(".//svg:polyline", NS)
            if poly is not None and poly.attrib.get("points"):
                pts = _parse_points_attr(poly.attrib["points"])
                return [_apply_M(M, *p) for p in pts]

            polygon = g.find(".//svg:polygon", NS)
            if polygon is not None and polygon.attrib.get("points"):
                pts = _parse_points_attr(polygon.attrib["points"])
                return [_apply_M(M, *p) for p in pts]

            path = g.find(".//svg:path", NS)
            if path is not None and path.attrib.get("d"):
                pts = defining_points_from_path(path.attrib["d"])
                return [_apply_M(M, *p) for p in pts]

    for path in root.findall(".//svg:path", NS):
        pid = path.attrib.get("id", "").lower()
        if pid.startswith("snc"):
            M = np.eye(3)
            cur = path
            chain = []

            while cur is not None:
                chain.append(cur)
                cur = parent_map.get(cur)

            for node in reversed(chain):
                if "transform" in node.attrib:
                    M = M @ _parse_transform(node.attrib["transform"])

            d = path.attrib.get("d")
            if d:
                pts = defining_points_from_path(d)
                return [_apply_M(M, *p) for p in pts]

    raise RuntimeError("SNc border not found")


def _collect_transform_chain(elem, parent_map):
    M = np.eye(3)
    cur = elem
    chain = []

    while cur is not None:
        chain.append(cur)
        cur = parent_map.get(cur)

    for node in reversed(chain):
        if "transform" in node.attrib:
            M = M @ _parse_transform(node.attrib["transform"])

    return M


def get_neurons_px(root):
    """
    Return list of dicts: {'Subtype','x','y'}
    Supports:
      - circle
      - ellipse
      - use
      - image
      - text / tspan
      - path centroid fallback
    from any group whose label/id starts with 'type'
    """
    parent_map = _build_parent_map(root)
    rows = []

    for g in root.findall(".//svg:g", NS):
        lbl = _get_label(g).strip()
        if not lbl.lower().startswith("type"):
            continue

        subtype = lbl[4:].strip(" :_-") or "unknown"
        M_group = _collect_transform_chain(g, parent_map)

        def add_point(x, y, M_local=None):
            if M_local is None:
                M_local = M_group
            x, y = _apply_M(M_local, x, y)
            rows.append({"Subtype": subtype, "x": float(x), "y": float(y)})

        for elem in g.iter():
            tag = elem.tag.rsplit("}", 1)[-1]

            match tag:
                case "g":
                    pass

                case "circle":
                    cx = _float_first(elem.attrib.get("cx"), 0.0)
                    cy = _float_first(elem.attrib.get("cy"), 0.0)
                    add_point(cx, cy)

                case "ellipse":
                    cx = _float_first(elem.attrib.get("cx"), 0.0)
                    cy = _float_first(elem.attrib.get("cy"), 0.0)
                    add_point(cx, cy)

                case "image":
                    ix = _float_first(elem.attrib.get("x"), 0.0)
                    iy = _float_first(elem.attrib.get("y"), 0.0)
                    M_local = _collect_transform_chain(elem, parent_map)
                    add_point(ix, iy, M_local)

                case "use":
                    ux = _float_first(elem.attrib.get("x"), 0.0)
                    uy = _float_first(elem.attrib.get("y"), 0.0)
                    M_local = _collect_transform_chain(elem, parent_map)
                    add_point(ux, uy, M_local)

                case "text":
                    M_local = _collect_transform_chain(elem, parent_map)

                    tx = _float_first(elem.attrib.get("x"), 0.0)
                    ty = _float_first(elem.attrib.get("y"), 0.0)

                    tspans = elem.findall("./svg:tspan", NS)
                    if tspans:
                        for sp in tspans:
                            sx = _float_first(sp.attrib.get("x"), tx)
                            sy = _float_first(sp.attrib.get("y"), ty)
                            add_point(sx, sy, M_local)
                    else:
                        x, y = _apply_M(M_local, tx, ty)
                        rows.append({"Subtype": subtype, "x": float(x), "y": float(y)})

                case "tspan":
                    pass

                case "path":
                    d = elem.attrib.get("d")
                    if d:
                        pts = defining_points_from_path(d)
                        if pts:
                            M_local = _collect_transform_chain(elem, parent_map)
                            pts_transformed = [_apply_M(M_local, px, py) for px, py in pts]
                            cx = sum(x for x, _ in pts_transformed) / len(pts_transformed)
                            cy = sum(y for _, y in pts_transformed) / len(pts_transformed)
                            rows.append({"Subtype": subtype, "x": float(cx), "y": float(cy)})

                case "line" | "polyline" | "polygon":
                    pass

                case _:
                    # ignore harmless tags rather than crashing
                    pass

    return rows


def load_svg(svg_path):
    tree = ET.parse(svg_path)
    root = tree.getroot()

    scale_um_per_px = find_scale_um_per_px(root)
    group = get_group_text(root)
    snc = get_snc_points_px(root)
    neurons = get_neurons_px(root)

    return {
        "scale_um_per_px": float(scale_um_per_px),
        "group": group,
        "snc_border_px": snc,
        "neurons_px": neurons,
    }