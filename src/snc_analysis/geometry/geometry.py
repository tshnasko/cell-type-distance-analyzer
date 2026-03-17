
import numpy as np

def mm_from_px(neurons_px, snc_px, um_per_px: float):
    pts = np.array([[n["x"]*um_per_px/1000.0, n["y"]*um_per_px/1000.0] for n in neurons_px], dtype=float) if neurons_px else np.zeros((0,2), float)
    snc = np.array([[x*um_per_px/1000.0, y*um_per_px/1000.0] for (x,y) in snc_px], dtype=float)
    return pts, snc

"""
    a) Center on SNc centroid 
    b) Convert to dorsal-up and ventral-down (invert y)
"""

def center_on_snc(pts_mm: np.ndarray, snc_mm: np.ndarray, do_center=True):
   
    if do_center:
        c = snc_mm.mean(axis=0)
        pts = pts_mm - c
        snc = snc_mm - c
    else:
        c = np.array([0.0, 0.0])
        pts = pts_mm.copy()
        snc = snc_mm.copy()

    pts[:,1] *= -1.0
    snc[:,1] *= -1.0

    return pts, snc, (float(c[0]), float(c[1]))

"""
    SVD Decomposition
"""
def compute_pca_best_fit(pts: np.ndarray):
    mu = pts.mean(axis=0)
    X = pts - mu

    U,S,Vt = np.linalg.svd(X, full_matrices=False)
    pc1 = Vt[0]
 
    if pc1[0] < 0:
        pc1 = -pc1
    return mu, pc1

def compute_pca_line_endpoints(mu, pc1, length=100.0):
    return mu - length*pc1, mu + length*pc1

"""
    Signed distance is perpendicular distance
    Project to perpendicular using 2D cross product sign
    Perp unit vector
"""
def signed_distance_to_pca(pts, mu, pc1):
    v = pts - mu
    perp = np.array([-pc1[1], pc1[0]])
    signed = v @ perp
    return signed, perp

def apply_lowess(x, y, frac=0.3, it=0):
    try:
        from statsmodels.nonparametric.smoothers_lowess import lowess as sm_lowess
        res = sm_lowess(y, x, frac=frac, it=it, return_sorted=True)
        return res[:,0], res[:,1]
    except Exception:
        import numpy as np
        x = np.asarray(x); y = np.asarray(y)
        n = len(x)
        if n==0: return x, y
        bw = max(1, int(frac*n))
        xs = np.linspace(x.min(), x.max(), max(50, n))
        ys = []
        for xv in xs:
            w = np.exp(-0.5*((x-xv)/( (x.max()-x.min())/(bw+1e-6) + 1e-6 ))**2)
            ys.append( (w*y).sum()/(w.sum()+1e-12) )
        return xs, np.array(ys)

"""
    Find a smooth polyline fit to the points.
    Order by x (medial-lateral), smooth y(x)
"""
def compute_loess_polyline(pts: np.ndarray, frac=0.3):
  
    if pts.shape[0] < 2:
        return pts.copy()
    idx = np.argsort(pts[:,0])
    x = pts[idx,0]; y = pts[idx,1]
    xs, ys = apply_lowess(x,y, frac=frac, it=0)
    return np.stack([xs, ys], axis=1)

def nearest_point_on_poly(p: np.ndarray, poly: np.ndarray):
    best = 1e18
    q_best = None
    for j in range(len(poly)-1):
        a = poly[j]
        b = poly[j+1]
        ab = b - a
        ab2 = float(ab.dot(ab))
        if ab2 <= 0:
            qq = a
        else:
            t = np.clip(float((p-a).dot(ab)/ab2), 0.0, 1.0)
            qq = a + t*ab
        d2 = float(((p-qq)**2).sum())
        if d2 < best:
            best = d2
            q_best = qq

    dist = float(np.sqrt(best))
    if q_best is None:
        return None, dist
    sign = float(np.sign(p[1] - q_best[1]))
    return q_best, sign * dist

def signed_distance_to_polyline(pts: np.ndarray, poly: np.ndarray):
    out = np.zeros((pts.shape[0],), float)
    for i,p in enumerate(pts):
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
        sign = np.sign(p[1]-q_best[1]) if q_best is not None else 1.0
        out[i] = np.sqrt(best) * sign
    return out

def point_in_polygon(points: np.ndarray, poly: np.ndarray):

    x = points[:,0]; y = points[:,1]
    inside = np.zeros(points.shape[0], dtype=bool)
    n = len(poly)
    for i in range(n-1):
        x1,y1 = poly[i]; x2,y2 = poly[i+1]
        cond = ((y1>y) != (y2>y)) & (x < (x2-x1)*(y-y1)/(y2-y1+1e-12) + x1)
        inside ^= cond
    return inside

def vsnc_from_snc(snc: np.ndarray):
    if len(snc) < 4:
        return snc.copy(), [snc.copy()]

    """
        i1_max: Find the index of the point with largest y in SNc

        If using farthest point approach
            i2_max: Find the index of the point farthest from i1_max
        
        Otherwise using minimum Y approach
            i2_max: Find the index of the point with minimum Y in SNc

        snc[i1_max: i2_max] ---------> one arc
        snc[i2_max: end] + snc[0: i1_max] --------> second arc
    """    
    i1_max = int(np.argmax(snc[:,0]))

    i2_max = int(np.argmin(snc[:,1]))


    if i1_max > i2_max: 
        i1_max, i2_max = i2_max, i1_max

    arc1 = snc[i1_max : i2_max+1]
    arc2 = np.vstack([snc[i2_max:], snc[:i1_max+1]])

    """
        Choose ventral arc as the one with lower mean y
    """
    if arc1[:,1].mean() < arc2[:,1].mean():
        vsnc = arc1
        other = arc2
    else:
        vsnc = arc2
        other = arc1
    return vsnc, [vsnc, other]
