#!/usr/bin/env python3
# -----------------------------------------------------------------------------
# worm_measure_cellpose.py
# Publication release (cleaned)
#
# Purpose:
#   Automated C. elegans body-size measurements from brightfield images,
#   using Cellpose-based detection on an inverted image plus contour refinement
#   and skeleton/ribbon-based metrics.
#
# Key outputs used in analysis:
#   - length_core_px   (often converted to microns by pixel size)
#   - mid_width_px     (often converted to microns by pixel size)
#
# Notes:
#   - Tail-extension code paths are retained but should be considered
#     EXPERIMENTAL. Keep them for reproducibility if they were used.
#   - The script was developed for Cellpose v2.2.2 with Python 3.9.x.
#
# Reproducibility:
#   See README.md and environment.yml in this release package.
# -----------------------------------------------------------------------------
# 3-stage (WYSIWYG, thin lines):
#   cyto2 on INVERTED -> [grow/shrink/screen] (green)
#   -> [snap] on ORIGINAL (magenta)
#   -> [ribbon] width-regularized (cyan)
#   -> skeleton/metrics (red)
#
# Adds folder name to overlay text, CSV, and overlay filename.
#
# >>>SPECIAL REQUIREMENT FOR RUNNING THIS SCRIPT<<<
# requires the use of an older version of cellpose v2.2.2
# with python version 3.9.23

import os, sys, argparse, csv, math
import numpy as np
import cv2
import glob
from collections import deque, defaultdict

from skimage.morphology import (
    medial_axis, binary_opening, binary_closing, square, reconstruction
)
from scipy.ndimage import distance_transform_edt, map_coordinates, median_filter
from scipy.signal import savgol_filter
from cellpose import models

class SmartFormatter(argparse.RawTextHelpFormatter,
                     argparse.ArgumentDefaultsHelpFormatter):
    """Preserve newlines and show defaults in --help output."""
    pass

# ---------- I/O ----------
def read_u8_gray(path):
    im = cv2.imread(path, cv2.IMREAD_UNCHANGED)
    if im is None: raise FileNotFoundError(path)
    if im.ndim == 3: im = cv2.cvtColor(im, cv2.COLOR_BGR2GRAY)
    if im.dtype != np.uint8: im = np.clip(im, 0, 255).astype(np.uint8)
    return im

def read_gray01(path):
    u8 = read_u8_gray(path).astype(np.float32)
    p1, p99 = np.percentile(u8, (1, 99))
    if p99 <= p1: p1, p99 = float(u8.min()), float(u8.max())
    return np.clip((u8 - p1) / (p99 - p1 + 1e-6), 0, 1)

# ---------- path helpers ----------
def parent_folder_name(path):
    return os.path.basename(os.path.normpath(os.path.dirname(path))) or "."

def safe_tag(s):
    return "".join(c if (c.isalnum() or c in "-_.") else "-" for c in s)

# ---------- helpers ----------
def mask_cleanup(lbl, min_area=200, open_sz=1, close_sz=2):
    if lbl.max() == 0: return lbl
    out = np.zeros_like(lbl); cur = 1
    for rid in range(1, lbl.max()+1):
        m = (lbl == rid)
        if int(m.sum()) < min_area: continue
        if open_sz>0:  m = binary_opening(m, square(open_sz))
        if close_sz>0: m = binary_closing(m, square(close_sz))
        if m.any(): out[m] = cur; cur += 1
    return out

def _ordered_contour(mask):
    cnts,_ = cv2.findContours(mask.astype(np.uint8), cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    if not cnts: return None
    cnt = max(cnts, key=cv2.contourArea)[:,0,:]
    return np.stack([cnt[:,1], cnt[:,0]], axis=1).astype(np.float64)

# ---------- skeleton & width ----------
def _longest_path_from_skeleton(sk):
    coords = np.argwhere(sk > 0)
    if coords.size == 0: return None
    idxmap = -np.ones(sk.shape, np.int32)
    for i,(r,c) in enumerate(coords): idxmap[r,c]=i
    neigh8=[(-1,-1),(-1,0),(-1,1),(0,-1),(0,1),(1,-1),(1,0),(1,1)]
    edges = defaultdict(list)
    for i,(r,c) in enumerate(coords):
        for dr,dc in neigh8:
            rr,cc=r+dr,c+dc
            if 0<=rr<sk.shape[0] and 0<=cc<sk.shape[1] and sk[rr,cc]:
                j = idxmap[rr,cc]
                if j>=0:
                    w = math.sqrt(2.0) if (dr and dc) else 1.0
                    edges[i].append((j,w))
    if not edges: return None
    deg={i:len(edges[i]) for i in edges}
    endpoints=[i for i,d in deg.items() if d==1]
    start = endpoints[0] if endpoints else next(iter(edges))
    def farthest(src):
        dist={src:0.0}; prev={src:-1}; Q=deque([src]); best=(0.0,src)
        while Q:
            u=Q.popleft()
            for v,w in edges[u]:
                if v in dist: continue
                dist[v]=dist[u]+w; prev[v]=u; Q.append(v)
                if dist[v]>best[0]: best=(dist[v],v)
        return best[1], dist, prev
    a,_,_=farthest(start); b,dist2,prev2=farthest(a)
    order=[]; u=b
    while u!=-1: order.append(u); u=prev2.get(u,-1)
    order=order[::-1]
    return coords[np.array(order)].astype(np.float64)

def skeleton_from_mask(mask, smooth_win=9):
    sk = medial_axis(mask > 0).astype(np.uint8)
    if sk.sum() < 2: return sk, None, 0.0
    pts = _longest_path_from_skeleton(sk)
    if pts is None or len(pts) < 2: return sk, None, 0.0
    N=len(pts)
    if smooth_win and N>=7:
        win=int(smooth_win);  win += (win%2==0)
        if win>N: win = N if N%2==1 else N-1
        y_sm=savgol_filter(pts[:,0],win,2,mode='interp')
        x_sm=savgol_filter(pts[:,1],win,2,mode='interp')
        pts=np.column_stack([y_sm,x_sm])
    dif=np.diff(pts,axis=0)
    L=float(np.sum(np.hypot(dif[:,0], dif[:,1])))
    skline=np.zeros_like(sk)
    for y,x in pts:
        yy,xx=int(round(y)),int(round(x))
        if 0<=yy<sk.shape[0] and 0<=xx<sk.shape[1]: skline[yy,xx]=1
    return skline, pts, L

def width_from_mask(mask, skline):
    if skline is None or skline.sum()==0: return 0.0
    dist = distance_transform_edt(mask>0)
    vals = dist[skline>0]
    return float(np.mean(vals)*2.0) if vals.size else 0.0

def width_profile_metrics(mask, skel_pts, smooth_win=9, center=(0.30, 0.70)):
    """
    Minimal robust width stats along the skeleton:
      - mid_median: median width over the central arc-length slice (e.g., 30–70%)
      - p95_width:  95th-percentile width along the whole profile (less brittle than max)
    """
    if skel_pts is None or len(skel_pts) < 5 or mask.sum() == 0:
        return dict(mid_median=0.0, p95_width=0.0, n_samples=0)

    dist = distance_transform_edt(mask > 0).astype(np.float32)
    ys, xs = skel_pts[:,0], skel_pts[:,1]
    rad = map_coordinates(dist, [ys, xs], order=1, mode='nearest')
    if smooth_win and len(rad) >= max(5, smooth_win):
        win = int(smooth_win) | 1
        if win > len(rad): win = len(rad) if len(rad)%2==1 else len(rad)-1
        rad = savgol_filter(rad, win, 2, mode='interp')

    widths = 2.0 * np.maximum(rad, 0.0)

    # Mid-body segment (central arc-length slice)
    n = len(widths)
    a, b = center
    a = max(0.0, min(0.5, float(a)))
    b = max(a, min(1.0, float(b)))
    i0 = int(np.floor(a*(n-1))); i1 = int(np.ceil(b*(n-1)))+1
    mid = widths[i0:i1] if i1 > i0 else widths
    mid_median = float(np.median(mid)) if mid.size else 0.0

    p95_width  = float(np.percentile(widths, 95)) if widths.size else 0.0
    return dict(mid_median=mid_median, p95_width=p95_width, n_samples=int(n))

def widths_along_skeleton(mask, skel_pts, smooth_win=9):
    """Return width profile (px) along skeleton and cumulative arclength (px)."""
    if skel_pts is None or len(skel_pts) < 5 or mask.sum() == 0:
        return np.array([]), np.array([])

    dist = distance_transform_edt(mask > 0).astype(np.float32)
    ys, xs = skel_pts[:,0], skel_pts[:,1]
    rad = map_coordinates(dist, [ys, xs], order=1, mode='nearest')
    if smooth_win and len(rad) >= max(5, smooth_win):
        win = int(smooth_win) | 1
        if win > len(rad): win = len(rad) if len(rad)%2==1 else len(rad)-1
        rad = savgol_filter(rad, win, 2, mode='interp')

    widths = 2.0 * np.maximum(rad, 0.0)

    dif = np.diff(skel_pts, axis=0)
    seglen = np.hypot(dif[:,0], dif[:,1])
    s = np.r_[0.0, np.cumsum(seglen)]  # cumulative length at each vertex
    return widths.astype(np.float32), s.astype(np.float32)

def core_length_and_tail_qc(mask, skel_pts, W_mid, k_core=0.50, k_tail=0.35,
                            min_thin_len_px=10.0, min_thin_frac=0.05):
    """
    Compute:
      - L_core: length of largest contiguous skeleton segment where local width >= k_core * W_mid [initial recommendation 0.45 to 0.55]
      - core endpoints (indices)
      - tail_faint QC: True if either end has a 'thin' run where width < k_tail * W_mid
        longer than max(min_thin_len_px, min_thin_frac * L_full).
    """
    widths, s = widths_along_skeleton(mask, skel_pts, smooth_win=9)
    if widths.size == 0:
        return 0.0, None, None, False, 0.0, 0.0

    L_full = float(s[-1])
    if L_full <= 0:
        return 0.0, None, None, False, 0.0, 0.0

    # ---- L_core via width threshold relative to mid-body width ----
    thr_core = float(k_core) * float(max(W_mid, 1e-6))
    keep = (widths >= thr_core)

    # largest contiguous run in 'keep'
    best_L = 0.0; best_i0 = None; best_i1 = None
    i = 0
    while i < len(keep):
        if not keep[i]:
            i += 1; continue
        j = i + 1
        while j < len(keep) and keep[j]:
            j += 1
        # segment [i, j-1] corresponds to arclength s[j-1] - s[i]
        seg_L = float(s[j-1] - s[i]) if j-1 > i else 0.0
        if seg_L > best_L:
            best_L, best_i0, best_i1 = seg_L, i, j-1
        i = j

    # ---- QC: faint tail detection via thin runs at ends ----
    thr_tail = float(k_tail) * float(max(W_mid, 1e-6))
    # prefix thin length
    p = 0
    while p < len(widths) and widths[p] < thr_tail:
        p += 1
    thin_prefix = float(s[p] - s[0]) if p > 0 else 0.0
    # suffix thin length
    q = len(widths) - 1
    while q >= 0 and widths[q] < thr_tail:
        q -= 1
    thin_suffix = float(s[-1] - s[q]) if q < len(widths) - 1 else 0.0

    thin_limit = max(float(min_thin_len_px), float(min_thin_frac) * L_full)
    tail_faint = (thin_prefix > thin_limit) or (thin_suffix > thin_limit)

    return best_L, best_i0, best_i1, bool(tail_faint), thin_prefix, thin_suffix

# ---------- Stage A: local bright grow (green) ----------
def local_bright_grow(inv_u8, init_mask, radius=16, pct_in=95.0,
                      min_contrast=2.0, bg_sigma=35.0, band_close=10, iters=10):
    cur = (init_mask > 0).astype(np.uint8)
    inv_f = inv_u8.astype(np.float32)
    bg = cv2.GaussianBlur(inv_f, (0,0), float(bg_sigma))
    contrast = inv_f - bg
    k = max(1,int(radius))
    ker = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2*k+1, 2*k+1))
    for _ in range(max(1,int(iters))):
        if cur.sum()==0: break
        band = cv2.dilate(cur*255, ker, 1) > 0
        pin = float(np.percentile(inv_f[cur>0], pct_in)) if cur.any() else 255.0
        cand = (inv_f >= (pin - 1.0)) & (contrast >= float(min_contrast)) & band
        seed_bin = cur.astype(np.uint8)
        mask_bin = (cand | (cur>0)).astype(np.uint8)
        rec = reconstruction(seed_bin, mask_bin, method='dilation').astype(bool)
        if band_close > 0:
            ck = 2*int(band_close)+1
            cker = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (ck, ck))
            rec = cv2.morphologyEx((rec*255).astype(np.uint8), cv2.MORPH_CLOSE, cker) > 0
        cur = rec.astype(np.uint8)
    return cur

# ---------- NEW: shrink dark shell on INVERTED ----------
def shrink_dark_shell(inv_u8, mask_in, shell_px=10, pct=60.0, close_sz=2, iters=2):
    inv_f = inv_u8.astype(np.float32)
    m = (mask_in > 0).astype(np.uint8)
    if m.sum() == 0: return m
    for _ in range(max(1,int(iters))):
        if m.sum() == 0: break
        cut = float(np.percentile(inv_f[m>0], float(pct)))
        dist_in = distance_transform_edt(m>0)
        shell = (dist_in <= float(shell_px)) & (m>0)
        dark = (inv_f < cut) & shell
        rim = (dist_in <= 1.0) & dark
        if not np.any(rim): break
        remove = reconstruction(rim.astype(np.uint8), dark.astype(np.uint8), method='dilation').astype(bool)
        m = (m & (~remove).astype(np.uint8)).astype(np.uint8)
        if close_sz and close_sz > 0:
            k = 2*int(close_sz)+1
            ker = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (k,k))
            m = (cv2.morphologyEx(m*255, cv2.MORPH_CLOSE, ker) > 0).astype(np.uint8)
    return m

# ---------- Bend metrics & per-object pose ----------
def _resample_poly(pts, step=2.0):
    """Resample polyline to ~constant spacing to suppress pixel jitter."""
    if pts is None or len(pts) < 3: return pts
    d = np.r_[0.0, np.cumsum(np.hypot(np.diff(pts[:,0]), np.diff(pts[:,1])))]
    L = float(d[-1])
    if L <= step*2:
        return pts.copy()
    s = np.arange(0.0, L, float(step))
    yy = np.interp(s, d, pts[:,0])
    xx = np.interp(s, d, pts[:,1])
    return np.column_stack([yy, xx])

def _poly_curvature_metrics(pts, smooth_win=11, resample_px=2.0):
    """Robust curvature metrics along a polyline skeleton."""
    if pts is None or len(pts) < 8:
        return dict(L=0.0, chord=0.0, straightness=1.0, k95=0.0, min_radius=np.inf)

    if resample_px and resample_px > 0:
        pts = _resample_poly(pts, float(resample_px))

    N = len(pts)
    if smooth_win and N >= smooth_win:
        win = int(smooth_win) | 1
        y_sm = savgol_filter(pts[:,0], win, 2, mode='interp')
        x_sm = savgol_filter(pts[:,1], win, 2, mode='interp')
        pts = np.column_stack([y_sm, x_sm])

    dif = np.diff(pts, axis=0)
    seglen = np.hypot(dif[:,0], dif[:,1]) + 1e-6
    v = dif / seglen[:, None]
    ang = np.arctan2(v[:,0], v[:,1])
    dang = np.diff(np.unwrap(ang))
    avg_seg = 0.5*(seglen[1:] + seglen[:-1]) + 1e-6
    curv = np.abs(dang) / avg_seg

    L = float(seglen.sum())
    chord = float(np.hypot(*(pts[-1] - pts[0])[::-1]))
    straightness = chord / max(L, 1e-6)
    k95 = float(np.percentile(curv, 95)) if curv.size else 0.0
    min_radius = (1.0 / max(k95, 1e-9)) if k95 > 0 else np.inf
    return dict(L=L, chord=chord, straightness=straightness, k95=k95, min_radius=min_radius)

def _classify_bend(metrics, width_px,
                   straight_thr=0.35, radius_thr=12.0,
                   wfac_mod=3.0, wfac_tight=2.0):
    """Decide: 'tight_u' | 'u' | 'normal'."""
    s = float(metrics["straightness"])
    rmin = float(metrics["min_radius"])
    w = max(1.0, float(width_px))
    rthr_mod  = max(radius_thr,     wfac_mod  * w) if wfac_mod  > 0 else radius_thr
    rthr_tght = max(0.8*radius_thr, wfac_tight * w) if wfac_tight > 0 else 0.8*radius_thr
    tight = (s < 0.8*straight_thr) or (rmin < rthr_tght)
    if tight:
        return "tight_u"
    moderate = (s < straight_thr) or (rmin < rthr_mod)
    return "u" if moderate else "normal"

# ---------- Stage B: SNAP on ORIGINAL (magenta) ----------
def snap_mask_to_dark_edge(u8_orig, mask, rin=15, rout=12,
                           metric="valley", grad_thr=4.0, smooth_win=12,
                           blur_sigma=1.0, pref="auto", tie_eps=2.0):
    if mask.sum()==0: return mask.astype(np.uint8), None
    contour = _ordered_contour(mask)
    if contour is None or len(contour)<12: return mask.astype(np.uint8), None
    src = u8_orig.astype(np.float32)
    if blur_sigma and blur_sigma>0:
        src = cv2.GaussianBlur(src, (0,0), float(blur_sigma))
    H,W = src.shape
    dist_in = distance_transform_edt(mask>0)
    gy, gx = np.gradient(dist_in)
    gn = np.hypot(gy, gx) + 1e-8
    T = np.linspace(-float(rin), float(rout), max(int(round(rin+rout))+1,5)).astype(np.float32)
    inside_idx = np.where(T<=0)[0]; outside_idx = np.where(T>=0)[0]
    new_pts=[]
    for (y,x) in contour:
        yy = int(round(y)); xx = int(round(x))
        if not (0<=yy<H and 0<=xx<W): continue
        ny = gy[yy,xx]/gn[yy,xx]; nx = gx[yy,xx]/gn[yy,xx]
        ys = np.clip(y + ny*T, 0, H-1); xs = np.clip(x + nx*T, 0, W-1)
        prof = map_coordinates(src, [ys,xs], order=1, mode='reflect')
        if metric == "mingrad":
            g = np.gradient(prof); k = int(np.argmin(g))
            if (prof[0] - prof[k]) < float(grad_thr):
                k = int(np.argmin(prof))
        else:
            k = int(np.argmin(prof))
        if pref != "auto" and inside_idx.size and outside_idx.size:
            vin = float(np.min(prof[inside_idx])); vout = float(np.min(prof[outside_idx]))
            if abs(vin - vout) <= float(tie_eps):
                k = int(inside_idx[np.argmin(prof[inside_idx])]) if pref=="inside" \
                    else int(outside_idx[np.argmin(prof[outside_idx])])
        new_pts.append([ys[k], xs[k]])
    new_pts = np.array(new_pts, dtype=np.float64)
    if new_pts.shape[0] < 6: return mask.astype(np.uint8), None
    if smooth_win and new_pts.shape[0] >= smooth_win:
        win=int(smooth_win);  win += (win%2==0)
        if win > len(new_pts): win = len(new_pts) if len(new_pts)%2==1 else len(new_pts)-1
        y_sm = savgol_filter(new_pts[:,0], win, 2, mode='wrap')
        x_sm = savgol_filter(new_pts[:,1], win, 2, mode='wrap')
        new_pts = np.column_stack([y_sm, x_sm])
    poly = np.round(new_pts[:, ::-1]).astype(np.int32).reshape((-1,1,2))
    refined = np.zeros_like(mask, dtype=np.uint8);  cv2.fillPoly(refined, [poly], 1)
    outline = np.zeros_like(mask, dtype=np.uint8);  cv2.polylines(outline, [poly], True, 1, 1)
    return refined, outline

# ---------- Stage C: ribbon (cyan) ----------
def rebuild_ribbon_from_magenta(mask_magenta, u8_orig,
                                smooth_win_pts=17, even_strength=0.6,
                                taper_px=30, band_px=6,
                                snap_final=True, snap_in=3, snap_out=3,
                                snap_metric="valley", snap_blur=1.0):
    if mask_magenta.sum() < 10: return mask_magenta.copy()
    H,W = mask_magenta.shape
    dist = distance_transform_edt(mask_magenta>0)
    sk_bin, pts, _ = skeleton_from_mask(mask_magenta, smooth_win=9)
    if pts is None or len(pts) < 5: return mask_magenta.copy()
    ys, xs = pts[:,0], pts[:,1]
    rad = map_coordinates(dist.astype(np.float32), [ys, xs], order=1, mode='nearest')
    if smooth_win_pts < 5: smooth_win_pts = 5
    if smooth_win_pts % 2 == 0: smooth_win_pts += 1
    rad_med = median_filter(rad, size=5)
    rad_s = savgol_filter(rad_med, smooth_win_pts, 2, mode='interp') if len(rad_med) >= smooth_win_pts else rad_med.copy()
    n = len(rad_s)
    b0 = int(max(3, min(taper_px, n//6))); b1 = max(b0+3, n - b0)
    body_r = float(np.median(rad_s[b0:b1])) if b1>b0 else float(np.median(rad_s))
    alpha = float(np.clip(even_strength, 0.0, 1.0))
    rad_e = (1.0 - alpha) * rad_s + alpha * body_r
    if taper_px > 0:
        tp = int(taper_px); ramp = np.ones(n, np.float32); k = min(tp, n//2)
        if k > 1:
            t = np.linspace(0, np.pi, k, dtype=np.float32)
            left = 0.5*(1.0 - np.cos(t)); right = left[::-1]
            ramp[:k] = left; ramp[-k:] = right
            rad_e = np.minimum(rad_e, 0.5*body_r + 0.5*body_r*ramp)
            rad_e = np.maximum(rad_e, 0.6*rad_s)
    recons = np.zeros((H,W), np.uint8)
    for (y,x), r in zip(pts, rad_e):
        yy,xx = int(round(y)), int(round(x)); rr = int(max(1, round(r)))
        cv2.circle(recons, (xx,yy), rr, 1, -1)
    if band_px and band_px > 0:
        k = int(band_px)
        band = cv2.dilate(mask_magenta, cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(2*k+1,2*k+1)),1)
        recons = (recons & band).astype(np.uint8)
    if snap_final:
        recons, _ = snap_mask_to_dark_edge(
            u8_orig, recons, rin=int(snap_in), rout=int(snap_out),
            metric=snap_metric, grad_thr=4.0, smooth_win=9,
            blur_sigma=snap_blur, pref="auto"
        )
    return recons

# --------- extend tail --------
def _endpoint_info(mask):
    """Return endpoints (y,x) and an EDT radius along skeleton to decide 'thinner' end."""
    sk, pts, _ = skeleton_from_mask(mask, smooth_win=9)
    if pts is None or len(pts) < 8:
        return None, None, None, None
    dist = distance_transform_edt(mask > 0).astype(np.float32)
    ys, xs = pts[:,0], pts[:,1]
    rad = map_coordinates(dist, [ys, xs], order=1, mode='nearest')
    k = max(4, min(12, len(rad)//6))
    r0 = float(np.mean(rad[:k])); r1 = float(np.mean(rad[-k:]))
    p0 = (float(pts[0,0]),  float(pts[0,1]))
    p1 = (float(pts[-1,0]), float(pts[-1,1]))
    return p0, p1, r0, r1

def _unit_dir_from_end(pts, which="end"):
    """Forward direction pointing OUT of the skeleton at the chosen end."""
    if which == "start":
        v = pts[0] - pts[1]
    else:
        v = pts[-1] - pts[-2]
    n = float(np.hypot(v[0], v[1])) + 1e-6
    return (float(v[0]/n), float(v[1]/n))

def extend_tail_once(u8_orig, mask_in, max_out=14, seed_ofs=3, seed_scale=0.6, debug=False):
    """
    ROI-constrained region-based refinement at the thinner endpoint using GrabCut.
    If it can't improve, returns (mask_in, 0).
    """
    # --- skeleton & which end is thinner (unchanged logic) ---
    sk, pts, _ = skeleton_from_mask(mask_in, smooth_win=9)
    if pts is None or len(pts) < 8:
        return mask_in, 0

    p0, p1, r0, r1 = _endpoint_info(mask_in)
    if p0 is None:
        return mask_in, 0
    tail_is_start = (r0 <= r1)
    end_pt  = pts[0] if tail_is_start else pts[-1]
    r_end   = r0 if tail_is_start else r1
    dy, dx  = _unit_dir_from_end(pts, which=("start" if tail_is_start else "end"))

    # --- small ROI just beyond the endpoint (axis-aligned to keep things simple) ---
    roi_len  = int(max(30, 2*max_out + 24))      # along the outward direction
    roi_half = int(max(14, 6 + 3*r_end))         # cross direction half-width
    cy = float(end_pt[0] + dy * (seed_ofs + 0.35*roi_len))
    cx = float(end_pt[1] + dx * (seed_ofs + 0.35*roi_len))

    H, W = mask_in.shape
    y0 = int(max(0,   round(cy - 0.6*roi_len)))
    y1 = int(min(H,   round(cy + 0.6*roi_len)))
    x0 = int(max(0,   round(cx - roi_half)))
    x1 = int(min(W,   round(cx + roi_half)))
    if y1 <= y0 or x1 <= x0:
        return mask_in, 0

    img_roi = u8_orig[y0:y1, x0:x1].astype(np.uint8)
    m_roi   = mask_in[y0:y1, x0:x1].astype(np.uint8)

    # --- Build GrabCut mask ---
    # labels: 0=BG, 1=FG, 2=PR_BG, 3=PR_FG
    gc = np.full(img_roi.shape, 2, dtype=np.uint8)  # probable background everywhere
    ker3 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (3,3))
    ker5 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5,5))

    # confident FG = current object inside ROI (slightly eroded to avoid leaking)
    inner = cv2.erode(m_roi, ker3, 1)
    gc[inner > 0] = 1

    # confident BG = a border frame of the ROI + far ring outside the object
    border = 6
    gc[:border, :] = 0; gc[-border:, :] = 0; gc[:, :border] = 0; gc[:, -border:] = 0
    far = cv2.dilate(m_roi, ker5, 3)  # big dilation, then invert inside ROI
    gc[(far == 0) & (gc == 2)] = 0

    # probable FG seed just outside the endpoint along the tangent
    yy = int(round(end_pt[0] + dy * seed_ofs)) - y0
    xx = int(round(end_pt[1] + dx * seed_ofs)) - x0
    if 0 <= yy < gc.shape[0] and 0 <= xx < gc.shape[1]:
        r_seed = int(max(1, round(seed_scale * float(r_end))))
        cv2.circle(gc, (xx, yy), r_seed, 3, -1)   # PR_FG

    # GrabCut expects 3-channel; replicate gray
    img3 = cv2.cvtColor(img_roi, cv2.COLOR_GRAY2BGR)
    bgdModel = np.zeros((1,65), np.float64)
    fgdModel = np.zeros((1,65), np.float64)

    try:
        cv2.grabCut(img3, gc, None, bgdModel, fgdModel, 12, cv2.GC_INIT_WITH_MASK)
    except Exception:
        return mask_in, 0

    seg = np.where((gc == 1) | (gc == 3), 1, 0).astype(np.uint8)

    # keep only component connected to the existing object inside ROI
    cc = cv2.connectedComponentsWithStats(seg, connectivity=8)
    lab = cc[1]
    touch = lab[(m_roi > 0) & (seg > 0)]
    if touch.size == 0:
        return mask_in, 0
    keep_label = int(np.bincount(touch).argmax())
    seg = (lab == keep_label).astype(np.uint8)

    out = mask_in.copy()
    before = int(out.sum())
    out[y0:y1, x0:x1] = ((out[y0:y1, x0:x1] > 0) | (seg > 0)).astype(np.uint8)
    gain = int(out.sum() - before)

    if debug:
        print(f"[tail-grabcut] roi=({y0}:{y1},{x0}:{x1}) gain_px={gain}")

    return out, gain

def extend_tail_after_ribbon(u8_orig, mask_final, max_out=28, fan_deg=30, n_angles=11, debug=False):
    """
    Extend the thinner endpoint AFTER ribbon using a noise-adaptive, multi-scale
    edge search in a short fan. Returns (mask_out, gained_area_px).
    """
    import math

    sk, pts, _ = skeleton_from_mask(mask_final, smooth_win=9)
    if pts is None or len(pts) < 8:
        return mask_final, 0

    # pick thinner end via EDT radii
    dist = distance_transform_edt(mask_final > 0).astype(np.float32)
    ys, xs = pts[:,0], pts[:,1]
    rad = map_coordinates(dist, [ys, xs], order=1, mode='nearest')
    k = max(4, min(12, len(rad)//6))
    tail_is_start = (float(np.mean(rad[:k])) <= float(np.mean(rad[-k:])))

    # nearest boundary point to that endpoint
    contour = _ordered_contour(mask_final)
    end_pt = pts[0] if tail_is_start else pts[-1]
    if contour is None or len(contour) < 6:
        return mask_final, 0
    di = int(np.argmin(np.sum((contour - end_pt)**2, axis=1)))
    bpt = contour[di]  # (y, x)

    # outward normal from EDT at boundary
    gy, gx = np.gradient(dist)
    g = np.hypot(gy, gx) + 1e-8
    yy, xx = int(round(bpt[0])), int(round(bpt[1]))
    ny, nx = -gy[yy,xx]/g[yy,xx], -gx[yy,xx]/g[yy,xx]  # outward

    H, W = u8_orig.shape
    sigmas = (0.8, 1.2, 1.8)  # multi-scale blur to stabilize feint edges
    blurs = [cv2.GaussianBlur(u8_orig.astype(np.float32), (0,0), s) for s in sigmas]

    angles = np.linspace(-fan_deg*np.pi/180.0, fan_deg*np.pi/180.0, int(n_angles))
    best = None  # (score, (y_tip,x_tip), sigma_idx, k_index)

    for s_idx, src in enumerate(blurs):
        for a in angles:
            # unit direction in the fan
            cy = math.cos(a)*ny - math.sin(a)*nx
            cx = math.sin(a)*ny + math.cos(a)*nx
            T = np.arange(0, int(max_out)+1, dtype=np.float32)
            ys = np.clip(bpt[0] + cy*T, 0, H-1)
            xs = np.clip(bpt[1] + cx*T, 0, W-1)
            prof = map_coordinates(src, [ys, xs], order=1, mode='nearest')

            # robust noise estimate from gradient MAD on the outer part of the ray
            g1 = np.diff(prof)
            if g1.size < 5:
                continue
            j0, j1 = 3, min(12, len(g1))  # look just outside the boundary
            seg = g1[j0:j1] if j1 > j0 else g1
            med = np.median(seg)
            sigma_g = 1.4826 * np.median(np.abs(seg - med)) + 1e-6

            # smooth gradient to suppress speckle; find strongest negative slope
            if len(g1) >= 7:
                g1s = savgol_filter(g1, 7, 2, mode='interp')
            else:
                g1s = g1
            kmin = int(np.argmin(g1s))
            drop = prof[0] - prof[kmin+1]  # brightness drop to that point
            snr  = drop / sigma_g          # noise-adaptive significance

            if snr >= 1.0:  # accept only if contrast exceeds local noise
                score = snr - 0.02*(kmin+1)  # slight bias to closer edges
                if (best is None) or (score > best[0]):
                    best = (score, (ys[kmin+1], xs[kmin+1]), s_idx, kmin+1)

    if best is None:
        if debug: print("[tail-after] no significant edge (SNR-adaptive) found")
        return mask_final, 0

    tip = best[1]
    r0  = float(dist[yy, xx])  # local half-width at boundary
    seg_len = int(round(np.hypot(tip[0]-bpt[0], tip[1]-bpt[1])))
    if seg_len <= 0:
        return mask_final, 0

    # paint a conservative, tapering wedge from boundary to tip
    add = np.zeros_like(mask_final, np.uint8)
    for t in range(1, seg_len+1):
        frac = 1.0 - t/(seg_len+1.0)
        rr = max(1, int(round(0.35 * r0 * frac)))  # thinner taper for feint edges
        y = int(round(bpt[0] + (tip[0]-bpt[0]) * (t/seg_len)))
        x = int(round(bpt[1] + (tip[1]-bpt[1]) * (t/seg_len)))
        cv2.circle(add, (x, y), rr, 1, -1)

    out = (mask_final | add).astype(np.uint8)
    gain = int(out.sum() - mask_final.sum())
    if debug:
        print(f"[tail-after] gain={gain} px  snr={best[0]:.2f}  sigma={sigmas[best[2]]:.1f}")
    return out, gain

def _add_capsule(mask, yx_start, dir_unit, base_radius, len_px=32, step_px=2, scale=0.9):
    """
    Paint a tapered capsule from yx_start along dir_unit for len_px.
    base_radius comes from EDT near the end; scale<1 shrinks it a bit at the tip.
    """
    H, W = mask.shape
    out = np.zeros_like(mask, np.uint8)
    n_steps = int(max(1, round(len_px / max(1, step_px))))
    r0 = float(max(1.0, scale * base_radius))

    # gentle cosine taper so we don't create a fat club
    for i in range(1, n_steps + 1):
        t = float(i) / float(n_steps)
        taper = 0.5 * (1.0 + np.cos(np.pi * t))  # 1 -> 0 over the span
        rr = int(max(1, round( max(0.6*r0, r0 * taper) )))
        y = float(yx_start[0] + dir_unit[0] * i * step_px)
        x = float(yx_start[1] + dir_unit[1] * i * step_px)
        yy, xx = int(round(y)), int(round(x))
        if 0 <= yy < H and 0 <= xx < W:
            cv2.circle(out, (xx, yy), rr, 1, -1)
    return out

def extend_endcaps(mask_in, len_px=32, step_px=2, radius_scale=0.9, debug=False):
    """
    Geometrically extend BOTH ends of the green mask by painting tapered capsules
    along the outward tangents. Returns (mask_out, gained_area_px).
    """
    sk, pts, _ = skeleton_from_mask(mask_in, smooth_win=9)
    if pts is None or len(pts) < 8:
        return mask_in, 0

    # Local EDT radii along the skeleton
    dist = distance_transform_edt(mask_in > 0).astype(np.float32)
    ys, xs = pts[:,0], pts[:,1]
    rad = map_coordinates(dist, [ys, xs], order=1, mode='nearest')

    k = max(4, min(12, len(rad)//6))
    r_head = float(np.mean(rad[:k]))
    r_tail = float(np.mean(rad[-k:]))

    # Outward unit directions at both ends
    d_head = _unit_dir_from_end(pts, which="start")  # points outward of start
    d_tail = _unit_dir_from_end(pts, which="end")    # points outward of end
    p_head = (float(pts[0,0]),  float(pts[0,1]))
    p_tail = (float(pts[-1,0]), float(pts[-1,1]))

    cap_head = _add_capsule(mask_in, p_head, d_head, r_head, len_px=len_px, step_px=step_px, scale=radius_scale)
    cap_tail = _add_capsule(mask_in, p_tail, d_tail, r_tail, len_px=len_px, step_px=step_px, scale=radius_scale)

    added = ((cap_head | cap_tail) & (~mask_in)).astype(np.uint8)

    # ensure a clean joint with the body
    ker = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (3,3))
    added = cv2.morphologyEx(added, cv2.MORPH_CLOSE, ker, iterations=1)

    out = (mask_in | added).astype(np.uint8)
    gain = int(out.sum() - mask_in.sum())
    if debug:
        print(f"[endcaps] len={len_px} step={step_px} scale={radius_scale:.2f}  gain_px={gain}")
    return out, gain

def grow_end_disks(mask_in, radius_scale=1.6, hard_min=5, hard_max=24, close_sz=3, debug=False):
    """
    Isotropically grow BOTH ends by painting a single disk centered at each
    skeleton endpoint. No posture/orientation assumptions.

    radius = clip(radius_scale * local_end_radius, [hard_min, hard_max])
    """
    sk, pts, _ = skeleton_from_mask(mask_in, smooth_win=9)
    if pts is None or len(pts) < 8:
        return mask_in, 0

    # local end radii from EDT
    dist = distance_transform_edt(mask_in > 0).astype(np.float32)
    ys, xs = pts[:,0], pts[:,1]
    rad = map_coordinates(dist, [ys, xs], order=1, mode='nearest')
    k = max(4, min(12, len(rad)//6))
    r_head = float(np.mean(rad[:k]))
    r_tail = float(np.mean(rad[-k:]))

    p_head = (int(round(pts[0,1])),  int(round(pts[0,0])))   # (x,y)
    p_tail = (int(round(pts[-1,1])), int(round(pts[-1,0])))

    rr_head = int(np.clip(radius_scale * r_head, hard_min, hard_max))
    rr_tail = int(np.clip(radius_scale * r_tail, hard_min, hard_max))

    H, W = mask_in.shape
    added = np.zeros_like(mask_in, np.uint8)
    if 0 <= p_head[1] < H and 0 <= p_head[0] < W and rr_head > 0:
        cv2.circle(added, p_head, rr_head, 1, -1)
    if 0 <= p_tail[1] < H and 0 <= p_tail[0] < W and rr_tail > 0:
        cv2.circle(added, p_tail, rr_tail, 1, -1)

    # light close to ensure a clean joint
    if close_sz and close_sz > 0:
        ksz = 2*int(close_sz)+1
        ker = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (ksz, ksz))
        added = (cv2.morphologyEx(added*255, cv2.MORPH_CLOSE, ker) > 0).astype(np.uint8)

    out = (mask_in | added).astype(np.uint8)
    gain = int(out.sum() - mask_in.sum())
    if debug:
        print(f"[end-disks] rH={rr_head} rT={rr_tail} gain_px={gain}")
    return out, gain

# ---------- pipeline ----------
def run_pipeline(gray01, u8_orig, diam_list, grow_cfg, snap_cfg, rib_cfg,
                 screen_cfg, shrink_cfg, stage_snap_on=True, stage_ribbon_on=True,
                 diam_strategy="firsthit", filter_cfg=None, bend_cfg=None, tail_cfg=None,
                 screen_diagnose=False):
    """
    Pipeline with optional per-object bend adaptation applied AFTER shrink/screen and BEFORE snap/ribbon.
    """
    model = models.CellposeModel(gpu=False, model_type="cyto2")
    u8_inv = np.clip((1.0 - gray01) * 255.0, 0, 255).astype(np.uint8)

    bright_thr = np.percentile(u8_inv, float(screen_cfg["bright_pct"])) if screen_cfg.get("on", False) else None

    metas = []
    for diam in diam_list:
        masks, flows, styles = model.eval(
            u8_inv, channels=[0,0], diameter=float(diam),
            flow_threshold=0.4, cellprob_threshold=0.0,
            net_avg=False, augment=False, tile=True, progress=False
        )
        labels = 0 if masks is None else (masks.max() if isinstance(masks, np.ndarray) else 0)
        print(f"try cyto2 diam={diam} invert=True -> labels={labels}")
        if labels == 0:
            continue

        cleaned = mask_cleanup(masks.astype(np.int32), min_area=200, open_sz=1, close_sz=2)
        added_before = len(metas)

        for rid in range(1, cleaned.max() + 1):
            m_cp = (cleaned == rid).astype(np.uint8)

            # ---- GROW (optional) ----
            if grow_cfg.get("on", False):
                m_grow = local_bright_grow(
                    u8_inv, m_cp,
                    radius=grow_cfg["radius"], pct_in=grow_cfg["pct_in"],
                    min_contrast=grow_cfg["min_contrast"], bg_sigma=grow_cfg["bg_sigma"],
                    band_close=grow_cfg["band_close"], iters=grow_cfg["iters"]
                )
            else:
                m_grow = m_cp.copy()

            # ---- SHRINK (optional) ----
            if shrink_cfg.get("on", False):
                m_grow = shrink_dark_shell(
                    u8_inv, m_grow,
                    shell_px=shrink_cfg["shell"],
                    pct=shrink_cfg["pct"],
                    close_sz=shrink_cfg["close"],
                    iters=shrink_cfg["iters"]
                )

            # ---- SCREEN (optional) ----
            frac_white = 0.0
            passed = True
            bright_thr = None
            if screen_cfg.get("on", False) and screen_cfg["min_white_frac"] > 0:
                bright_thr = np.percentile(u8_inv, float(screen_cfg["bright_pct"]))
                frac_white = float(np.mean(u8_inv[m_grow > 0] >= bright_thr)) if m_grow.any() else 0.0
                passed = (frac_white >= float(screen_cfg["min_white_frac"]))

                # --- DIAGNOSTIC EARLY-EXIT: record & skip later stages ---
                if screen_diagnose:
                    # we still build a quick skeleton from the grown mask so the overlay can place labels
                    sk_dbg, _, _ = skeleton_from_mask(m_grow, smooth_win=9)
                    metas.append(dict(
                        # minimally required for overlay
                        mask_cp=m_cp, mask_grow=m_grow, mask_snap=np.zeros_like(m_grow),
                        snake=np.zeros_like(m_grow), mask_cy=np.zeros_like(m_grow),
                        mask_final=m_grow.copy(), skel=sk_dbg,

                        # diagnostics
                        frac_white=float(frac_white),
                        bright_thr=float(bright_thr),
                        min_white_frac=float(screen_cfg["min_white_frac"]),
                        passed=bool(passed),
                        area_px=int(m_grow.sum()),
                        diam_used=int(diam),
                        bend_pose="screen_diag"
                    ))
                    # Do not continue to SNAP/RIBBON/etc. for diagnostics mode
                    continue

                # Normal screening (non-diagnostic): drop failing objects
                if not passed:
                    continue

            # After SCREEN decision
            if screen_cfg.get("on", False) and screen_cfg["min_white_frac"] > 0:
                ...
                if not passed and not screen_diagnose:
                    if True:  # toggle verbose here
                        print(f"[drop] SCREEN fail: fw={frac_white:.3f} < min={screen_cfg['min_white_frac']:.3f}  diam={diam}")
                    continue

            # ---- Bend detection (between SHRINK/SCREEN and SNAP) ----
            pose = "normal"
            bend_metrics = None

            # Per-object configs start as copies of global ones
            sn_obj = snap_cfg.copy()
            rb_obj = rib_cfg.copy()

            if bend_cfg and bend_cfg.get("mode", "off") != "off":
                # curvature metrics on the current green mask
                sk_tmp, pts_tmp, _ = skeleton_from_mask(m_grow, smooth_win=int(bend_cfg.get("smooth", 11)))
                W_tmp = width_from_mask(m_grow, sk_tmp)
                bend_metrics = _poly_curvature_metrics(
                    pts_tmp,
                    smooth_win=int(bend_cfg.get("smooth", 11)),
                    resample_px=float(bend_cfg.get("resample", 2.0))
                )
                pose = _classify_bend(
                    bend_metrics, W_tmp,
                    straight_thr=float(bend_cfg.get("straight_thr", 0.35)),
                    radius_thr=float(bend_cfg.get("radius_thr", 12.0)),
                    wfac_mod=float(bend_cfg.get("wfac_mod", 3.0)),
                    wfac_tight=float(bend_cfg.get("wfac_tight", 2.0))
                )
                if bend_cfg.get("debug", False):
                    print(
                        f"bend: straight={bend_metrics['straightness']:.3f}  "
                        f"rmin={bend_metrics['min_radius']:.1f}  W={W_tmp:.1f}  -> pose={pose}"
                    )

                # widen SNAP search window for U-turns to help cyan lock to outline
                min_range_u     = int(bend_cfg.get("snap_min_range_u", 6))
                min_range_tight = int(bend_cfg.get("snap_min_range_tight", 7))

                if pose == "u":
                    sn_obj["rin"]  = max(int(sn_obj["rin"]),  min_range_u)
                    sn_obj["rout"] = max(int(sn_obj["rout"]), min_range_u)
                    sn_obj["pref"] = "auto"
                elif pose == "tight_u":
                    sn_obj["rin"]  = max(int(sn_obj["rin"]),  min_range_tight)
                    sn_obj["rout"] = max(int(sn_obj["rout"]), min_range_tight)
                    sn_obj["pref"] = "auto"

            # ---- END DISKS (experimental; piggybacks on --tail) ----
            if tail_cfg and tail_cfg.get("on", False) and m_grow.sum() > 0:
                # keep max radius loosely tied to tail search so it doesn’t explode
                hard_max = max(18, int(tail_cfg.get("max_out", 14)) + 6)
                m_grow, _ = grow_end_disks(
                    m_grow,
                    radius_scale=2.5,   # stronger or weaker: 1.4 .. 1.9
                    hard_min=5,
                    hard_max=hard_max,
                    close_sz=3,
                    debug=bool(tail_cfg.get("debug", False))
                )

            # ---- SNAP (optional) ----
            if stage_snap_on:
                m_snap, snake = snap_mask_to_dark_edge(
                    u8_orig, m_grow,
                    rin=sn_obj["rin"], rout=sn_obj["rout"],
                    metric=sn_obj["metric"], grad_thr=sn_obj["grad_thr"],
                    smooth_win=sn_obj["smooth"], blur_sigma=sn_obj["blur"],
                    pref=sn_obj["pref"]
                )
                if m_snap.sum() < 20:
                    m_snap = m_grow.copy()
                    snake = np.zeros_like(m_grow)
            else:
                m_snap = m_grow.copy()
                snake  = np.zeros_like(m_grow, np.uint8)

            # ---- RIBBON (optional) ----
            if stage_ribbon_on:
                m_final = rebuild_ribbon_from_magenta(
                    m_snap, u8_orig,
                    smooth_win_pts=rb_obj["smooth_pts"], even_strength=rb_obj["even"],
                    taper_px=rb_obj["taper_px"], band_px=rb_obj["band_px"],
                    snap_final=(rb_obj["snap"] == "on"),
                    snap_in=rb_obj["snap_in"], snap_out=rb_obj["snap_out"],
                    snap_metric=rb_obj["snap_metric"], snap_blur=rb_obj["snap_blur"]
                )
                m_cy = m_final.copy()
            else:
                m_final = m_snap.copy()
                m_cy = np.zeros_like(m_final)

            # ---- Metrics from FINAL mask ----
            sk, pts, L = skeleton_from_mask(m_final, smooth_win=9)
            if L <= 5:
                continue
            W_avg = width_from_mask(m_final, sk)
            wstats = width_profile_metrics(m_final, pts, smooth_win=9, center=(0.30, 0.70))
            W_mid  = wstats["mid_median"]
            W_95   = wstats["p95_width"]
            # ---- Core length (tail-robust) + QC for faint tails ----
            L_core, i0c, i1c, tail_faint, thin_pref_px, thin_suf_px = core_length_and_tail_qc(
                m_final, pts, W_mid,
                k_core=0.25,   # core if width >= 0.50 * W_mid [initial value range 0.45-0.55]
                k_tail=0.15,   # 'faint' if end width < 0.35 * W_mid [initial value 0.35]
                min_thin_len_px=10.0,
                min_thin_frac=0.05
            )
            core_end0 = (float(pts[i0c,0]), float(pts[i0c,1])) if i0c is not None else None
            core_end1 = (float(pts[i1c,0]), float(pts[i1c,1])) if i1c is not None else None


            area = int(m_final.sum())

            # ---- Final length/width filter (if requested) ----
            if filter_cfg is not None:
                if (L < float(filter_cfg["len_min"])) or (L > float(filter_cfg["len_max"])):
                    continue
                wid_min = float(filter_cfg.get("wid_min", 0.0))
                wid_max = float(filter_cfg.get("wid_max", 0.0))
                if wid_min > 0 and W_95 < wid_min: continue
                if wid_max > 0 and W_95 > wid_max: continue

            # After final length/width filter
            if filter_cfg is not None:
                if (L < float(filter_cfg["len_min"])) or (L > float(filter_cfg["len_max"])):
                    print(f"[drop] LENGTH out of range: {L:.1f}px not in [{filter_cfg['len_min']},{filter_cfg['len_max']}]  diam={diam}")
                    continue
                ...
                if wid_min > 0 and W_95 < wid_min:
                    print(f"[drop] WIDTH too small: W95={W_95:.1f}px < {wid_min}  diam={diam}")
                    continue
                if wid_max > 0 and W_95 > wid_max:
                    print(f"[drop] WIDTH too big: W95={W_95:.1f}px > {wid_max}  diam={diam}")
                    continue

            metas.append(dict(
                mask_cp=m_cp, mask_grow=m_grow, mask_snap=m_snap,
                snake=snake, mask_cy=m_cy, mask_final=m_final, skel=sk,
                length_px=float(L),
                width_px=float(W_avg),            # average along skeleton (ribbon)
                width_mid_px=float(W_mid),        # mid-body median (30–70%)
                width_p95_px=float(W_95),         # 95th-percentile width
                area_px=area,
                length_core_px=float(L_core),
                core_end_yx0=core_end0,
                core_end_yx1=core_end1,
                tail_faint=bool(tail_faint),
                diam_used=int(diam),
                bend_pose=pose
            ))

        if diam_strategy == "firsthit" and len(metas) > added_before:
            print(f"diam={diam} produced objects; skipping larger diameters.")
            break

    # ---- sorting ----
    if not metas:
        return metas

    if screen_diagnose:
        # In diagnostics, entries carry screen metrics but no length_px
        metas.sort(key=lambda d: (int(d.get("passed", False)), float(d.get("frac_white", 0.0))), reverse=True)
    else:
        metas.sort(key=lambda d: float(d["length_px"]), reverse=True)

    return metas

# ---------- overlay ----------

def overlay(u8_base, metas, header_lines, filename, foldername,
            out_path=None, show=False, snap_on=True, ribbon_on=True,
            out_fmt="jpg", out_quality=85, out_png_compress=9, out_scale=1.0):

    # --- start with a color base ---
    img = cv2.cvtColor(u8_base, cv2.COLOR_GRAY2BGR)

    # --- draw layers (Green/Magenta/Cyan/Red) ---
    for m in metas:
        # GREEN: grown mask (or CP if grow off)
        g,_ = cv2.findContours(m["mask_grow"], cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
        cv2.drawContours(img, g, -1, (0,255,0), 1)

        # MAGENTA: snap outline
        if snap_on and m.get("snake") is not None and np.any(m["snake"]):
            sn,_ = cv2.findContours(m["snake"], cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
            cv2.drawContours(img, sn, -1, (255,0,255), 1)

        # CYAN: ribbon
        if ribbon_on and m.get("mask_cy") is not None and np.any(m["mask_cy"]):
            cy,_ = cv2.findContours(m["mask_cy"], cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
            cv2.drawContours(img, cy, -1, (255,255,0), 1)

        # RED: skeleton
        ys, xs = np.where(m["skel"] > 0)
        img[ys, xs] = (0, 0, 255)

        # per-object text + core endpoints
        if ys.size and xs.size:
            y0, x0 = int(ys.min()), int(xs.min())
            pose_tag = "" if m.get("bend_pose","normal") == "normal" else f"({m['bend_pose']}) "

            if "frac_white" in m:  # SCREEN DIAGNOSTICS MODE
                status = "PASS" if m.get("passed", False) else "FAIL"
                txt = (f"{pose_tag}screen: fw={m['frac_white']:.3f}  "
                    f"thr@{m.get('bright_thr',0):.1f}  "
                    f"min={m.get('min_white_frac',0):.3f}  {status}  "
                    f"area={m.get('area_px',0)}")
            else:
                # normal (final) overlay text
                txt = (f"{pose_tag}L={m['length_px']:.1f}px  "
                    f"Lc={m.get('length_core_px',0.0):.1f}px  "
                    f"W95={m['width_p95_px']:.1f}px  "
                    f"Wmid~{m['width_mid_px']:.1f}px  "
                    f"Wavg~{m['width_px']:.1f}px")
                if m.get('tail_faint', False):
                    txt += "  tail?"

            cv2.putText(img, txt, (x0, max(16, y0-6)),
                        cv2.FONT_HERSHEY_SIMPLEX, 0.5, (30,255,255), 1, cv2.LINE_AA)

            # core endpoints (white dot with black outline)
            for key in ("core_end_yx0", "core_end_yx1"):
                pt = m.get(key, None)
                if pt is not None:
                    yy, xx = int(round(pt[0])), int(round(pt[1]))
                    if 0 <= yy < img.shape[0] and 0 <= xx < img.shape[1]:
                        cv2.circle(img, (xx, yy), 3, (0,0,0), 2, cv2.LINE_AA)
                        cv2.circle(img, (xx, yy), 2, (255,255,255), -1, cv2.LINE_AA)

    # --- header text block ---
    lines = list(header_lines) + [f"folder={foldername}", f"file={filename}"]
    total_h = 12; sizes = []
    for line in lines:
        (w, h), _ = cv2.getTextSize(line, cv2.FONT_HERSHEY_SIMPLEX, 0.7, 1)
        sizes.append((w, h)); total_h += (h + 10)
    total_h += 6

    canvas = cv2.copyMakeBorder(img, total_h, 0, 0, 0, cv2.BORDER_CONSTANT, value=(235,235,235))
    y = 18
    for i, line in enumerate(lines):
        cv2.putText(canvas, line, (10, y), cv2.FONT_HERSHEY_SIMPLEX, 0.7, (0,0,0), 3, cv2.LINE_AA)
        cv2.putText(canvas, line, (10, y), cv2.FONT_HERSHEY_SIMPLEX, 0.7, (30,255,255), 1, cv2.LINE_AA)
        y += sizes[i][1] + 10

    # --- optional downscale before write ---
    if float(out_scale) != 1.0:
        canvas = cv2.resize(canvas, dsize=None,
                            fx=float(out_scale), fy=float(out_scale),
                            interpolation=cv2.INTER_AREA)

    # --- write to disk with chosen format / params ---
    if out_path:
        params = []
        fmt = (out_fmt or "").lower()
        if fmt in ("jpg", "jpeg"):
            params = [cv2.IMWRITE_JPEG_QUALITY, int(max(1, min(100, out_quality)))]
            if hasattr(cv2, "IMWRITE_JPEG_PROGRESSIVE"):
                params += [cv2.IMWRITE_JPEG_PROGRESSIVE, 1]
        elif fmt == "webp":
            params = [cv2.IMWRITE_WEBP_QUALITY, int(max(1, min(100, out_quality)))]
        else:  # png
            params = [cv2.IMWRITE_PNG_COMPRESSION, int(max(0, min(9, out_png_compress)))]
        cv2.imwrite(out_path, canvas, params)

    # --- optional on-screen preview ---
    if show:
        import matplotlib.pyplot as plt
        title = "Green" + ("" if not snap_on else " + Magenta") + ("" if not ribbon_on else " + Cyan") + " + Red"
        plt.figure(figsize=(12,10))
        plt.title(title)
        plt.imshow(cv2.cvtColor(canvas, cv2.COLOR_BGR2RGB))
        plt.axis('off'); plt.show()

# ---------- CSV ----------
def write_csv(csv_path, folder, img_name, metas):
    hdr = ["folder","image","rank",
           "length_px","length_core_px",
           "avg_width_px","mid_width_px","width_p95_px",
           "area_px","bend_pose","tail_faint","diam_used"]

    new = not os.path.exists(csv_path)
    with open(csv_path, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(hdr)

        for i, m in enumerate(metas, 1):
            w.writerow([folder, img_name, i,
                f"{m['length_px']:.3f}",
                f"{m.get('length_core_px',0.0):.3f}",
                f"{m['width_px']:.3f}",
                f"{m.get('width_mid_px',0.0):.3f}",
                f"{m.get('width_p95_px',0.0):.3f}",
                m["area_px"],
                m.get("bend_pose",""),
                int(bool(m.get('tail_faint', False))),
                m.get("diam_used","")])

def write_csv_nohit(csv_path, folder, img_name):
    """
    Append a single row indicating no worms were found in this image.
    Keeps the existing CSV schema unchanged.
    - rank = 0
    - numeric fields empty except area_px = 0
    - bend_pose = 'no_worm' so it's easy to filter later
    """
    hdr = ["folder","image","rank",
           "length_px","length_core_px",
           "avg_width_px","mid_width_px","width_p95_px",
           "area_px","bend_pose","tail_faint","diam_used"]

    new = not os.path.exists(csv_path)
    with open(csv_path, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(hdr)

        # blanks for numeric strings (keeps types flexible), area=0 for convenience
        w.writerow([folder, img_name, 0,
                    "", "", "", "", "",
                    0, "no_worm", "", ""])

def write_csv_screen(csv_path, folder, img_name, metas):
    """
    Per-object SCREEN diagnostics. One row per object that reached SCREEN.
    Columns:
      - frac_white: fraction of pixels within object that are >= bright_thr
      - bright_thr: global threshold derived from bright_pct
      - min_white_frac: decision threshold
      - passed: 1 if frac_white >= min_white_frac else 0
    """
    hdr = ["folder","image","rank","area_px","frac_white","bright_thr","min_white_frac","passed","diam_used"]

    new = not os.path.exists(csv_path)
    with open(csv_path, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(hdr)
        for i, m in enumerate(metas, 1):
            w.writerow([
                folder,
                img_name,
                i,
                int(m.get("area_px", 0)),
                f"{float(m.get('frac_white', 0.0)):.4f}",
                f"{float(m.get('bright_thr', 0.0)):.3f}",
                f"{float(m.get('min_white_frac', 0.0)):.4f}",
                1 if bool(m.get("passed", False)) else 0,
                m.get("diam_used","")
            ])

# ------ process image -----
def process_image(p, args, diam_list, grow_cfg, snap_cfg, rib_cfg,
                  screen_cfg, shrink_cfg, filter_cfg, bend_cfg, tail_cfg):
    base   = os.path.basename(p)
    folder = parent_folder_name(p)
    folder_tag = safe_tag(folder)
    print(f"\n=== Processing: {folder}/{base} ===")

    u8  = read_u8_gray(p)
    g01 = read_gray01(p)

    # WYSIWYG inverted visualization using pipeline's normalization
    u8_inv_vis = np.clip((1.0 - g01) * 255.0, 0, 255).astype(np.uint8)

    # choose overlay base
    base_img = u8 if args.overlay == "original" else u8_inv_vis

    print(f"Image shape: {u8.shape}  value range: [{u8.min()},{u8.max()}]")

    metas = run_pipeline(
        g01, u8, diam_list, grow_cfg, snap_cfg, rib_cfg,
        screen_cfg, shrink_cfg,
        stage_snap_on=(snap_cfg["on"] and args.screen_diagnose=='off'),
        stage_ribbon_on=(rib_cfg["on"] and args.screen_diagnose=='off'),
        diam_strategy=args.diam_strategy,
        filter_cfg=filter_cfg,
        bend_cfg=bend_cfg,
        tail_cfg=tail_cfg,
        screen_diagnose=(args.screen_diagnose=='on')
    )

    # ---- Diagnostics path: always short-circuit to diagnostics output ----
    if args.screen_diagnose == 'on':
        header = [
            "SCREEN DIAGNOSTICS MODE: pipeline stops after SCREEN",
            "detect=invert(cyto2)  grow=invert(local)  shrink=invert(dark-shell)  screen=invert(local)",
            (f"diams={args.diams}  strategy={args.diam_strategy}"),
            (f"screen: on={args.screen}  bright_pct={args.screen_bright_pct}  "
             f"min_white_frac={args.screen_min_white_frac}")
        ]

        stem = os.path.splitext(base)[0]
        ext  = args.overlay_fmt
        out_name = f"{folder_tag}_{stem}_screendiag.{ext}"
        out_path = os.path.join(args.outdir, out_name)

        overlay(
            base_img, metas, header, base, folder,
            out_path=out_path, show=args.show,
            snap_on=False, ribbon_on=False,
            out_fmt=args.overlay_fmt,
            out_quality=args.overlay_quality,
            out_png_compress=args.overlay_png_compress,
            out_scale=args.overlay_scale
        )

        if args.csv:
            write_csv_screen(args.csv, folder, base, metas)
        return

    # ---- No survivors after full pipeline? write row + optional overlay ----
    if not metas:
        print("No worms passed SCREEN/SNAP/RIBBON/FILTER for this image.")
        if args.csv:
            write_csv_nohit(args.csv, folder, base)

        # Optional: emit a simple overlay header so you still get a file out
        if args.outdir:
            header = [
                "WYSIWYG pipeline: detect=invert(cyto2) grow/shrink/screen -> snap -> ribbon",
                "NO WORMS FOUND (post-filter)",
                f"diams={args.diams}  worms={args.worms}  strategy={args.diam_strategy}",
                (f"screen: on={args.screen}  bright_pct={args.screen_bright_pct}  "
                 f"min_white_frac={args.screen_min_white_frac}"),
                (f"filter: len_px=[{args.len_min},{args.len_max}]  "
                 f"wid_px=[{args.wid_min},{args.wid_max}]"),
                f"overlay={args.overlay}"
            ]
            stem = os.path.splitext(base)[0]
            ext  = args.overlay_fmt
            out_name = f"{folder_tag}_{stem}_overlay.{ext}"
            out_path = os.path.join(args.outdir, out_name)
            overlay(
                base_img, [], header, base, folder,
                out_path=out_path, show=args.show,
                snap_on=False, ribbon_on=False,
                out_fmt=args.overlay_fmt,
                out_quality=args.overlay_quality,
                out_png_compress=args.overlay_png_compress,
                out_scale=args.overlay_scale
            )
        return

    # greedy non-overlap on FINAL masks
    chosen = []
    used = np.zeros_like(metas[0]["mask_final"], np.uint8)
    for m in metas:
        if (used & m["mask_final"]).any():
            continue
        chosen.append(m)
        used |= m["mask_final"]
        if len(chosen) >= max(1, args.worms):
            break

    best = chosen[0]
    print(
        f"WINNER -> [{folder}] {base} | "
        f"L={best['length_px']:.1f}px  W~{best['width_px']:.1f}px  "
        f"area={best['area_px']}  diam={best.get('diam_used','')}"
    )

    header = [
        "WYSIWYG pipeline:  detect=invert(cyto2)  grow=invert(local)  shrink=invert(dark-shell)",
        "        screen=invert(local) [Green]  snap=original [Magenta]  ribbon=edt [Cyan]",
        (f"diams={args.diams}  worms={args.worms}  strategy={args.diam_strategy}  "
         f"used_diam={best.get('diam_used','')}"),
        (f"grow: on={args.grow}  radius={args.grow_radius}  pct_in={args.grow_pct_in}  "
         f"min_contrast={args.grow_min_contrast}  iters={args.grow_iters}  "
         f"bg_sigma={args.grow_bg_sigma}  band_close={args.grow_band_close}"),
        (f"shrink: on={args.shrink}  shell={args.shrink_shell}  pct={args.shrink_pct}  "
         f"iters={args.shrink_iters}  close={args.shrink_close}"),
        (f"screen: on={args.screen}  bright_pct={args.screen_bright_pct}  "
         f"min_white_frac={args.screen_min_white_frac}"),
        (f"snap: on={args.snap}: in={args.snap_in}, out={args.snap_out}, smooth={args.snap_smooth}  "
         f"metric={args.snap_metric}  blur={args.snap_blur}  pref={args.snap_pref}"),
        (f"ribbon: on={args.ribbon}: rib_smooth={args.rib_smooth}  rib_even={args.rib_even}  "
         f"rib_taper={args.rib_taper}  rib_band={args.rib_band}  rib_snap={args.rib_snap}"),
        (f"ribbon: rib_snap_in={args.rib_snap_in}   rib_snap_out={args.rib_snap_out}  "
         f"snap_metric={args.rib_snap_metric}, snap_blur={args.rib_snap_blur}"),
        (f"filter: len_px=[{args.len_min},{args.len_max}]  wid_px=[{args.wid_min},{args.wid_max}]"),
        (f"bend: mode={args.bend}  snap_min_range_u={args.bend_snap_min_range_u}  snap_min_range_tight={args.bend_snap_min_range_tight}  "
         f"straight_thr={args.bend_straight_thr}"),
        (f"bend: radius_thr={args.bend_radius_thr}  smooth={args.bend_smooth}  resample={args.bend_resample}  debug={args.bend_debug}"),
        (f"bend: width_mod={args.bend_width_mod}  width_tight={args.bend_width_tight}"),
        (f"tail: on={args.tail}  max_out={args.tail_max_out}  seed_ofs={args.tail_seed_ofs}  debug={args.tail_debug}"),
        (f"overlay={args.overlay}")
    ]

    stem = os.path.splitext(base)[0]
    ext = args.overlay_fmt
    out_name = f"{folder_tag}_{stem}_overlay.{ext}"
    out_path = os.path.join(args.outdir, out_name)

    overlay(
        base_img, chosen, header, base, folder,
        out_path=out_path, show=args.show,
        snap_on=snap_cfg["on"], ribbon_on=rib_cfg["on"],
        out_fmt=args.overlay_fmt,
        out_quality=args.overlay_quality,
        out_png_compress=args.overlay_png_compress,
        out_scale=args.overlay_scale
    )

    if args.csv:
        write_csv(args.csv, folder, base, chosen)

# ---------- main ----------
def main():
    ap = argparse.ArgumentParser(
        prog="worm_measure_cellpose.py",
        description=(
            "[GROW] -> [SHRINK] -> [SCREEN] -> [SNAP] -> [RIBBON] -> skeleton (all optional toggles).\n\n"
            ">>> SPECIAL REQUIREMENT <<<\n"
            "cellpose v2.2.2 with Python 3.9.23."
        ),
        formatter_class=SmartFormatter
    )

    # I/O
    io = ap.add_argument_group("I/O")
    io.add_argument("-i", "--image", action="append", default=[],
                    help="Repeatable. Add one or more specific image paths. Ex: -i a.jpg -i b.png")
    io.add_argument("-g", "--glob", action="append", default=[],
                    help="Repeatable glob pattern. Supports ** recursion. Ex: -g 'imgs/*.jpg' -g 'more/**/*.png'")
    io.add_argument("--list",
                    help="Text file with one image path per line (blank lines and lines starting with # are ignored).")
    io.add_argument("--outdir", default="./out", help="Output directory.")
    io.add_argument("--csv", help="Append results to this CSV file.")
    io.add_argument("--show", action="store_true", help="Show overlay window after each image.")
    io.add_argument("--overlay", choices=["original","invert"], default="original",
                    help="Which image to draw the overlay on (original = default).")
    io.add_argument("--overlay-fmt", choices=["jpg","png","webp"], default="jpg",
                    help="Image format for overlays.")
    io.add_argument("--overlay-quality", type=int, default=85,
                    help="Quality for JPG/WEBP (1–100). Ignored for PNG.")
    io.add_argument("--overlay-png-compress", type=int, default=9,
                    help="PNG compression level (0=none .. 9=max).")
    io.add_argument("--overlay-scale", type=float, default=1.0,
                    help="Resize overlays by this factor before saving (e.g., 0.5 halves width/height).")

    # Detect (Cellpose on inverted)
    det = ap.add_argument_group("Detect (Cellpose on INVERTED image).  Output in overlay is Green.")
    det.add_argument("--diams", default="60,70,80,90,100,50",
                     help="Comma-separated diameters. 60,70,80 L4-optimized; smaller may pick eggs/younger larvae.")
    det.add_argument("--diam-strategy", choices=["firsthit","all"], default="firsthit",
                     help="'firsthit' stops at first diameter that finds objects; 'all' tries all.")
    det.add_argument("--worms", type=int, default=10,
                     help="How many worms to keep (greedy non-overlap on final masks).")

    # Grow (inverted)
    grow = ap.add_argument_group("Grow (INVERTED image)")
    grow.add_argument("--grow", choices=["on","off"], default="on",
                      help="Grow worm area by adding bright regions (local geodesic).  Output in overlay is Green.")
    grow.add_argument("--grow-radius", type=int, default=14)
    grow.add_argument("--grow-pct-in", type=float, default=95.0)
    grow.add_argument("--grow-min-contrast", type=float, default=2.0)
    grow.add_argument("--grow-iters", type=int, default=15)
    grow.add_argument("--grow-bg-sigma", type=float, default=35.0)
    grow.add_argument("--grow-band-close", type=int, default=10)

    # Shrink (inverted)
    shrink = ap.add_argument_group("Shrink (INVERTED image)")
    shrink.add_argument("--shrink", choices=["on","off"], default="on",
                        help="Remove dark boundary-connected shell after grow.  Output in overlay is Green.")
    shrink.add_argument("--shrink-shell", type=int, default=10)
    shrink.add_argument("--shrink-pct", type=float, default=20.0)
    shrink.add_argument("--shrink-iters", type=int, default=6)
    shrink.add_argument("--shrink-close", type=int, default=7)

    # Screen (inverted)
    screen = ap.add_argument_group("Screen (INVERTED image)")
    screen.add_argument("--screen", choices=["on","off"], default="on",
                        help="Reject dim objects using global bright percentile.")
    screen.add_argument("--screen-bright-pct", type=float, default=90.0)
    screen.add_argument("--screen-min-white-frac", type=float, default=0.75)

    # Screen diagnostics
    scrd = ap.add_argument_group("Screen diagnostics")
    scrd.add_argument("--screen-diagnose", choices=["off","on"], default="off",
                    help="Stop after SCREEN and emit per-object scores and overlays for debugging.")

    # Snap (original)
    snap = ap.add_argument_group("Snap (ORIGINAL image)")
    snap.add_argument("--snap", choices=["on","off"], default="on",
                      help="Snap from green mask to darker rim on the original image. Output in overlay is Magenta.")
    snap.add_argument("--snap-in", type=int, default=7)
    snap.add_argument("--snap-out", type=int, default=7)
    snap.add_argument("--snap-smooth", type=int, default=13)
    snap.add_argument("--snap-metric", choices=["valley","mingrad","min"], default="mingrad")
    snap.add_argument("--snap-gradthr", type=float, default=6.0)
    snap.add_argument("--snap-blur", type=float, default=1.5)
    snap.add_argument("--snap-pref", choices=["auto","inside","outside"], default="auto")

    # Ribbon (original; from magenta)
    rib = ap.add_argument_group("Ribbon (ORIGINAL image)")
    rib.add_argument("--ribbon", choices=["on","off"], default="on",
                     help="Width-regularized ribbon from magenta (optionally re-snapped). Output in overlay is Cyan.")
    rib.add_argument("--rib-smooth", type=int, default=19)
    rib.add_argument("--rib-even", type=float, default=0.7)
    rib.add_argument("--rib-taper", type=int, default=40)
    rib.add_argument("--rib-band", type=int, default=4)
    rib.add_argument("--rib-snap", choices=["on","off"], default="on")
    rib.add_argument("--rib-snap-in", type=int, default=4)
    rib.add_argument("--rib-snap-out", type=int, default=4)
    rib.add_argument("--rib-snap-metric", choices=["valley","mingrad","min"], default="valley")
    rib.add_argument("--rib-snap-blur", type=float, default=1.0)

    # Filter (final metrics)
    filt = ap.add_argument_group("Filter (by FINAL skeleton metrics)")
    filt.add_argument("--len-min", type=float, default=100.0,
                      help="Reject objects shorter than this length (px).")
    filt.add_argument("--len-max", type=float, default=350.0,
                      help="Reject objects longer than this length (px).")
    filt.add_argument("--wid-min", type=float, default=5.0,
                      help="Reject objects narrower than this width (px).")
    filt.add_argument("--wid-max", type=float, default=25.0,
                      help="Reject objects wider than this width (px).")

    # Adaptive U-turn tuning (SNAP-only)
    bend = ap.add_argument_group("Bend adaptation")
    bend.add_argument("--bend", choices=["off","on"], default="on",
                      help="Per-object SNAP tweaks for bent worms.")
    bend.add_argument("--bend-snap-min-range-u", type=int, default=7,
                      help="Minimum SNAP rin/rout for 'u' worms.")
    bend.add_argument("--bend-snap-min-range-tight", type=int, default=7,
                      help="Minimum SNAP rin/rout for 'tight_u' worms.")
    bend.add_argument("--bend-straight-thr", type=float, default=0.30)
    bend.add_argument("--bend-radius-thr",  type=float, default=10.0)
    bend.add_argument("--bend-width-mod",   type=float, default=0.85,
                      help="Width factor for moderate-U radius floor (set 0 to disable).")
    bend.add_argument("--bend-width-tight", type=float, default=0.85,
                      help="Width factor for tight-U radius floor (set 0 to disable).")
    bend.add_argument("--bend-smooth",      type=int,   default=15,
                      help="Savitzky-Golay window for bend skeleton smoothing.")
    bend.add_argument("--bend-resample",    type=float, default=2.0,
                      help="Resample spacing (px) for bend skeleton before curvature; 0=off.")
    bend.add_argument("--bend-debug", action="store_true")

    tail = ap.add_argument_group("Tail extension (experimental)")
    tail.add_argument("--tail", choices=["off","on"], default="off",
                    help="Try to extend the thinner endpoint slightly before ribbon.")
    tail.add_argument("--tail-max-out", type=int, default=14,
                    help="Max outward snap search (pixels) for the tiny tail seed.")
    tail.add_argument("--tail-seed-ofs", type=int, default=3,
                    help="How far beyond the endpoint to place the seed (pixels).")
    tail.add_argument("--tail-debug", action="store_true")

    args = ap.parse_args()

    # -------- gather paths --------
    paths = []
    if args.image:
        for p in args.image:
            p = os.path.expanduser(os.path.expandvars(p))
            paths.append(p)

    if args.glob:
        for pat in args.glob:
            pat = os.path.expanduser(os.path.expandvars(pat))
            paths.extend(sorted(glob.glob(pat, recursive=True)))

    if args.list:
        with open(args.list, "r") as fh:
            for line in fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                s = os.path.expanduser(os.path.expandvars(s))
                paths.append(s)

    # (optional) normalize:
    paths = [os.path.abspath(p) for p in dict.fromkeys(paths)]

    if not paths:
        print("Give at least one -i/--image, -g/--glob, or --list"); sys.exit(1)

    os.makedirs(args.outdir, exist_ok=True)

    # ---- configs (compact & grouped) ---------------------------------------------
    on = lambda s: s == "on"

    diam_list = [int(x) for x in args.diams.split(",") if x.strip()]

    grow_cfg = {
        "on":           on(args.grow),
        "radius":       args.grow_radius,
        "pct_in":       args.grow_pct_in,
        "min_contrast": args.grow_min_contrast,
        "bg_sigma":     args.grow_bg_sigma,
        "band_close":   args.grow_band_close,
        "iters":        args.grow_iters,
    }

    shrink_cfg = {
        "on":    on(args.shrink),
        "shell": args.shrink_shell,
        "pct":   args.shrink_pct,
        "iters": args.shrink_iters,
        "close": args.shrink_close,
    }

    screen_cfg = {
        "on":             on(args.screen),
        "bright_pct":     args.screen_bright_pct,
        "min_white_frac": args.screen_min_white_frac,
    }

    snap_cfg = {
        "on":      on(args.snap),
        "rin":     args.snap_in,
        "rout":    args.snap_out,
        "smooth":  args.snap_smooth,
        "metric":  args.snap_metric,
        "grad_thr":args.snap_gradthr,
        "blur":    args.snap_blur,
        "pref":    args.snap_pref,
    }

    rib_cfg = {
        "on":         on(args.ribbon),
        "smooth_pts": args.rib_smooth,
        "even":       args.rib_even,
        "taper_px":   args.rib_taper,
        "band_px":    args.rib_band,
        "snap":       args.rib_snap,
        "snap_in":    args.rib_snap_in,
        "snap_out":   args.rib_snap_out,
        "snap_metric":args.rib_snap_metric,
        "snap_blur":  args.rib_snap_blur,
    }

    bend_cfg = {
        "mode":                  args.bend,
        "straight_thr":          args.bend_straight_thr,
        "radius_thr":            args.bend_radius_thr,
        "wfac_mod":              args.bend_width_mod,
        "wfac_tight":            args.bend_width_tight,
        "smooth":                args.bend_smooth,
        "resample":              args.bend_resample,
        "debug":                 args.bend_debug,
        "snap_min_range_u":      args.bend_snap_min_range_u,
        "snap_min_range_tight":  args.bend_snap_min_range_tight,
    }

    tail_cfg = {
        "on":       (args.tail == "on"),
        "max_out":  args.tail_max_out,
        "seed_ofs": args.tail_seed_ofs,
        "debug":    args.tail_debug,
    }

    filter_cfg = {
        "len_min": args.len_min,
        "len_max": args.len_max,
        "wid_min": args.wid_min,
        "wid_max": args.wid_max,
    }

    # -------- process --------
    for p in paths:
        process_image(
            p, args, diam_list, grow_cfg, snap_cfg, rib_cfg,
            screen_cfg, shrink_cfg, filter_cfg, bend_cfg, tail_cfg
        )

if __name__ == "__main__":
    main()
