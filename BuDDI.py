#!/usr/bin/env python3
"""
BuDDI - Bud and Duct Detection and Identification
=================================================
BuDDI.py v7.2.0

Measures ductal branching in carmine-stained mammary gland whole mounts and reports
TWO READOUTS:

  READOUT 1  BRANCH POINTS  - every place the ductal tree branches:
             each junction where a duct divides  +  each place a bud leaves a duct.
             Junctions where two ducts only CROSS OVER each other in the whole mount
             are detected and NOT counted. Reported per gland and per mm2 of
             branched area.
  READOUT 2  BRANCH TYPES   - every piece of the tree is classified as a BUD, a
             TERTIARY BRANCH or an OTHER BRANCH, then counted and measured.

Two modes, which differ only in how the lymph node is detected and masked:
  non-pregnancy mode  a large region that is dark in the GREEN channel
  pregnancy mode      the same, and the region must also contain a core that is dark in
                      the RED channel, so dense purple alveolar / ductal epithelium is not
                      masked as lymph node
The mode is set per sample by the "pregnant" column of the sample key, or with --pregnant.

Both readouts share the same first steps:
  1  brightfield image (pixel size in um per pixel from the sample key or --um-per-px)
  2  ducts detected from stain density (green-channel optical density, local
     background removed, hysteresis threshold, faint ducts recovered with a ridge
     filter, gaps bridged); the lymph node is masked
  3  duct outline thinned to a one-pixel centre-line and turned into a network of
     segments joined at junctions; tiny spurs and loops cleaned up
  4  buds identified (below), then the two readouts are taken.

Definitions
-----------------------------------------------------------------------
* BUD       - a small terminal protrusion that sticks out of the duct it sits on
              by >= MIN_BUD_UM and <= MAX_BUD_UM (measured from the outer wall of
              the parent duct to the bud tip; defaults 28-225 um). Where a branch
              ends in a fork of two short arms, the straighter arm continues the
              branch and the other arm is a bud.
* TERTIARY  - once buds are removed, every remaining terminal ductal branch
              (tip -> first branch point) up to MAX_TERTIARY_UM long (default
              1200 um), whose free tip lies inside the image (not at the image edge
              or the lymph node).
* OTHER     - every remaining stretch of duct: the centre-line between two branch
              points, plus terminal branches longer than MAX_TERTIARY_UM, plus
              terminal branches whose tip is cut off at the image edge or the lymph
              node (their true end cannot be seen).
* TOTAL EPITHELIAL TREE LENGTH = tertiary + other + buds
              (centre-line length).
* BRANCH POINT = duct junction (3 or more segments meet, buds removed) that is not
              a crossing, plus one per bud (where it leaves its duct).
* CROSSING  - a junction whose shape shows two ducts passing over each other:
              (a) four arms forming two near-straight lines (an X), (b) two 3-way
              junctions a short distance apart whose four outer arms form an X, or
              (c) two ducts running together for a short stretch (up to
              CROSS_OVERLAP_UM) and splaying apart at both ends.
No primary/secondary hierarchy is attempted.

Inputs
------
  REQUIRED
    images          brightfield RGB TIFFs (.tif/.tiff, uncompressed or LZW), 8 bits per channel,
                    one gland per file, named <ID>.tif (a leading "#" and a " stitched cropped"
                    suffix are ignored). All images in one run share a pixel size and a mode.
    pixel size      um per pixel, measured for your microscope and camera: column 1 of the key,
                    or --um-per-px without a key. Every rule is a physical size, so it changes
                    the counts as well as every length, area and density.
    pregnancy mode  yes / no: the key's "pregnant" column, or --pregnant, or (interactive runs
                    only) answered when asked.
  SAMPLE KEY (required for Step01_setup.py; optional when running BuDDI.py directly)
    Tab-separated text with a header row, one row per image.
      column 1   REQUIRED  pixel size in um per pixel, e.g. 2.61 (any header name)
      column 2   REQUIRED  ID matching the image file name, e.g. 101 for 101.tif (any header name);
                           IDs must be unique; rows with a blank ID are ignored
      pregnant   OPTIONAL  yes / no for every sample (also y/n, true/false, 1/0); sets the mode
      others     OPTIONAL  any columns (genotype, age, group, ...), copied into every output table;
                           the column named with --group-col is used for the group report
    Reserved column names: gland, batch, um_per_px, image_file, pregnancy_mode.
    Images not in the key are skipped; key IDs with no image are reported.

Usage (BuDDI: normally via Step01_setup.py + Step02_run_BuDDI.sh)
-----
    python BuDDI.py --file-list images.txt --key key.tsv --group-col group --out results --workers 8
    python BuDDI.py --merge results_batchA results_batchB --out combined

Without a key, give the pixel size and the mode on the command line (interactive runs ask
for them if they are missing):
    python BuDDI.py *.tif --um-per-px 2.14 --pregnant no --out results
    python BuDDI.py *.tif --um-per-px 2.61 --pregnant no --groups groups.csv --out results

Options
    --key              sample key TSV (see Inputs)
    --file-list        text file with one image path per line (instead of listing images)
    --um-per-px        pixel size in um per pixel (required without a key; with a key it must match)
    --pregnant         yes | no  (pregnancy or non-pregnancy mode).
                       Required unless the key has a "pregnant" column (interactive runs ask).
    --group-col        key column used for the group report (optional)
    --min-bud-um       smallest protrusion counted as a bud (default 28)
    --max-bud-um       largest protrusion counted as a bud (default 225)
    --max-tertiary-um  longest terminal branch counted as a tertiary (default 1200)
    --workers          glands analysed in parallel (default 1; each needs ~3 GB RAM)
    --groups           alternative to --group-col: CSV with columns  gland,group  (gland = the
                       ID from the file name). Adds a group figure and a
                       group statistics workbook for both readouts. Groups are plotted
                       in the order they first appear in the CSV. Glands not in the
                       CSV are analysed but left out of the group report.
    --sensitivity      re-run counts over a grid of bud thresholds (slower)

Outputs (in --out)
    BuDDI_results.xlsx         Summary (both readouts, per gland), Sample key, Lengths,
                                   Branch points, Tertiaries, Buds, Other branches,
                                   Sensitivity (with --sensitivity), Parameters, Provenance
    BuDDI_per_gland.tsv, BuDDI_tertiaries.tsv, BuDDI_buds.tsv, BuDDI_other_branches.tsv,
    BuDDI_branch_points.tsv        tidy tables (key columns first) for statistics
    BuDDI_provenance.json          versions, command, input file MD5s
    BuDDI_<name>_overlay.tif         READOUT 2 overlay: red = tertiary, blue = other
                                   branch, yellow = bud on a tertiary, orange = bud on
                                   an other branch
    BuDDI_<name>_branchpoints.tif    READOUT 1 overlay: black circle = duct junction,
                                   small black dot = bud origin, red X = crossing
                                   (not counted), grey outline = branched area
    *_preview.jpg                  1/3-size JPEG previews (full-size overlays are lossless TIFF)
    BuDDI_group_report.png/.pdf    (with --group-col or --groups) both readouts by group
    BuDDI_group_stats.xlsx         (with --group-col or --groups) group means, SEM, tests

Requires: numpy scipy scikit-image opencv-python-headless tifffile networkx pandas openpyxl
          pillow (LZW TIFFs) matplotlib (group report). Pinned in environment.yml.
"""
import argparse
import hashlib
import json
import os
import platform
import re
import sys
import time

# one thread per worker: parallelism comes from --workers, so SLURM CPUs are not oversubscribed
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import cv2
import networkx as nx
import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from skimage.filters import apply_hysteresis_threshold
from skimage.morphology import skeletonize

cv2.setNumThreads(1)

BUDDI_VERSION = '7.2.0'

# --------------------------------------------------------------------------
# Parameters (all lengths in micrometres; converted with --um-per-px)
# --------------------------------------------------------------------------
PARAMS = dict(
    um_per_px=2.61,
    # segmentation
    blur_um=3.9,            # light denoise
    bg_disk_um=159.0,       # background disk, wider than the widest duct
    thr_low=0.14,           # green optical density above local background (hysteresis low)
    thr_high=0.24,          # ... hysteresis high
    thr_faint=0.08,         # weaker signal accepted where tube-shaped and connected to a duct
    faint_min_len_um=100.0, # a faint addition must be at least this long to count as duct
    ridge_min=0.02,         # minimum tube-ness for that faint signal
    crossing_look_um=60.0,  # how far along each arm the direction is measured at a junction
    crossing_max_bend_deg=35.0,  # a crossing duct must run straight through to within this angle
    bridge_um=150.0,        # duct fragments this close to another duct are joined to it
    min_object_um2=2700.0,  # isolated specks smaller than this are dropped
    lymph_node_od=0.75,     # raw green OD marking the lymph node
    lymph_node_red_od=0.55, # pregnancy mode: lymph node must also be dark in the red channel (dense purple epithelium is not)
    lymph_node_min_mm2=0.27,
    lymph_node_pad_um=65.0,
    # bud / tertiary classification
    min_bud_um=28.0,
    max_bud_um=225.0,
    max_tertiary_um=1200.0, # terminal branches longer than this are long ducts (other), not tertiaries
    tertiary_free_tip=True, # at a tip fork the straighter arm continues the branch (every tertiary ends in a free tip)
    continue_deg=35.0,      # short arm within this angle of the incoming duct = end of that branch
    continue_gap_deg=25.0,  # ... and at least this much straighter than the other arm(s)
    edge_margin_um=31.0,    # terminal branches whose tip is this close to the image edge / lymph node -> other
    branched_area_close_um=1000.0,  # gap-closing used to outline the branched region
    tissue_od=0.03,         # green OD separating fat pad from empty slide
    # branch points: crossing detection
    cross_arm_um=70.0,      # how far along each arm its direction is measured
    cross_near_um=75.0,     # two 3-way junctions closer than this can be one split crossing
    cross_straight_deg=35.0,  # each line through a crossing must be straight to within this angle
    cross_overlap_um=400.0, # two ducts running together for up to this far, then splaying apart = crossing
    cross_outward_deg=120.0,  # ... where both outer arms at each end point away from the shared stretch
)

RED, YEL, ORANGE, CYAN, BLUE = (230, 30, 30), (255, 225, 0), (255, 130, 0), (0, 170, 255), (50, 110, 235)

def px(um, p):
    return um / p['um_per_px']

def odd(n):
    n = int(round(n))
    return n if n % 2 else n + 1

def disk(d):
    return cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (d, d))

def label_sizes(mask):
    lab, n = ndi.label(mask, structure=np.ones((3, 3)))
    sizes = np.bincount(lab.ravel())
    sizes[0] = 0
    return lab, sizes

def remove_small(mask, min_px):
    lab, sizes = label_sizes(mask)
    return (sizes >= min_px)[lab]

def fill_small_holes(mask, max_px):
    lab, sizes = label_sizes(~mask)
    border = np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])
    small = sizes <= max_px
    small[border] = False
    small[0] = False
    return mask | small[lab]

# --------------------------------------------------------------------------
# 1. Segmentation
# --------------------------------------------------------------------------
def optical_density(ch):
    return -np.log10(np.clip(ch.astype(np.float32), 1, 255) / 255.0)

def ridge_filter(img, p, tile=1024, pad=48):
    """Tube-ness (Sato filter, bright ridges) computed tile by tile to limit memory."""
    from skimage.filters import sato
    sig = [px(s, p) for s in (5.2, 7.8, 10.4, 13.0)]   # duct radii ~5-13 um
    out = np.zeros(img.shape, np.float32)
    H, W = img.shape
    for y in range(0, H, tile):
        for x in range(0, W, tile):
            ya, xa = max(0, y - pad), max(0, x - pad)
            yb, xb = min(H, y + tile + pad), min(W, x + tile + pad)
            r = sato(img[ya:yb, xa:xb].astype(np.float32), sigmas=sig, black_ridges=False)
            out[y:min(H, y + tile), x:min(W, x + tile)] = r[y - ya:y - ya + min(tile, H - y), x - xa:x - xa + min(tile, W - x)]
    return out

def bridge_gaps(m, p):
    """Join duct fragments to the nearest other duct when the gap is short
    (faint stretches of duct that dropped below threshold)."""
    R = int(round(px(p['bridge_um'], p)))
    lab, n = ndi.label(m, structure=np.ones((3, 3)))
    if n < 2:
        return m
    out = m.copy()
    sizes = np.bincount(lab.ravel())
    objs = ndi.find_objects(lab)
    order = np.argsort(sizes[1:])  # smallest first
    th = max(4, int(round(px(10, p))))
    H, W = m.shape
    for i in order:
        k = i + 1
        sl = objs[i]
        if sl is None:
            continue
        y0, y1 = max(0, sl[0].start - R), min(H, sl[0].stop + R)
        x0, x1 = max(0, sl[1].start - R), min(W, sl[1].stop + R)
        L = lab[y0:y1, x0:x1]
        comp = L == k
        others = (L > 0) & ~comp
        if not others.any():
            continue
        d, (iy, ix) = ndi.distance_transform_edt(~others, return_indices=True)
        dd = np.where(comp, d, np.inf)
        j = np.unravel_index(np.argmin(dd), dd.shape)
        if dd[j] > R:
            continue
        a = (int(j[1]) + x0, int(j[0]) + y0)
        b = (int(ix[j]) + x0, int(iy[j]) + y0)
        tmp = np.zeros((H, W), np.uint8)
        cv2.line(tmp, a, b, 1, th)
        out |= tmp.astype(bool)
    return out

def segment(rgb, p):
    g = cv2.GaussianBlur(optical_density(rgb[..., 1]), (0, 0), px(p['blur_um'], p))
    tophat = g - cv2.morphologyEx(g, cv2.MORPH_OPEN, disk(odd(px(p['bg_disk_um'], p))))
    m = apply_hysteresis_threshold(tophat, p['thr_low'], p['thr_high'])
    # faint, thin ducts (e.g. at the periphery of a lightly stained gland): accept
    # weaker signal, but only where it is tube-shaped and joins a confident duct
    ridge = ridge_filter(tophat, p)
    faint = np.where(ridge > p['ridge_min'], tophat, 0)
    added = apply_hysteresis_threshold(np.maximum(faint, tophat * m), p['thr_faint'], p['thr_high']) & ~m
    # keep only long, thin additions (a faint duct), not bumps on existing ducts or fat-cell edges
    added = cv2.morphologyEx(added.astype(np.uint8), cv2.MORPH_OPEN, disk(3)).astype(bool)
    lab, n = ndi.label(added, structure=np.ones((3, 3)))
    if n:
        sk_len = np.bincount(lab[skeletonize(added)], minlength=n + 1)
        keep = sk_len >= px(p['faint_min_len_um'], p)
        keep[0] = False
        m |= keep[lab]
    m = cv2.morphologyEx(m.astype(np.uint8), cv2.MORPH_OPEN, disk(3)).astype(bool)
    m = fill_small_holes(m, 60)

    # lymph node = very dark, very large blob
    gs = cv2.GaussianBlur(optical_density(rgb[..., 1]), (0, 0), px(21, p))
    min_ln = p['lymph_node_min_mm2'] * 1e6 / p['um_per_px'] ** 2
    # Pregnancy mode: the lymph node is dark in the red channel too (grey-black), whereas densely
    # stained epithelium is purple (red passes). This stops dark, dense ductal areas
    # in heavily stained or dimly lit images being masked as lymph node.
    # The red-channel rule is applied in PREGNANCY MODE only; non-pregnancy mode uses the
    # green channel only.
    if p.get('pregnancy_mode', True):
        rs = cv2.GaussianBlur(optical_density(rgb[..., 0]), (0, 0), px(21, p))
        core = remove_small((gs > p['lymph_node_od']) & (rs > p.get('lymph_node_red_od', 0.55)),
                            0.05 * 1e6 / p['um_per_px'] ** 2)
        near = cv2.dilate(core.astype(np.uint8), disk(odd(2 * px(300, p)))).astype(bool)
        ln = remove_small((gs > p['lymph_node_od']) & near, min_ln)
    else:
        ln = remove_small(gs > p['lymph_node_od'], min_ln)   # non-pregnancy mode
    if ln.any():
        ln = ndi.binary_fill_holes(ln)
        ln = cv2.morphologyEx(ln.astype(np.uint8), cv2.MORPH_OPEN, disk(odd(px(159, p)))).astype(bool)
        ln = cv2.dilate(ln.astype(np.uint8), disk(odd(2 * px(p['lymph_node_pad_um'], p)))).astype(bool)
    m &= ~ln
    m = remove_small(m, p['min_object_um2'] / p['um_per_px'] ** 2)
    # smooth outline so the skeleton has fewer noise spurs
    m = cv2.GaussianBlur(m.astype(np.float32), (0, 0), 1.0) > 0.5
    m = fill_small_holes(m, 200)
    for _ in range(4):   # repeat: a fragment first joined to another fragment can then reach the tree
        m2 = bridge_gaps(m, p)
        if (m2 != m).sum() == 0:
            break
        m = m2
    return m, ln

def branched_area(mask, ln, rgb, p):
    """Region of the gland that has branches: the ductal tree with gaps smaller
    than branched_area_close_um closed, limited to tissue and excluding the lymph node."""
    f = 4
    small = cv2.resize(mask.astype(np.uint8), (mask.shape[1] // f, mask.shape[0] // f),
                       interpolation=cv2.INTER_AREA) > 0
    d = odd(px(p['branched_area_close_um'], p) / f)
    pad = d
    sp = np.pad(small, pad).astype(np.uint8)
    cl = cv2.morphologyEx(sp, cv2.MORPH_CLOSE, disk(d))[pad:-pad, pad:-pad].astype(bool)
    cl = ndi.binary_fill_holes(cl)
    terr = cv2.resize(cl.astype(np.uint8), (mask.shape[1], mask.shape[0]),
                      interpolation=cv2.INTER_NEAREST).astype(bool)
    tissue = cv2.GaussianBlur(optical_density(rgb[..., 1]), (0, 0), px(26, p)) > p['tissue_od']
    tissue = ndi.binary_fill_holes(tissue)
    return terr & ~ln & tissue

# --------------------------------------------------------------------------
# 2. Skeleton graph
# --------------------------------------------------------------------------
OFFS = np.array([(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)])

def path_length(path):
    if len(path) < 2:
        return 0.0
    d = np.diff(path.astype(float), axis=0)
    return float(np.sqrt((d ** 2).sum(1)).sum())

def build_graph(skel):
    H, W = skel.shape
    ys, xs = np.nonzero(skel)
    N = len(ys)
    idx = -np.ones((H + 2, W + 2), np.int64)
    idx[ys + 1, xs + 1] = np.arange(N)
    nb = np.stack([idx[ys + 1 + dy, xs + 1 + dx] for dy, dx in OFFS], 1)
    for k, (dy, dx) in enumerate(OFFS):  # drop diagonal links that duplicate a 4-path
        if dy and dx:
            red = (idx[ys + 1 + dy, xs + 1] >= 0) | (idx[ys + 1, xs + 1 + dx] >= 0)
            nb[red, k] = -1
    deg = (nb >= 0).sum(1)
    isj = deg >= 3
    jmask = np.zeros((H, W), bool)
    jmask[ys[isj], xs[isj]] = True
    jlab, nj = ndi.label(jmask, structure=np.ones((3, 3)))
    node_of = -np.ones(N, np.int64)
    node_of[isj] = jlab[ys[isj], xs[isj]] - 1
    ise = deg == 1
    node_of[ise] = nj + np.arange(ise.sum())

    G = nx.MultiGraph()
    for pix in np.nonzero(node_of >= 0)[0]:
        n = int(node_of[pix])
        if n not in G:
            G.add_node(n, py=[], buds=[])
        G.nodes[n]['py'].append(pix)
    for n in G.nodes:
        q = np.array(G.nodes[n].pop('py'))
        G.nodes[n]['y'] = float(ys[q].mean())
        G.nodes[n]['x'] = float(xs[q].mean())

    visited = np.zeros(N, bool)
    for start in np.nonzero(node_of >= 0)[0]:
        n0 = node_of[start]
        for nxt in nb[start]:
            if nxt < 0 or node_of[nxt] == n0:
                continue
            if node_of[nxt] >= 0:
                n1 = node_of[nxt]
                if n0 < n1:
                    path = np.array([[ys[start], xs[start]], [ys[nxt], xs[nxt]]])
                    G.add_edge(int(n0), int(n1), path=path, length=path_length(path), buds=[])
                continue
            if visited[nxt]:
                continue
            chain = [start, nxt]
            visited[nxt] = True
            prev, cur, ok = start, nxt, True
            while True:
                cand = [q for q in nb[cur] if q >= 0 and q != prev]
                if not cand:
                    ok = False
                    break
                q = cand[0]
                if node_of[q] >= 0:
                    chain.append(q)
                    break
                if visited[q]:
                    ok = False
                    break
                visited[q] = True
                chain.append(q)
                prev, cur = cur, q
            if not ok:
                continue
            n1 = node_of[chain[-1]]
            if n1 == n0 and len(chain) < 6:
                continue
            path = np.stack([ys[chain], xs[chain]], 1)
            G.add_edge(int(n0), int(n1), path=path, length=path_length(path), buds=[])
    G.remove_nodes_from([n for n in list(G.nodes) if G.degree(n) == 0])
    return G

def other(e, n):
    return e[1] if e[0] == n else e[0]

def oriented_path(G, u, v, k, from_node):
    path = G.edges[u, v, k]['path']
    fy, fx = G.nodes[from_node]['y'], G.nodes[from_node]['x']
    d0 = (path[0, 0] - fy) ** 2 + (path[0, 1] - fx) ** 2
    d1 = (path[-1, 0] - fy) ** 2 + (path[-1, 1] - fx) ** 2
    return path if d0 <= d1 else path[::-1]

def rad_at(dt, G, n):
    return float(dt[int(round(G.nodes[n]['y'])), int(round(G.nodes[n]['x']))])

def merge_degree2(G, n):
    if n not in G or G.degree(n) != 2:
        return
    es = list(G.edges(n, keys=True, data=True))
    if len(es) != 2:
        return
    (a, b, k1, d1), (c, d, k2, d2) = es
    o1, o2 = other((a, b), n), other((c, d), n)
    if o1 == n or o2 == n:
        return
    path = np.concatenate([oriented_path(G, a, b, k1, o1), oriented_path(G, c, d, k2, n)], 0)
    buds = list(d1['buds']) + list(d2['buds']) + list(G.nodes[n]['buds'])
    G.remove_node(n)
    G.add_edge(o1, o2, path=path, length=path_length(path), buds=buds)

def contract_short(G, dt):
    """Fuse junction pairs joined by an edge shorter than the local duct radius."""
    changed = True
    while changed:
        changed = False
        for u, v, k, d in list(G.edges(keys=True, data=True)):
            if u == v or u not in G or v not in G or not G.has_edge(u, v, k):
                continue
            if G.degree(u) < 3 or G.degree(v) < 3:
                continue
            ru, rv = rad_at(dt, G, u), rad_at(dt, G, v)
            if d['length'] > max(3.0, ru, rv):
                continue
            G.remove_edge(u, v, k)
            for a, b, kk, dd in list(G.edges(v, keys=True, data=True)):
                w = other((a, b), v)
                G.add_edge(u, u if w == v else w, **dd)
            G.nodes[u]['buds'] = list(G.nodes[u]['buds']) + list(G.nodes[v]['buds'])
            G.remove_node(v)
            for a, b, kk, dd in list(G.edges(u, keys=True, data=True)):
                if a == b and dd['length'] < 4 * max(3.0, ru, rv):
                    G.remove_edge(a, b, kk)
            changed = True

def drop_small_loops(G, dt):
    for a, b, k, d in list(G.edges(keys=True, data=True)):
        if a == b and d['length'] < 4 * max(3.0, rad_at(dt, G, a)):
            G.remove_edge(a, b, k)

def terminal_edges(G):
    out = []
    for u, v, k in G.edges(keys=True):
        if u == v:
            continue
        du, dv = G.degree(u), G.degree(v)
        if du == 1 and dv >= 2:
            out.append((v, u, k))
        elif dv == 1 and du >= 2:
            out.append((u, v, k))
    return out

def tidy(G, dt):
    drop_small_loops(G, dt)
    for n in [n for n in list(G.nodes) if n in G and G.degree(n) == 2]:
        merge_degree2(G, n)
    contract_short(G, dt)
    for n in [n for n in list(G.nodes) if n in G and G.degree(n) == 2]:
        merge_degree2(G, n)

# --------------------------------------------------------------------------
# 3. Protrusion of a terminal spur beyond the duct it sits on
# --------------------------------------------------------------------------
def disk_union(seed, rad):
    out = np.zeros(seed.shape, np.uint8)
    ri = np.ceil(rad).astype(int)
    for r in np.unique(ri[seed]):
        sel = (seed & (ri == r)).astype(np.uint8)
        out |= cv2.dilate(sel, disk(2 * r + 1))
    return out.astype(bool)

def point_at(path, s):
    d = np.sqrt((np.diff(path.astype(float), axis=0) ** 2).sum(1))
    cum = np.r_[0, np.cumsum(d)]
    return path[min(np.searchsorted(cum, s), len(path) - 1)].astype(float)

def parent_radius(G, base, tip, key, dt, p):
    lo, hi = px(16, p), px(104, p)
    rads = []
    for u, v, k in G.edges(base, keys=True):
        if k == key and {u, v} == {base, tip}:
            continue
        path = oriented_path(G, u, v, k, base)
        cum = np.r_[0, np.cumsum(np.sqrt((np.diff(path.astype(float), axis=0) ** 2).sum(1)))]
        sel = (cum >= lo) & (cum <= hi)
        if sel.sum() >= 3:
            rads.append(dt[path[sel, 0], path[sel, 1]])
    return float(np.median(np.concatenate(rads))) if rads else rad_at(dt, G, base)

def protrusions(G, dt, ms, p, cache):
    """(base, tip, key, protrusion_px, area_px) for every terminal spur.
    Protrusion = how far the spur's tissue extends beyond the reconstructed tube
    of the duct(s) it sits on."""
    H, W = ms.shape
    max_px = px(p['max_bud_um'], p)
    terms = terminal_edges(G)
    short = {(min(b, t), max(b, t), k) for b, t, k in terms
             if G.edges[b, t, k]['length'] <= max_px + px(65, p)}
    core = np.zeros((H, W), bool)
    for u, v, k, d in G.edges(keys=True, data=True):
        if (min(u, v), max(u, v), k) not in short:
            core[d['path'][:, 0], d['path'][:, 1]] = True
    m = int(round(px(78, p)))
    out = []
    for b, t, k in terms:
        if (min(b, t), max(b, t), k) not in short:
            out.append((b, t, k, np.inf, np.inf))
            continue
        key = (b, t, round(G.edges[b, t, k]['length'], 1))
        if key not in cache:
            path = oriented_path(G, b, t, k, b)
            spur = path[1:]
            y0, y1 = max(0, path[:, 0].min() - m), min(H, path[:, 0].max() + m + 1)
            x0, x1 = max(0, path[:, 1].min() - m), min(W, path[:, 1].max() + m + 1)
            rad = dt[y0:y1, x0:x1] + 0.5
            cw = core[y0:y1, x0:x1].copy()
            sw = np.zeros_like(cw)
            sw[spur[:, 0] - y0, spur[:, 1] - x0] = True
            cw &= ~sw
            by, bx = path[0, 0] - y0, path[0, 1] - x0
            cw[by, bx] = True
            # the junction is swollen by the bud itself: use the parent calibre there
            rpar = parent_radius(G, b, t, k, dt, p)
            yy, xx = np.ogrid[:cw.shape[0], :cw.shape[1]]
            near = (yy - by) ** 2 + (xx - bx) ** 2 <= (dt[path[0, 0], path[0, 1]] + 4) ** 2
            rad[near] = np.minimum(rad[near], rpar + 0.5)
            msw = ms[y0:y1, x0:x1]
            tube = disk_union(cw, rad) & msw
            resid = disk_union(sw, rad) & msw & ~tube
            if resid.any():
                dout = ndi.distance_transform_edt(~tube)
                cache[key] = (float(dout[resid].max()), float(resid.sum()))
            else:
                cache[key] = (0.0, 0.0)
        out.append((b, t, k) + cache[key])
    return out

# --------------------------------------------------------------------------
# 4. Classification
# --------------------------------------------------------------------------
def resolve_crossings(G, dt, p):
    """Where two ducts lie on top of each other the skeleton shows a 4-way
    junction (or two 3-way junctions a short distance apart). If the four arms
    pair up into two nearly straight lines, split the junction so each duct
    runs straight through. Returns the number of crossings resolved."""
    look = px(p['crossing_look_um'], p)
    min_straight = 180.0 - p['crossing_max_bend_deg']

    def arm_dirs(n, edges):
        here = np.array([G.nodes[n]['y'], G.nodes[n]['x']])
        out = []
        for u, v, k in edges:
            path = oriented_path(G, u, v, k, n)
            vec = point_at(path, look) - here
            out.append(vec / (np.linalg.norm(vec) + 1e-9))
        return out

    def best_pairing(dirs):
        pairings = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
        best = None
        for pa in pairings:
            angs = [np.degrees(np.arccos(np.clip(np.dot(dirs[a], dirs[b]), -1, 1))) for a, b in pa]
            if min(angs) >= min_straight and (best is None or min(angs) > best[1]):
                best = (pa, min(angs))
        return best

    # 1) pairs of 3-way junctions joined by a short edge -> candidate 4-way node
    for u, v, k, d in list(G.edges(keys=True, data=True)):
        if u == v or u not in G or v not in G or not G.has_edge(u, v, k):
            continue
        if G.degree(u) != 3 or G.degree(v) != 3:
            continue
        r = max(rad_at(dt, G, u), rad_at(dt, G, v), 3.0)
        if d['length'] > 2.5 * r:
            continue
        ue = [(a, b, kk) for a, b, kk in G.edges(u, keys=True) if not ({a, b} == {u, v} and kk == k)]
        ve = [(a, b, kk) for a, b, kk in G.edges(v, keys=True) if not ({a, b} == {u, v} and kk == k)]
        if len(ue) != 2 or len(ve) != 2:
            continue
        # test straightness from the midpoint
        mid = (np.array([G.nodes[u]['y'], G.nodes[u]['x']]) + np.array([G.nodes[v]['y'], G.nodes[v]['x']])) / 2
        dirs = []
        for n, (a, b, kk) in [(u, e) for e in ue] + [(v, e) for e in ve]:
            path = oriented_path(G, a, b, kk, n)
            vec = point_at(path, look) - mid
            dirs.append(vec / (np.linalg.norm(vec) + 1e-9))
        if best_pairing(dirs) is None:
            continue
        G.remove_edge(u, v, k)
        for a, b, kk, dd in list(G.edges(v, keys=True, data=True)):
            G.add_edge(u, other((a, b), v), **dd)
        G.nodes[u]['buds'] = list(G.nodes[u]['buds']) + list(G.nodes[v]['buds'])
        G.nodes[u]['y'], G.nodes[u]['x'] = float(mid[0]), float(mid[1])
        G.remove_node(v)

    # 2) split every 4-way junction whose arms form two straight lines
    nres = 0
    nxt = max(G.nodes) + 1 if len(G) else 0
    for n in [n for n in list(G.nodes) if G.degree(n) == 4]:
        edges = list(G.edges(n, keys=True))
        if any(a == b for a, b, _ in edges):
            continue
        bp = best_pairing(arm_dirs(n, edges))
        if bp is None:
            continue
        y, x = G.nodes[n]['y'], G.nodes[n]['x']
        data = [(other((a, b), n), G.edges[a, b, kk]) for a, b, kk in edges]
        buds = list(G.nodes[n]['buds'])
        G.remove_node(n)
        for pair in bp[0]:
            G.add_node(nxt, y=y, x=x, buds=buds)
            buds = []
            for i in pair:
                G.add_edge(nxt, data[i][0], **data[i][1])
            merge_degree2(G, nxt)
            nxt += 1
        nres += 1
    return nres

def classify(ms, ln, p):
    H, W = ms.shape
    min_px, max_px = px(p['min_bud_um'], p), px(p['max_bud_um'], p)
    dt = ndi.distance_transform_edt(ms)
    G = build_graph(skeletonize(ms))
    tidy(G, dt)
    cache = {}

    # noise spurs: bumps on the duct outline that do not stick out
    for _ in range(10):
        noise = [(b, t, k) for b, t, k, pr, a in protrusions(G, dt, ms, p, cache) if pr < min_px]
        if not noise:
            break
        for b, t, k in noise:
            if G.has_edge(b, t, k) and G.degree(t) == 1:
                G.remove_edge(b, t, k)
                G.remove_node(t)
        tidy(G, dt)
    if p.get('resolve_crossings', False):
        resolve_crossings(G, dt, p)
        tidy(G, dt)

    # buds
    cand = {(b, t, k): (pr, a) for b, t, k, pr, a in protrusions(G, dt, ms, p, cache) if pr <= max_px}
    by_base = {}
    for b, t, k in cand:
        by_base.setdefault(b, []).append((t, k))
    keep = set()
    for b, arms in by_base.items():
        others = [(u, v, kk) for u, v, kk in G.edges(b, keys=True) if (other((u, v), b), kk) not in arms]
        if len(others) != 1 or len(arms) < 2:
            continue
        # this junction would become a tip; a short arm that carries straight on
        # from the incoming duct is the end of that branch rather than a bud
        u, v, kk = others[0]
        here = np.array([G.nodes[b]['y'], G.nodes[b]['x']])
        vin = here - point_at(oriented_path(G, u, v, kk, b), px(52, p))
        defl = []
        for t, k in arms:
            va = point_at(oriented_path(G, b, t, k, b), px(39, p)) - here
            c = np.dot(vin, va) / (np.linalg.norm(vin) * np.linalg.norm(va) + 1e-9)
            defl.append((float(np.degrees(np.arccos(np.clip(c, -1, 1)))), t, k))
        defl.sort()
        if p.get('tertiary_free_tip', True):
            # a tertiary must end in a free tip: the straightest arm of the fork carries the branch on
            # to its tip; the other arm(s) are buds on it
            keep.add((b, defl[0][1], defl[0][2]))
        elif defl[0][0] < p['continue_deg'] and defl[1][0] - defl[0][0] > p['continue_gap_deg']:
            keep.add((b, defl[0][1], defl[0][2]))
    buds = []
    for (b, t, k), (pr, a) in cand.items():
        if (b, t, k) in keep or not (G.has_edge(b, t, k) and G.degree(t) == 1):
            continue
        buds.append(dict(id=len(buds), tip_y=G.nodes[t]['y'], tip_x=G.nodes[t]['x'],
                         base_y=G.nodes[b]['y'], base_x=G.nodes[b]['x'],
                         protrusion_px=pr, area_px=a, length_px=G.edges[b, t, k]['length'],
                         path=oriented_path(G, b, t, k, b)))
        G.nodes[b]['buds'].append(buds[-1]['id'])
        G.remove_edge(b, t, k)
        G.remove_node(t)
    tidy(G, dt)
    # fold sub-radius stubs left behind when all arms of a junction were buds
    for _ in range(5):
        changed = False
        for b, t, k in terminal_edges(G):
            if G.has_edge(b, t, k) and G.nodes[t]['buds'] and \
                    G.edges[b, t, k]['length'] <= max(3.0, rad_at(dt, G, b)):
                G.nodes[b]['buds'] += list(G.nodes[t]['buds']) + list(G.edges[b, t, k]['buds'])
                G.remove_edge(b, t, k)
                G.remove_node(t)
                changed = True
        if not changed:
            break
        tidy(G, dt)

    # tertiaries
    margin = px(p['edge_margin_um'], p)

    def truncated(y, x):
        yi, xi, m = int(round(y)), int(round(x)), int(round(margin))
        if yi < m or xi < m or yi >= H - m or xi >= W - m:
            return True
        return bool(ln[max(0, yi - m):yi + m + 1, max(0, xi - m):xi + m + 1].any())

    terts = []
    max_tert = px(p.get('max_tertiary_um', 1e9), p)
    long_term = set()
    edge_term = set()                       # tip cut off at the image edge / lymph node -> other
    for b, t, k in terminal_edges(G):
        d = G.edges[b, t, k]
        if d['length'] > max_tert:          # too long to be a tertiary: a long duct -> other
            long_term.add((min(b, t), max(b, t), k))
            continue
        if truncated(G.nodes[t]['y'], G.nodes[t]['x']):
            edge_term.add((min(b, t), max(b, t), k))
            continue
        path = oriented_path(G, b, t, k, b)
        w = 2 * dt[path[:, 0], path[:, 1]]
        n = len(w)
        core = w[int(n * 0.15):max(int(n * 0.85), int(n * 0.15) + 1)] if n > 6 else w
        terts.append(dict(id=len(terts), base_y=G.nodes[b]['y'], base_x=G.nodes[b]['x'],
                          tip_y=G.nodes[t]['y'], tip_x=G.nodes[t]['x'],
                          length_px=d['length'], width_px=float(np.median(core)),
                          bud_ids=list(d['buds']) + list(G.nodes[t]['buds']),
                          truncated=False, path=path))
    owner = {bid: tr['id'] for tr in terts for bid in tr['bud_ids']}
    for bd in buds:
        bd['tertiary_id'] = owner.get(bd['id'], -1)
    # OTHER branches: every remaining segment between two branch points (not a bud, not a tertiary)
    term_keys = {(min(b, t), max(b, t), k) for b, t, k in terminal_edges(G)} - long_term - edge_term
    others, other_of_edge = [], {}
    for u, v, k, d in G.edges(keys=True, data=True):
        if (min(u, v), max(u, v), k) in term_keys:
            continue
        path = d['path']
        w = 2 * dt[path[:, 0], path[:, 1]]
        n = len(w)
        core = w[int(n * 0.15):max(int(n * 0.85), int(n * 0.15) + 1)] if n > 6 else w
        other_of_edge[(min(u, v), max(u, v), k)] = len(others)
        others.append(dict(id=len(others), y0=G.nodes[u]['y'], x0=G.nodes[u]['x'], y1=G.nodes[v]['y'],
                           x1=G.nodes[v]['x'], length_px=d['length'], width_px=float(np.median(core)),
                           bud_ids=list(d['buds']), path=path,
                           free_tip=(min(u, v), max(u, v), k) in long_term,
                           edge_tip=(min(u, v), max(u, v), k) in edge_term))
    # buds sitting on an other branch: on the segment itself, or at a junction (first incident other segment)
    on_other = {bid: o['id'] for o in others for bid in o['bud_ids']}
    for nd in G.nodes:
        for bid in G.nodes[nd]['buds']:
            if bid in owner or bid in on_other:
                continue
            for u, v, k in G.edges(nd, keys=True):
                key = (min(u, v), max(u, v), k)
                if key in other_of_edge:
                    on_other[bid] = other_of_edge[key]
                    others[other_of_edge[key]]['bud_ids'].append(bid)
                    break
    for bd in buds:
        bd['other_id'] = on_other.get(bd['id'], -1) if bd['tertiary_id'] < 0 else -1
    total_len = sum(d['length'] for _, _, d in G.edges(data=True)) + sum(b['length_px'] for b in buds)
    return dict(buds=buds, terts=terts, others=others, total_len_px=total_len, skel_edges=G)

# --------------------------------------------------------------------------
# 5. Summaries and outputs
# --------------------------------------------------------------------------
def summarise(name, res, terr_px, p):
    u = p['um_per_px']
    T = res['terts']
    B = res['buds']
    on_t = [b for b in B if b['tertiary_id'] >= 0]
    L = np.array([t['length_px'] * u for t in T]) if T else np.array([np.nan])
    tert_ok_mm = sum(t['length_px'] for t in T) * u / 1000
    bud_len_mm = sum(b['length_px'] for b in B) * u / 1000
    other_mm = sum(o['length_px'] for o in res['others']) * u / 1000
    total_mm = res['total_len_px'] * u / 1000
    return dict(
        gland=name,
        branched_area_mm2=terr_px * u * u / 1e6,
        total_duct_length_mm=total_mm,
        other_length_mm=other_mm,
        tertiary_length_mm=tert_ok_mm,
        bud_length_mm=bud_len_mm,
        other_n=len(res['others']),
        other_long_terminal_n=sum(o.get('free_tip', False) for o in res['others']),
        other_edge_tip_n=sum(o.get('edge_tip', False) for o in res['others']),
        other_length_median_um=float(np.median([o['length_px'] * u for o in res['others']])) if res['others'] else np.nan,
        tertiary_n=len(T),
        tertiary_length_median_um=float(np.nanmedian(L)),
        tertiary_length_q1_um=float(np.nanpercentile(L, 25)),
        tertiary_length_q3_um=float(np.nanpercentile(L, 75)),
        tertiary_width_median_um=float(np.median([t['width_px'] * u for t in T])) if T else np.nan,
        tertiary_with_bud_n=sum(1 for t in T if t['bud_ids']),
        buds_total_n=len(B),
        buds_on_tertiary_n=len(on_t),
        buds_on_other_n=len(B) - len(on_t),
        bud_protrusion_median_um=float(np.median([b['protrusion_px'] * u for b in B])) if B else np.nan,
    )

def draw_overlay(rgb, res, path_jpg, scale_bar_um, p):
    base = (rgb.astype(np.float32) * 0.85 + 255 * 0.15).astype(np.uint8)
    ov = np.ascontiguousarray(base.copy())
    t = 3

    def poly(path, col):
        cv2.polylines(ov, [path[:, ::-1].reshape(-1, 1, 2).astype(np.int32)], False, col, t, cv2.LINE_AA)
    for o in res['others']:
        poly(o['path'], BLUE)
    for tr in res['terts']:
        poly(tr['path'], RED)
    for b in res['buds']:
        col = YEL if b['tertiary_id'] >= 0 else ORANGE
        poly(b['path'], col)
        cv2.circle(ov, (int(b['tip_x']), int(b['tip_y'])), t + 2, col, -1, cv2.LINE_AA)
    # let the duct show through the annotation a little
    ov = np.ascontiguousarray(cv2.addWeighted(ov, 0.8, base, 0.2, 0))
    # legend + scale bar
    H, W = ov.shape[:2]
    items = [('Tertiary branches', RED), ('Other branches', BLUE), ('Buds on tertiaries', YEL), ('Buds on other branches', ORANGE)]
    x0, y0 = W - 1000, 30
    cv2.rectangle(ov, (x0 - 20, y0 - 20), (W - 20, y0 + 60 * len(items) + 80), (255, 255, 255), -1)
    for i, (txt, col) in enumerate(items):
        y = y0 + 30 + 60 * i
        cv2.line(ov, (x0, y), (x0 + 80, y), col, 10)
        cv2.putText(ov, txt, (x0 + 110, y + 14), cv2.FONT_HERSHEY_SIMPLEX, 1.3, (0, 0, 0), 3, cv2.LINE_AA)
    sb = int(round(scale_bar_um / p['um_per_px']))
    y = y0 + 60 * len(items) + 40
    cv2.line(ov, (x0, y), (x0 + sb, y), (0, 0, 0), 10)
    cv2.putText(ov, f'{scale_bar_um / 1000:g} mm', (x0 + sb + 20, y + 14), cv2.FONT_HERSHEY_SIMPLEX, 1.3,
                (0, 0, 0), 3, cv2.LINE_AA)
    cv2.imwrite(path_jpg, cv2.cvtColor(ov, cv2.COLOR_RGB2BGR), [cv2.IMWRITE_TIFF_COMPRESSION, 5])  # lossless TIFF (LZW)
    sm = cv2.resize(ov, (W // 3, H // 3), interpolation=cv2.INTER_AREA)
    cv2.imwrite(path_jpg.replace('_overlay.tif', '_overlay_preview.jpg'),
                cv2.cvtColor(sm, cv2.COLOR_RGB2BGR), [cv2.IMWRITE_JPEG_QUALITY, 88])

# --------------------------------------------------------------------------
# READOUT 1: branch points (duct junctions that are not crossings + bud origins)
# --------------------------------------------------------------------------
def _ang(a, b):
    c = np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-9)
    return float(np.degrees(np.arccos(np.clip(c, -1, 1))))

def _arm_vec(G, u, v, k, frm, centre, p):
    path = oriented_path(G, u, v, k, frm)
    s_ = min(px(p['cross_arm_um'], p), max(len(path) - 1, 1) * 1.0)
    pt = point_at(path, s_)
    return np.array([pt[1] - centre[0], pt[0] - centre[1]])

def _x_shape(vecs, p, groups=None):
    best = 999.0
    for pairing in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        if groups is not None and any(groups[a] == groups[b] for a, b in pairing):
            continue
        best = min(best, max(180 - _ang(vecs[a], vecs[b]) for a, b in pairing))
    return best < p['cross_straight_deg']

def detect_crossings(G, p):
    """Junction nodes whose shape shows two ducts passing over each other. Returns {node: kind}."""
    deg = dict(G.degree())
    pos = {n: (G.nodes[n]['x'], G.nodes[n]['y']) for n in G.nodes}
    kind = {}
    # (a) one 4-way junction forming an X
    for n in G.nodes:
        if deg[n] != 4:
            continue
        arms = list(G.edges(n, keys=True))
        if any(u == v for u, v, k in arms):
            continue
        if _x_shape([_arm_vec(G, u, v, k, n, pos[n], p) for u, v, k in arms], p):
            kind[n] = 'X'
    # (b) two 3-way junctions joined by a short segment whose four outer arms form an X
    near = px(p['cross_near_um'], p)
    for u, v, k, d in G.edges(keys=True, data=True):
        if u == v or deg[u] != 3 or deg[v] != 3 or d['length'] > near or u in kind or v in kind:
            continue
        if G.number_of_edges(u, v) > 1:
            continue
        c = ((pos[u][0] + pos[v][0]) / 2, (pos[u][1] + pos[v][1]) / 2)
        vecs, grp = [], []
        for n in (u, v):
            for a, b, kk in G.edges(n, keys=True):
                if {a, b} == {u, v} and kk == k:
                    continue
                vecs.append(_arm_vec(G, a, b, kk, n, c, p))
                grp.append(n)
        if len(vecs) == 4 and _x_shape(vecs, p, grp):
            kind[u] = kind[v] = 'split X'
    # (c) two ducts running together for a short stretch and splaying apart at both ends
    far = px(p['cross_overlap_um'], p)
    for u, v, k, d in G.edges(keys=True, data=True):
        if u == v or deg[u] != 3 or deg[v] != 3 or d['length'] > far or u in kind or v in kind:
            continue
        if G.number_of_edges(u, v) > 1:
            continue
        ok = True
        for n in (u, v):
            sdir = _arm_vec(G, u, v, k, n, pos[n], p)
            for a, b, kk in G.edges(n, keys=True):
                if {a, b} == {u, v} and kk == k:
                    continue
                if _ang(_arm_vec(G, a, b, kk, n, pos[n], p), sdir) < p['cross_outward_deg']:
                    ok = False
        if ok:
            kind[u] = kind[v] = 'overlap'
    return kind

def branch_points(res, terr_px, p):
    """READOUT 1. Returns (summary dict, list of points)."""
    G = res['skel_edges']
    deg = dict(G.degree())
    junc = [n for n in G.nodes if deg[n] >= 3]
    kind = detect_crossings(G, p)
    kept = [n for n in junc if n not in kind]
    pts = [dict(type='duct junction', x_px=G.nodes[n]['x'], y_px=G.nodes[n]['y'], arms=deg[n]) for n in kept]
    pts += [dict(type='bud origin', x_px=b['base_x'], y_px=b['base_y'], arms=None) for b in res['buds']]
    # One marker per crossing. A split X / overlap crossing is two junction
    # points joined by a short segment; the pair is marked once, at its midpoint.
    pos = {n: (G.nodes[n]['x'], G.nodes[n]['y']) for n in kind}
    pair_g = nx.Graph(); pair_g.add_nodes_from(n for n in kind if kind[n] != 'X')
    for a, b in G.edges():
        if a != b and a in pair_g and b in pair_g and kind[a] == kind[b]:
            pair_g.add_edge(a, b)
    pairs = nx.max_weight_matching(pair_g, maxcardinality=True)
    paired = {n for e in pairs for n in e}
    pts += [dict(type='crossing (not counted)', x_px=pos[n][0], y_px=pos[n][1], arms=deg[n], crossing_shape='X', junction_points=1)
            for n in kind if kind[n] == 'X']
    pts += [dict(type='crossing (not counted)', x_px=(pos[a][0] + pos[b][0]) / 2, y_px=(pos[a][1] + pos[b][1]) / 2, arms=None,
                 crossing_shape=kind[a], junction_points=2) for a, b in pairs]
    pts += [dict(type='crossing (not counted)', x_px=pos[n][0], y_px=pos[n][1], arms=deg[n], crossing_shape=kind[n], junction_points=1)
            for n in pair_g if n not in paired]
    n_cross = sum(1 for q in pts if q['type'] == 'crossing (not counted)')
    area = terr_px * p['um_per_px'] ** 2 / 1e6
    n_bp = len(kept) + len(res['buds'])
    summ = dict(junctions_all_n=len(junc), crossing_junctions_n=len(kind), crossings_n=n_cross,
                junctions_kept_n=len(kept), bud_origins_n=len(res['buds']), branch_points_n=n_bp,
                branch_points_per_mm2=n_bp / area if area else np.nan)
    return summ, pts

def draw_bp_overlay(rgb, res, terr, pts, path_jpg, scale_bar_um, p):
    base = (rgb.astype(np.float32) * 0.5 + 255 * 0.5).astype(np.uint8)
    ov = np.ascontiguousarray(base.copy())
    cnts, _ = cv2.findContours(terr.astype(np.uint8), cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
    cv2.drawContours(ov, cnts, -1, (90, 90, 90), 5, cv2.LINE_AA)
    for pl in [o['path'] for o in res['others']] + [t['path'] for t in res['terts']] + [b['path'] for b in res['buds']]:
        cv2.polylines(ov, [pl[:, ::-1].reshape(-1, 1, 2).astype(np.int32)], False, (120, 150, 210), 3, cv2.LINE_AA)
    for q in pts:
        x, y = int(q['x_px']), int(q['y_px'])
        if q['type'] == 'duct junction':
            cv2.circle(ov, (x, y), 12, (0, 0, 0), 3, cv2.LINE_AA)
        elif q['type'] == 'bud origin':
            cv2.circle(ov, (x, y), 6, (0, 0, 0), -1, cv2.LINE_AA)
        else:
            for d1, d2 in (((-12, -12), (12, 12)), ((-12, 12), (12, -12))):
                cv2.line(ov, (x + d1[0], y + d1[1]), (x + d2[0], y + d2[1]), (215, 25, 25), 5, cv2.LINE_AA)
    H, W = ov.shape[:2]
    n = {t: sum(1 for q in pts if q['type'] == t) for t in ('duct junction', 'bud origin', 'crossing (not counted)')}
    items = [(f"Duct junction ({n['duct junction']})", 'circle'), (f"Bud origin ({n['bud origin']})", 'dot'),
             (f"Duct crossing, not counted ({n['crossing (not counted)']})", 'x')]
    x0, y0 = W - 1150, 30
    cv2.rectangle(ov, (x0 - 20, y0 - 20), (W - 20, y0 + 60 * len(items) + 80), (255, 255, 255), -1)
    for i, (txt, mk) in enumerate(items):
        y = y0 + 30 + 60 * i
        if mk == 'circle':
            cv2.circle(ov, (x0 + 40, y), 14, (0, 0, 0), 4, cv2.LINE_AA)
        elif mk == 'dot':
            cv2.circle(ov, (x0 + 40, y), 8, (0, 0, 0), -1, cv2.LINE_AA)
        else:
            cv2.line(ov, (x0 + 26, y - 14), (x0 + 54, y + 14), (215, 25, 25), 6); cv2.line(ov, (x0 + 26, y + 14), (x0 + 54, y - 14), (215, 25, 25), 6)
        cv2.putText(ov, txt, (x0 + 110, y + 14), cv2.FONT_HERSHEY_SIMPLEX, 1.3, (0, 0, 0), 3, cv2.LINE_AA)
    sb = int(round(scale_bar_um / p['um_per_px']))
    y = y0 + 60 * len(items) + 40
    cv2.line(ov, (x0, y), (x0 + sb, y), (0, 0, 0), 10)
    cv2.putText(ov, f'{scale_bar_um / 1000:g} mm', (x0 + sb + 20, y + 14), cv2.FONT_HERSHEY_SIMPLEX, 1.3, (0, 0, 0), 3, cv2.LINE_AA)
    cv2.imwrite(path_jpg, cv2.cvtColor(ov, cv2.COLOR_RGB2BGR), [cv2.IMWRITE_TIFF_COMPRESSION, 5])  # lossless TIFF (LZW)
    sm = cv2.resize(ov, (W // 3, H // 3), interpolation=cv2.INTER_AREA)
    cv2.imwrite(path_jpg.replace('.tif', '_preview.jpg'), cv2.cvtColor(sm, cv2.COLOR_RGB2BGR), [cv2.IMWRITE_JPEG_QUALITY, 88])

def read_rgb(path):
    """Read a TIFF as 8-bit RGB. Falls back to Pillow for compressed (e.g. LZW) TIFFs."""
    try:
        rgb = tifffile.imread(path)
    except Exception:
        from PIL import Image
        Image.MAX_IMAGE_PIXELS = None
        rgb = np.array(Image.open(path).convert('RGB'))
    if rgb.ndim == 2:
        rgb = np.stack([rgb] * 3, -1)
    if rgb.ndim == 3 and rgb.shape[0] in (3, 4) and rgb.shape[-1] not in (3, 4):
        rgb = np.moveaxis(rgb, 0, -1)
    rgb = rgb[..., :3]
    if rgb.dtype != np.uint8:
        rgb = (rgb / rgb.max() * 255).astype(np.uint8)
    return np.ascontiguousarray(rgb)


def prepare_coarse(rgb, p):
    """For low-magnification images (> COARSE_UM um/px): keep only the gland (slide marks,
    scratches and debris outside it set to white), crop to it and resample to COARSE_UM um/px.
    Pixel coordinates in the outputs then refer to this cropped, resampled image."""
    od = cv2.GaussianBlur(optical_density(rgb[..., 1]), (0, 0), 2)
    t = (od > 0.06).astype(np.uint8)
    t = cv2.morphologyEx(t, cv2.MORPH_OPEN, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (11, 11)))
    n, lab, st, _ = cv2.connectedComponentsWithStats(t)
    if n > 1:
        k = 1 + int(np.argmax(st[1:, cv2.CC_STAT_AREA]))
        m = (lab == k).astype(np.uint8)
        m = cv2.morphologyEx(m, cv2.MORPH_CLOSE, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (31, 31)))
        m = cv2.dilate(ndi.binary_fill_holes(m).astype(np.uint8),
                       cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (9, 9))) > 0
        rgb = rgb.copy(); rgb[~m] = 255
        ys, xs = np.nonzero(m); pad = 20
        rgb = rgb[max(ys.min() - pad, 0):ys.max() + pad, max(xs.min() - pad, 0):xs.max() + pad]
    f = p['um_per_px'] / COARSE_UM
    rgb = cv2.resize(rgb, (round(rgb.shape[1] * f), round(rgb.shape[0] * f)), interpolation=cv2.INTER_CUBIC)
    return np.ascontiguousarray(rgb), {**p, 'um_per_px': COARSE_UM}


def norm_id(x):
    """'#84', ' 84 ', '84.0' -> '84'."""
    x = str(x).strip().lstrip('#').strip()
    return x[:-2] if re.fullmatch(r'\d+\.0', x) else x


def gland_name(path):
    """'101.tif' / '#101.tif' / '101 stitched cropped.tif' -> '101'."""
    n = os.path.splitext(os.path.basename(path))[0]
    n = re.sub(r'[\s_-]*stitched[\s_-]*cropped', '', n, flags=re.I)
    return re.sub(r'\s+', '_', norm_id(n))


def analyse_image(path, p, out_dir, sensitivity=False):
    name = gland_name(path)
    rgb = read_rgb(path)
    if p['um_per_px'] > COARSE_UM:
        rgb, p = prepare_coarse(rgb, p)
    ms, ln = segment(rgb, p)
    terr = branched_area(ms, ln, rgb, p)
    res = classify(ms, ln, p)
    summ = summarise(name, res, terr.sum(), p)
    # quality-control numbers: stain contrast of the ducts and how much of the tree is duct
    g = cv2.GaussianBlur(optical_density(rgb[..., 1]), (0, 0), px(p['blur_um'], p))
    th = g - cv2.morphologyEx(g, cv2.MORPH_OPEN, disk(odd(px(p['bg_disk_um'], p))))
    summ['qc_duct_contrast'] = float(np.median(th[ms])) if ms.any() else np.nan
    summ['qc_duct_area_pct'] = float(100 * (ms & terr).sum() / max(terr.sum(), 1))
    draw_overlay(rgb, res, os.path.join(out_dir, f'BuDDI_{name}_overlay.tif'), 1000, p)
    bsum, pts = branch_points(res, terr.sum(), p)
    summ.update(bsum)
    draw_bp_overlay(rgb, res, terr, pts, os.path.join(out_dir, f'BuDDI_{name}_branchpoints.tif'), 1000, p)
    pdf = pd.DataFrame([dict(gland=name, **q) for q in pts]) if pts else pd.DataFrame(columns=['gland', 'type', 'x_px', 'y_px', 'arms'])
    pdf['x_px'] = pdf['x_px'].round().astype(int); pdf['y_px'] = pdf['y_px'].round().astype(int)
    u = p['um_per_px']
    tdf = pd.DataFrame([dict(gland=name, tertiary_id=t['id'],
                             tip_x_px=round(t['tip_x']), tip_y_px=round(t['tip_y']),
                             base_x_px=round(t['base_x']), base_y_px=round(t['base_y']),
                             length_um=round(t['length_px'] * u, 1), width_um=round(t['width_px'] * u, 1),
                             n_buds=len(t['bud_ids']))
                        for t in res['terts']])
    bdf = pd.DataFrame([dict(gland=name, bud_id=b['id'],
                             tip_x_px=round(b['tip_x']), tip_y_px=round(b['tip_y']),
                             base_x_px=round(b['base_x']), base_y_px=round(b['base_y']),
                             protrusion_um=round(b['protrusion_px'] * u, 1),
                             length_um=round(b['length_px'] * u, 1),
                             area_um2=round(b['area_px'] * u * u),
                             sits_on=('tertiary' if b['tertiary_id'] >= 0 else 'other'),
                             tertiary_id=b['tertiary_id'] if b['tertiary_id'] >= 0 else None,
                             other_id=b['other_id'] if b['other_id'] >= 0 else None)
                        for b in res['buds']])
    odf = pd.DataFrame([dict(gland=name, other_id=o['id'],
                             end1_x_px=round(o['x0']), end1_y_px=round(o['y0']),
                             end2_x_px=round(o['x1']), end2_y_px=round(o['y1']),
                             length_um=round(o['length_px'] * u, 1), width_um=round(o['width_px'] * u, 1),
                             n_buds=len(o['bud_ids']), long_terminal_duct=o.get('free_tip', False),
                             tip_at_edge=o.get('edge_tip', False))
                        for o in res['others']])
    sens = []
    if sensitivity:
        for mn in (20, 28, 35):
            for mx in (150, 225, 300):
                q = {**p, 'min_bud_um': mn, 'max_bud_um': mx}
                r = classify(ms, ln, q)
                s = summarise(name, r, terr.sum(), q)
                sens.append(dict(gland=name, min_bud_um=mn, max_bud_um=mx, tertiary_n=s['tertiary_n'],
                                 buds_total_n=s['buds_total_n'], buds_on_tertiary_n=s['buds_on_tertiary_n'],
                                 branched_area_mm2=s['branched_area_mm2']))
    return summ, tdf, bdf, odf, sens, pdf

# --------------------------------------------------------------------------
# Excel workbook (counts as values, every rate as a live formula)
# --------------------------------------------------------------------------
def add_lengths_sheet(wb, names, srow, tdf, bdf, odf, F):
    """Length summary per branch type, all as formulas over the Tertiaries/Buds/Summary sheets."""
    from openpyxl.styles import Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter
    from openpyxl.worksheet.formula import ArrayFormula

    ws = wb.create_sheet('Lengths', 1)
    bold, norm = Font(name=F, bold=True), Font(name=F)
    hdr_fill = PatternFill('solid', fgColor='DDE3EA')
    sec_fill = PatternFill('solid', fgColor='F3F3F3')
    thin = Side(style='thin', color='BBBBBB')
    nG = len(names)
    ws['A1'] = 'Length of each branch type'
    ws['A1'].font = Font(name=F, bold=True, size=14)
    ws['A2'] = ('Tertiary length = centre-line from its branch point to the tip. Other branch length = centre-line between '
                'two branch points. Bud length = protrusion from the outer wall of the parent duct to the bud tip. '
                'The length budget uses centre-lines throughout (so a bud there includes the half-width of its parent duct) '
                'and adds up to the total epithelial tree length.')
    ws['A2'].font = Font(name=F, italic=True, size=9)
    ws.append([])
    ws.append(['Measure'] + names + ([f'{names[1]} / {names[0]}'] if nG == 2 else []))
    for c in ws[4]:
        c.font = bold
        c.fill = hdr_fill

    nT, nB, nO = len(tdf) + 2, len(bdf) + 2, len(odf) + 2
    tc = {c: get_column_letter(i + 1) for i, c in enumerate(tdf.columns)}
    bc = {c: get_column_letter(i + 1) for i, c in enumerate(bdf.columns)}
    oc = {c: get_column_letter(i + 1) for i, c in enumerate(odf.columns)}

    def rng(sheet, col, n):
        return f"{sheet}!${col}$3:${col}${n}"

    T_g, T_L = rng('Tertiaries', tc['gland'], nT), rng('Tertiaries', tc['length_um'], nT)
    B_g, B_P, B_L, B_on = (rng('Buds', bc['gland'], nB), rng('Buds', bc['protrusion_um'], nB),
                           rng('Buds', bc['length_um'], nB), rng('Buds', bc['sits_on'], nB))
    O_g, O_L = rng('\'Other branches\'', oc['gland'], nO), rng('\'Other branches\'', oc['length_um'], nO)
    groups = [
        ('Tertiary branches, length (µm)', T_L, [(T_g, None)]),
        ('Buds on tertiaries, protrusion (µm)', B_P, [(B_g, None), (B_on, '"tertiary"')]),
        ('Buds on other branches, protrusion (µm)', B_P, [(B_g, None), (B_on, '"other"')]),
        ('Other branches (segments between branch points), length (µm)', O_L, [(O_g, None)]),
    ]
    terr = srow['branched_area_mm2']
    for title, val, conds in groups:
        ws.append([title])
        ws.cell(ws.max_row, 1).font = bold
        ws.cell(ws.max_row, 1).fill = sec_fill
        first = ws.max_row + 1
        for label in ['n', 'Mean', 'Median', '25th percentile', '75th percentile', 'Minimum', 'Maximum',
                      'Total length (mm)', 'Total length per mm² of branched area (mm/mm²)']:
            ws.append([label])
            r = ws.max_row
            for j in range(nG):
                col = get_column_letter(2 + j)
                g = f'{col}$4'
                crit = ','.join(f'{rr},{g if cv is None else cv}' for rr, cv in conds)
                mask = '*'.join(f'({rr}={g if cv is None else cv})' for rr, cv in conds)
                ref = f'{col}{r}'
                if label == 'n':
                    f = f'=COUNTIFS({crit})'
                elif label == 'Mean':
                    f = f'=IF({col}{first}=0,"",AVERAGEIFS({val},{crit}))'
                elif label in ('Median', '25th percentile', '75th percentile'):
                    inner = f'IF({mask},{val})'
                    expr = {'Median': f'MEDIAN({inner})', '25th percentile': f'PERCENTILE({inner},0.25)',
                            '75th percentile': f'PERCENTILE({inner},0.75)'}[label]
                    ws[ref] = ArrayFormula(ref, f'=IF({col}{first}=0,"",{expr})')
                    ws[ref].number_format = '0'
                    continue
                elif label == 'Minimum':
                    f = f'=IF({col}{first}=0,"",_xlfn.MINIFS({val},{crit}))'
                elif label == 'Maximum':
                    f = f'=IF({col}{first}=0,"",_xlfn.MAXIFS({val},{crit}))'
                elif label == 'Total length (mm)':
                    f = f'=SUMIFS({val},{crit})/1000'
                else:
                    f = f'={col}{r - 1}/Summary!{col}{terr}'
                ws[ref] = f
                ws[ref].number_format = '0' if label in ('n', 'Mean', 'Minimum', 'Maximum') else '0.00'
        ws.append([])

    # length budget (centre-lines; adds up to total duct length)
    ws.append(['Length budget, centre-line (mm)'])
    ws.cell(ws.max_row, 1).font = bold
    ws.cell(ws.max_row, 1).fill = sec_fill
    budget = {}
    for label in ['Other branches (not tertiary or bud)', 'Tertiary branches',
                  'Buds (all)', 'Total epithelial tree length']:
        ws.append([label])
        r = ws.max_row
        budget[label] = r
        for j in range(nG):
            col = get_column_letter(2 + j)
            g = f'{col}$4'
            f = {'Other branches (not tertiary or bud)': f'=SUMIFS({O_L},{O_g},{g})/1000',
                 'Tertiary branches': f'=SUMIFS({T_L},{T_g},{g})/1000',
                 'Buds (all)': f'=SUMIFS({B_L},{B_g},{g})/1000',
                 'Total epithelial tree length': f"=Summary!{col}{srow['total_duct_length_mm']}"}[label]
            ws.cell(r, 2 + j, f).number_format = '0.0'
    ws.append(['Check: parts minus total (should be ~0)'])
    r = ws.max_row
    for j in range(nG):
        col = get_column_letter(2 + j)
        parts = '+'.join(f'{col}{budget[k]}' for k in list(budget)[:3])
        ws.cell(r, 2 + j, f"={parts}-{col}{budget['Total epithelial tree length']}").number_format = '0.0'
    for suffix, fmt, den in [(' per mm² (mm/mm²)', '0.00', 'terr'), (' (% of total length)', '0.0%', 'tot')]:
        for k in list(budget)[:3]:
            ws.append([k + suffix])
            r = ws.max_row
            for j in range(nG):
                col = get_column_letter(2 + j)
                d = f'Summary!{col}{terr}' if den == 'terr' else f"{col}{budget['Total epithelial tree length']}"
                ws.cell(r, 2 + j, f'={col}{budget[k]}/{d}').number_format = fmt
    if nG == 2:
        for r in range(5, ws.max_row + 1):
            if ws.cell(r, 2).value is None or str(ws.cell(r, 1).value).startswith('Check'):
                continue
            ws.cell(r, 4, f'=IF(OR(B{r}="",B{r}=0),"",C{r}/B{r})').number_format = '0.00"×"'
    for rr in ws.iter_rows(min_row=5):
        for c in rr:
            if not c.font.bold:
                c.font = norm
            c.border = Border(bottom=thin)
    ws.column_dimensions['A'].width = 60
    for j in range(nG + 1):
        ws.column_dimensions[get_column_letter(2 + j)].width = 16
    ws.freeze_panes = 'B5'

def write_workbook(xlsx, summaries, tdfs, bdfs, odfs, sens, p, pdfs=None):
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter

    wb = Workbook()
    ws = wb.active
    ws.title = 'Summary'
    F = 'Arial'
    bold = Font(name=F, bold=True)
    norm = Font(name=F)
    hdr_fill = PatternFill('solid', fgColor='DDE3EA')
    sec_fill = PatternFill('solid', fgColor='F3F3F3')
    thin = Side(style='thin', color='BBBBBB')

    names = [s['gland'] for s in summaries]
    nG = len(names)
    ws['A1'] = 'Branch points (readout 1) and branch types (readout 2) of the epithelial tree (BuDDI ' + BUDDI_VERSION + ', ' + ('PREGNANCY mode' if p.get('pregnancy_mode') else 'NON-PREGNANCY mode') + ')'
    ws['A1'].font = Font(name=F, bold=True, size=14)
    ws['A2'] = (f"Pixel size {p['um_per_px']} um/px (from the sample key or --um-per-px). "
                f"Bud = protrusion {p['min_bud_um']:g}-{p['max_bud_um']:g} um beyond the parent duct wall. "
                "Densities are per mm2 of branched area. Grey rows are measured; white rows are formulas.")
    ws['A2'].font = Font(name=F, italic=True, size=9)
    ws.append([])
    ws.append(['Metric'] + names + ([f'{names[1]} / {names[0]}'] if nG == 2 else []))
    for c in ws[4]:
        c.font = bold
        c.fill = hdr_fill
    measured = [
        ('Branched area (mm²)', 'branched_area_mm2', '0.00'),
        ('READOUT 1 - Branch points (duct junctions kept + bud origins)', 'branch_points_n', '0'),
        ('  Duct junctions, all (3 or more segments meet; buds removed)', 'junctions_all_n', '0'),
        ('  Junctions that are duct crossings (not counted)', 'crossing_junctions_n', '0'),
        ('  Duct crossings (each crossing = 1 or 2 junctions)', 'crossings_n', '0'),
        ('  Duct junctions kept (= branch points from ducts)', 'junctions_kept_n', '0'),
        ('  Bud origins (= branch points from buds)', 'bud_origins_n', '0'),
        ('READOUT 2 - Branch types and lengths', None, None),
        ('Total epithelial tree length: tertiary + other + buds (mm)', 'total_duct_length_mm', '0.0'),
        ('Other-branch length, i.e. not tertiary or bud (mm)', 'other_length_mm', '0.0'),
        ('Tertiary length (mm)', 'tertiary_length_mm', '0.0'),
        ('Bud length (mm)', 'bud_length_mm', '0.0'),
        ('Other branches (segments between branch points + long terminal ducts)', 'other_n', '0'),
        ('  of which long terminal ducts (free tip, > max tertiary length)', 'other_long_terminal_n', '0'),
        ('  of which terminal branches with the tip cut off (image edge / lymph node)', 'other_edge_tip_n', '0'),
        ('Other-branch segment length, median (µm)', 'other_length_median_um', '0'),
        ('Tertiary branches', 'tertiary_n', '0'),
        ('Tertiaries carrying ≥1 bud', 'tertiary_with_bud_n', '0'),
        ('Tertiary length, median (µm)', 'tertiary_length_median_um', '0'),
        ('Tertiary length, 25th percentile (µm)', 'tertiary_length_q1_um', '0'),
        ('Tertiary length, 75th percentile (µm)', 'tertiary_length_q3_um', '0'),
        ('Tertiary width, median (µm)', 'tertiary_width_median_um', '0.0'),
        ('Bud-sized protrusions, total (all locations)', 'buds_total_n', '0'),
        ('Buds on tertiaries', 'buds_on_tertiary_n', '0'),
        ('Buds sitting directly on an other branch (not on a tertiary)', 'buds_on_other_n', '0'),
        ('Bud protrusion, median (µm)', 'bud_protrusion_median_um', '0'),
        ('QC: duct stain contrast (median OD above background)', 'qc_duct_contrast', '0.000'),
        ('QC: duct area (% of branched area)', 'qc_duct_area_pct', '0.0'),
    ]
    row = {}
    for label, key, fmt in measured:
        if key is None:
            ws.append([label]); ws.cell(ws.max_row, 1).font = bold
            continue
        ws.append([label] + [s[key] for s in summaries])
        r = ws.max_row
        row[key] = r
        for j in range(nG):
            ws.cell(r, 2 + j).number_format = fmt
        for c in ws[r][:1 + nG]:
            c.fill = sec_fill
    ws.append([])
    ws.append(['Derived (formulas)'])
    ws.cell(ws.max_row, 1).font = bold
    derived = [
        ('Branch points per mm² (readout 1)', '{c}{bp}/{c}{ta}', '0.00'),
        ('Branch points per mm of duct (readout 1)', '{c}{bp}/{c}{tl}', '0.00'),
        ('Tertiary branches per mm²', '{c}{tn}/{c}{ta}', '0.00'),
        ('Tertiary branches per mm of duct', '{c}{tn}/{c}{tl}', '0.00'),
        ('All bud-sized protrusions per mm²', '{c}{bt}/{c}{ta}', '0.00'),
        ('All bud-sized protrusions per mm of duct', '{c}{bt}/{c}{tl}', '0.00'),
        ('Buds on tertiaries per mm²', '{c}{bo}/{c}{ta}', '0.00'),
        ('Buds per tertiary (mean)', 'IF({c}{tn}=0,0,{c}{bo}/{c}{tn})', '0.00'),
        ('Tertiaries carrying ≥1 bud (%)', 'IF({c}{tn}=0,0,{c}{tb}/{c}{tn})', '0.0%'),
        ('Buds on other branches per mm²', '{c}{bl}/{c}{ta}', '0.00'),
        ('Buds on other branches per mm of other branch', 'IF({c}{ld}=0,0,{c}{bl}/{c}{ld})', '0.00'),
        ('Other-branch length per mm² (mm/mm²)', '{c}{ld}/{c}{ta}', '0.00'),
        ('Total epithelial tree length per mm² (mm/mm²)', '{c}{tl}/{c}{ta}', '0.00'),
    ]
    refs = dict(tn=row['tertiary_n'], ta=row['branched_area_mm2'], tl=row['total_duct_length_mm'],
                bt=row['buds_total_n'], bo=row['buds_on_tertiary_n'], tb=row['tertiary_with_bud_n'],
                bl=row['buds_on_other_n'], ld=row['other_length_mm'], bp=row['branch_points_n'])
    for label, f, fmt in derived:
        ws.append([label])
        r = ws.max_row
        for j in range(nG):
            c = get_column_letter(2 + j)
            ws.cell(r, 2 + j, '=' + f.format(c=c, **refs)).number_format = fmt
    if nG == 2:
        for r in range(5, ws.max_row + 1):
            if ws.cell(r, 2).value is None or ws.cell(r, 1).value in (None, 'Derived (formulas)') or str(ws.cell(r, 1).value).startswith('READOUT 2'):
                continue
            ws.cell(r, 4, f'=IF(B{r}=0,"",C{r}/B{r})').number_format = '0.00"×"'
    for r in ws.iter_rows(min_row=4):
        for c in r:
            if c.font != bold and not (c.row == 4):
                c.font = norm
            c.border = Border(bottom=thin)
    ws.column_dimensions['A'].width = 58
    for j in range(nG + 1):
        ws.column_dimensions[get_column_letter(2 + j)].width = 16
    ws.freeze_panes = 'B5'

    def df_sheet(title, df, note):
        w = wb.create_sheet(title)
        w['A1'] = note
        w['A1'].font = Font(name=F, italic=True, size=9)
        w.append(list(df.columns))
        for c in w[2]:
            c.font = bold
            c.fill = hdr_fill
        for rec in df.itertuples(index=False):
            w.append([None if (isinstance(v, float) and np.isnan(v)) else (v.item() if hasattr(v, 'item') else v)
                      for v in rec])
        for r in w.iter_rows(min_row=3):
            for c in r:
                c.font = norm
        for j, col in enumerate(df.columns):
            w.column_dimensions[get_column_letter(j + 1)].width = max(11, len(col) + 2)
        w.freeze_panes = 'A3'
        w.auto_filter.ref = f'A2:{get_column_letter(len(df.columns))}{w.max_row}'

    if pdfs:
        df_sheet('Branch points', pd.concat(pdfs, ignore_index=True),
                 'Readout 1. One row per point. type: duct junction (counted), bud origin (counted), crossing (not counted). '
                 'x/y are pixel coordinates in the original TIFF. arms = number of duct segments meeting at a junction. Crossings: one row per crossing; crossing_shape = X / split X / overlap; junction_points = 1 or 2 (a 2-point crossing is placed at the midpoint of its two junction points).')
    df_sheet('Tertiaries', pd.concat(tdfs, ignore_index=True),
             'One row per tertiary branch. x/y are pixel coordinates in the original TIFF (Fiji: same origin, top-left). '
             'A terminal branch whose tip is cut off by the image edge or lymph node is not a tertiary; it is listed under Other branches.')
    df_sheet('Buds', pd.concat(bdfs, ignore_index=True),
             'One row per bud. protrusion_um = distance from the parent duct wall to the bud tip. '
             'sits_on: tertiary / other. other_id = the other branch it sits on (see Other branches).')
    df_sheet('Other branches', pd.concat(odfs, ignore_index=True),
             'One row per other branch = centre-line segment between two branch points that is neither a bud nor a tertiary. '
             'end1/end2 are the two ends (pixel coordinates in the original TIFF). long_terminal_duct = a branch with a free tip '
             'that is longer than the maximum tertiary length, so counted here rather than as a tertiary. tip_at_edge = a terminal branch '
             'whose tip is cut off by the image edge or the lymph node, so counted here rather than as a tertiary.')
    add_lengths_sheet(wb, names, row, pd.concat(tdfs, ignore_index=True), pd.concat(bdfs, ignore_index=True),
                      pd.concat(odfs, ignore_index=True), F)
    if sens:
        sdf = pd.DataFrame(sens)
        df_sheet('Sensitivity', sdf, 'Counts re-run over a grid of bud size thresholds. '
                 'Check that the difference between glands holds whatever cut-off is used.')
        w = wb['Sensitivity']
        n = w.max_row
        c0 = len(sdf.columns) + 1
        w.cell(2, c0, 'tertiary_per_mm2').font = bold
        w.cell(2, c0 + 1, 'buds_per_mm2').font = bold
        w.cell(2, c0 + 2, 'buds_per_tertiary').font = bold
        cols = {c: get_column_letter(i + 1) for i, c in enumerate(sdf.columns)}
        for r in range(3, n + 1):
            w.cell(r, c0, f"={cols['tertiary_n']}{r}/{cols['branched_area_mm2']}{r}").number_format = '0.00'
            w.cell(r, c0 + 1, f"={cols['buds_total_n']}{r}/{cols['branched_area_mm2']}{r}").number_format = '0.00'
            w.cell(r, c0 + 2, f"=IF({cols['tertiary_n']}{r}=0,0,{cols['buds_on_tertiary_n']}{r}/{cols['tertiary_n']}{r})").number_format = '0.00'
            for j in range(3):
                w.cell(r, c0 + j).font = norm
        for j in range(3):
            w.column_dimensions[get_column_letter(c0 + j)].width = 18
    pw = wb.create_sheet('Parameters')
    pw.append(['Parameter', 'Value', 'Meaning'])
    for c in pw[1]:
        c.font = bold
        c.fill = hdr_fill
    meaning = dict(
        um_per_px='Pixel size in um per pixel (from the sample key or --um-per-px; the TIFF has no calibration)',
        image_scale='Where the pixel size came from',
        pregnancy_mode='True = pregnancy mode (lymph node must also be dark in the red channel); False = non-pregnancy mode (green channel only)',
        lymph_node_red_od='Red OD a lymph-node core must exceed (pregnancy mode only)',
        blur_um='Gaussian smoothing before thresholding', bg_disk_um='Local background disk (> widest duct)',
        thr_low='Duct threshold: green OD above local background (low, hysteresis)',
        thr_high='Duct threshold: green OD above local background (high, hysteresis)',
        min_object_um2='Isolated specks smaller than this are ignored',
        lymph_node_od='Green OD that marks the lymph node', lymph_node_min_mm2='Minimum lymph node area',
        lymph_node_pad_um='Margin removed around the lymph node',
        min_bud_um='Smallest protrusion beyond the duct wall counted as a bud',
        max_bud_um='Largest protrusion counted as a bud; longer = a branch',
        max_tertiary_um='Longest terminal branch counted as a tertiary; longer ones are long ducts and counted as other branches',
        continue_deg='(not used: at a tip fork the straighter arm always continues the branch)',
        continue_gap_deg='(not used)',
        cross_arm_um='Branch points: how far along each arm its direction is measured when testing for a crossing',
        cross_near_um='Branch points: two 3-way junctions closer than this can together be one (split) crossing',
        cross_straight_deg='Branch points: the two lines through a crossing must each be straight to within this angle',
        cross_overlap_um='Branch points: two ducts running together for up to this far and splaying apart at both ends = crossing',
        cross_outward_deg='Branch points: at each end of such a stretch, both outer arms must point away from it by at least this angle',
        tertiary_free_tip='At a tip fork the straighter arm continues the branch so every tertiary ends in a free tip',
        edge_margin_um='A terminal branch whose tip is this close to the image edge or lymph node is counted as an other branch',
        branched_area_close_um='Gaps up to this size are closed when outlining the branched area',
        tissue_od='Green optical density separating fat pad from empty slide')
    for k, v in p.items():
        pw.append([k, v, meaning.get(k, '')])
    for r in pw.iter_rows(min_row=2):
        for c in r:
            c.font = norm
    pw.column_dimensions['A'].width = 22
    pw.column_dimensions['B'].width = 10
    pw.column_dimensions['C'].width = 95
    wb.save(xlsx)

# --------------------------------------------------------------------------
# Optional per-group report (both readouts)
# --------------------------------------------------------------------------
GROUP_MEASURES = [
    ('branch_points_n', 'Branch points per gland', 'Branch points', 1),
    ('branch_points_per_mm2', 'Branch points per mm²', 'Branch points per mm² of branched area', 1),
    ('tertiary_n', 'Tertiary branches (number per gland)', 'Tertiary branches', 2),
    ('buds_total_n', 'Buds (number per gland)', 'Buds', 2),
    ('total_duct_length_mm', 'Total epithelial tree length', 'mm', 2),
]
GROUP_COLOURS = ['#2a78d6', '#eb6834', '#1baf7a', '#8a63d2', '#e34948', '#eda100']

def group_report(summaries, groups_csv, out_dir, key_df=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from scipy import stats
    key = key_df if key_df is not None else pd.read_csv(groups_csv, dtype=str)
    key.columns = [c.strip().lower() for c in key.columns]
    if not {'gland', 'group'} <= set(key.columns):
        print('--groups: the CSV needs columns gland,group - group report skipped'); return
    key['gland'] = key.gland.str.strip().str.lstrip('#'); key['group'] = key.group.str.strip()
    D = pd.DataFrame(summaries)
    D['gland'] = D.gland.astype(str)
    D = D.merge(key[['gland', 'group']], on='gland', how='inner')
    if D.empty:
        print('--groups: no gland names matched the CSV - group report skipped'); return
    missing = sorted(set(key.gland) - set(D.gland))
    if missing:
        print('--groups: in the CSV but not analysed:', ', '.join(missing))
    order = [g for g in dict.fromkeys(key.group) if g in set(D.group)]
    D['tert_all_mm'] = D.tertiary_length_mm
    for c, l in (('other_length_mm', 'pct_other'), ('tert_all_mm', 'pct_tertiary'), ('bud_length_mm', 'pct_buds')):
        D[l] = 100 * D[c] / D.total_duct_length_mm
    col = {g: GROUP_COLOURS[i % len(GROUP_COLOURS)] for i, g in enumerate(order)}
    INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.edgecolor': INK2, 'xtick.color': INK2,
                         'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
    pf = lambda q: 'p < 0.001' if q < 0.001 else f'p = {q:.3f}'
    sf = lambda q: '***' if q < 0.001 else '**' if q < 0.01 else '*' if q < 0.05 else 'ns'
    rows = []

    def test(m):
        vals = [D[D.group == g][m].dropna().values for g in order]
        ok = [v for v in vals if len(v) >= 2]
        if len(order) == 2 and len(ok) == 2:
            return 'Welch t-test', stats.ttest_ind(vals[0], vals[1], equal_var=False)[1]
        if len(ok) >= 3 and len(ok) == len(vals):
            return 'one-way ANOVA', stats.f_oneway(*vals)[1]
        return None, np.nan

    fig, axs = plt.subplots(2, 3, figsize=(13 + 3.0 * max(0, len(order) - 2), 9.6), dpi=300, gridspec_kw=dict(hspace=0.5, wspace=0.42))
    rng = np.random.default_rng(1)
    for ax, (m, title, ylab, ro) in zip(axs.flat, GROUP_MEASURES):
        for i, g in enumerate(order):
            v = D[D.group == g][m].dropna().values
            if not len(v):
                continue
            mu = v.mean(); se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0
            ax.bar(i, mu, width=0.62, color=col[g], alpha=0.25, edgecolor=col[g], lw=1.2, zorder=1)
            ax.scatter(i + rng.uniform(-.12, .12, len(v)), v, s=30, color=col[g], edgecolor='white', lw=.7, zorder=3)
            ax.plot([i - .25, i + .25], [mu, mu], color=INK, lw=2, zorder=4); ax.plot([i, i], [mu - se, mu + se], color=INK, lw=1.2, zorder=4)
            rows.append(dict(readout=ro, measure=title, group=g, n=len(v), mean=mu, sem=se))
        tname, p = test(m)
        if tname:
            ax.text(0.02, 0.98, f'{tname}: {pf(p)} {sf(p)}', transform=ax.transAxes, va='top', fontsize=7.5,
                    bbox=dict(boxstyle='round,pad=0.3', fc='white', ec=GRID))
            rows.append(dict(readout=ro, measure=title, group='TEST: ' + tname, p=p))
            if len(order) >= 3:
                for a_, b_ in [(order[i], order[j]) for i in range(len(order)) for j in range(i + 1, len(order))]:
                    va, vb = D[D.group == a_][m].dropna(), D[D.group == b_][m].dropna()
                    if len(va) >= 2 and len(vb) >= 2:
                        rows.append(dict(readout=ro, measure=title, group=f'Welch t-test: {a_} vs {b_}', p=stats.ttest_ind(va, vb, equal_var=False)[1]))
        ax.set_xticks(range(len(order))); ax.set_xticklabels([f'{g}\nn={(D.group == g).sum()}' for g in order], fontsize=8.5)
        ax.set_xlim(-0.6, len(order) - 0.4); ax.set_ylim(0, max(D[m].max() * 1.3, 1e-9)); ax.set_ylabel(ylab)
        ax.yaxis.grid(True, color=GRID); ax.set_axisbelow(True)
        ax.set_title(f'{"ABCDE"[GROUP_MEASURES.index((m, title, ylab, ro))]}  {title}', loc='left', fontsize=9.5)
    ax = axs.flat[5]
    P = [('pct_other', 'Other branches', '#3a6fd8'), ('pct_tertiary', 'Tertiary branches', '#e34948'), ('pct_buds', 'Buds', '#eda100')]
    for i, g in enumerate(order):
        sub = D[D.group == g]; b = 0
        for m, l, c in P:
            v = sub[m].mean(); ax.bar(i, v, bottom=b, width=0.62, color=c, alpha=0.85, edgecolor='white', lw=1.5)
            ax.text(i, b + v / 2, f'{v:.0f}%', ha='center', va='center', fontsize=8, color='white' if c != '#eda100' else INK, fontweight='bold'); b += v
            rows.append(dict(readout=2, measure=f'{l} (% of tree length)', group=g, n=len(sub), mean=v, sem=sub[m].std(ddof=1) / np.sqrt(len(sub)) if len(sub) > 1 else 0))
    ax.set_xticks(range(len(order))); ax.set_xticklabels([f'{g}\nn={(D.group == g).sum()}' for g in order], fontsize=8.5)
    ax.set_xlim(-0.6, len(order) - 0.4); ax.set_ylim(0, 122); ax.set_yticks(range(0, 101, 20)); ax.set_ylabel('% of total tree length')
    ax.legend(handles=[Patch(color=c, alpha=0.85, label=l) for _, l, c in P[::-1]], frameon=False, fontsize=7.5, loc='upper center', ncol=3, bbox_to_anchor=(0.5, 1.0), columnspacing=1.0, handlelength=1.2)
    ax.set_title('F  Make-up of the tree (group mean)', loc='left', fontsize=9.5)
    fig.suptitle('Branch points (readout 1) and branch types (readout 2) by group (BuDDI ' + BUDDI_VERSION + ')', x=0.06, ha='left', fontsize=12, y=0.99)
    fig.text(0.06, 0.02, 'A–B = readout 1 (branch points); C–F = readout 2 (branch types). Each dot = one gland; column = mean, line = ±SEM. Two groups: Welch t-test; three or more: one-way ANOVA (pairwise Welch t-tests in '
             'BuDDI_group_stats.xlsx). * p<0.05, ** p<0.01, *** p<0.001.\nBranch point = duct junction (crossings of overlapping ducts removed) + bud origin. '
             'Total epithelial tree = tertiary + other + buds (centre-line length).', fontsize=7.5, color=INK2, va='top')
    fig.savefig(os.path.join(out_dir, 'BuDDI_group_report.png'), dpi=300, bbox_inches='tight', facecolor='white')
    fig.savefig(os.path.join(out_dir, 'BuDDI_group_report.pdf'), bbox_inches='tight', facecolor='white')
    plt.close(fig)
    with pd.ExcelWriter(os.path.join(out_dir, 'BuDDI_group_stats.xlsx')) as xw:
        pd.DataFrame(rows).round(4).to_excel(xw, sheet_name='Group means and tests', index=False)
        keep = ['gland', 'group', 'branch_points_n', 'branch_points_per_mm2', 'junctions_kept_n', 'bud_origins_n', 'crossings_n',
                'tertiary_n', 'buds_total_n', 'buds_on_tertiary_n', 'buds_on_other_n', 'other_n', 'total_duct_length_mm',
                'other_length_mm', 'tert_all_mm', 'bud_length_mm', 'pct_other', 'pct_tertiary', 'pct_buds', 'tertiary_length_median_um', 'branched_area_mm2']
        D[keep].round(3).to_excel(xw, sheet_name='Per gland', index=False)
    print('wrote BuDDI_group_report.png/.pdf and BuDDI_group_stats.xlsx')

def _run_one(args):
    path, p, out, sens = args
    t0 = time.time()
    r = analyse_image(path, p, out, sens)
    s = r[0]
    print(f"{s['gland']}: {s['branch_points_n']} branch points ({s['junctions_kept_n']} duct junctions + {s['bud_origins_n']} bud origins; "
          f"{s['crossings_n']} crossings removed) | {s['tertiary_n']} tertiary branches, {s['buds_total_n']} buds, "
          f"tree {s['total_duct_length_mm']:.1f} mm, branched area {s['branched_area_mm2']:.1f} mm2 [{time.time() - t0:.0f}s]", flush=True)
    return r

COARSE_UM = 5.0   # images coarser than this are resampled to 5 um/px (see analyse_image)
# Pixel sizes BuDDI has been tested at (4X stitched 2.61, 5X single field 2.14 um/px).
TESTED_UM_PER_PX = (2.0, 3.0)


def scale_warning(um):
    """Warning text if a pixel size lies outside the tested range, else None."""
    lo, hi = TESTED_UM_PER_PX
    if lo <= um <= hi:
        return None
    return (f'WARNING: pixel size {um} um/px is outside the tested range ({lo}-{hi} um/px; BuDDI was tuned '
            f'on 4X stitched images at 2.61 um/px and checked on 5X images at 2.14 um/px). Check the value is right '
            f'(e.g. not 26.1 for 2.61) and inspect the overlays; compare results only with images at the same pixel size.')


# --------------------------------------------------------------------------
# BuDDI batch layer: sample key, tidy outputs, provenance
# --------------------------------------------------------------------------
def parse_um(x):
    """'2.61', ' 2.61 ', '2.61 microns/pixel', '2,61' -> 2.61; anything else -> None."""
    m = re.fullmatch(r'\s*(\d+(?:[.,]\d+)?)\s*(?:(?:um|µm|micron|microns)\s*(?:/|per)\s*(?:px|pixel))?\s*', str(x), flags=re.I)
    if not m:
        return None
    v = float(m.group(1).replace(',', '.'))
    return v if v > 0 else None


def read_key(path):
    """Sample key (tab-separated). Column 1 = pixel size in um per pixel, column 2 = ID (matched
    to the number in the image file name). Every further column is kept as-is."""
    try:
        k = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False, comment=None, encoding='utf-8-sig')
    except UnicodeDecodeError:          # e.g. Excel "Text (Tab delimited)" saved in a Windows code page
        k = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False, comment=None, encoding='latin-1')
    k = k.loc[:, [c for c in k.columns if not str(c).startswith('Unnamed')]]
    if k.shape[1] < 2:
        sys.exit(f'{path}: the key needs at least 2 tab-separated columns (pixel size in um per pixel, ID). '
                 'Check that it is saved as tab-separated text, not comma-separated or .xlsx.')
    k.columns = ['um_per_px', 'gland'] + [str(c).strip() for c in k.columns[2:]]
    k = k[k.gland.str.strip() != ''].copy()
    k['gland'] = k.gland.map(lambda x: re.sub(r'\s+', '_', norm_id(x)))   # same rule as gland_name()
    um = [parse_um(v) for v in k.um_per_px]
    bad = [f'{g} ("{v}")' for g, v, u in zip(k.gland, k.um_per_px, um) if u is None]
    if bad:
        sys.exit(f'{path}: column 1 must be the pixel size in um per pixel (a number such as 2.61) for every '
                 f'sample; check: {", ".join(bad[:20])}'
                 + (' (since BuDDI 7.2.0 column 1 is the pixel size, not the magnification)'
                    if any(re.fullmatch(r'\s*\d+(\.\d+)?\s*[xX]\s*', str(v)) for v in k.um_per_px) else ''))
    k['um_per_px'] = [float(u) for u in um]
    dup = sorted(k.gland[k.gland.duplicated()].unique())
    if dup:
        sys.exit(f'{path}: these IDs appear more than once in the key: {", ".join(dup)}')
    for c in k.columns[2:]:
        if c.lower() in ('gland', 'batch', 'um_per_px', 'image_file', 'pregnancy_mode'):
            sys.exit(f'{path}: extra column name "{c}" is reserved by BuDDI - please rename it')
    return k


PREG_COL = 'pregnant'   # optional sample-key column: yes / no


def norm_yesno(x):
    """'yes', 'Y', 'TRUE', '1', 'pregnant' -> True; 'no', 'N', 'false', '0', 'non-pregnant' -> False; else None."""
    v = str(x).strip().lower().replace('_', '-').replace(' ', '-')
    if v in ('yes', 'y', 'true', 't', '1', 'pregnant', 'preg'):
        return True
    if v in ('no', 'n', 'false', 'f', '0', 'non-pregnant', 'nonpregnant', 'not-pregnant'):
        return False
    return None


def preg_column(key):
    """Name of the key's pregnancy column (case-insensitive 'pregnant'), or None."""
    for c in key.columns[2:]:
        if c.strip().lower() == PREG_COL:
            return c
    return None


def key_modes(key, path='key'):
    """{gland: True/False} from the key's pregnancy column; exits on blank / unreadable values."""
    c = preg_column(key)
    if c is None:
        return None
    m = {g: norm_yesno(v) for g, v in zip(key.gland, key[c])}
    bad = [g for g, v in m.items() if v is None]
    if bad:
        sys.exit(f'{path}: column "{c}" must be yes or no for every sample; check: {", ".join(bad[:20])}')
    return m


def ask_pregnant():
    """Interactive runs only: ask whether the glands are from pregnant mice."""
    print()
    while True:
        ans = input('Are these glands from pregnant mice? [y/n]: ').strip().lower()
        if ans in ('y', 'yes'):
            return True
        if ans in ('n', 'no'):
            return False
        print('  Please answer y or n.')


def write_tidy(out_dir, summaries, tdfs, bdfs, odfs, pdfs, meta):
    """Analysis-ready TSVs: key columns (incl. any extras) first, then measurements."""
    def tidy(df, fname):
        df = df.copy()
        df['gland'] = df['gland'].astype(str)
        df = meta.merge(df, on='gland', how='right')
        df.to_csv(os.path.join(out_dir, fname), sep='\t', index=False)
    tidy(pd.DataFrame(summaries), 'BuDDI_per_gland.tsv')
    for dfs, fn in ((tdfs, 'BuDDI_tertiaries.tsv'), (bdfs, 'BuDDI_buds.tsv'), (odfs, 'BuDDI_other_branches.tsv'), (pdfs, 'BuDDI_branch_points.tsv')):
        dfs = [d for d in dfs if len(d)]
        if dfs:
            tidy(pd.concat(dfs, ignore_index=True), fn)


def md5(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(chunk), b''):
            h.update(b)
    return h.hexdigest()


def provenance(images, p, extra_files):
    import importlib.metadata as md
    pk = {}
    for d in ('numpy', 'scipy', 'scikit-image', 'opencv-python-headless', 'opencv-python', 'networkx',
              'tifffile', 'pandas', 'openpyxl', 'matplotlib', 'pillow'):
        try:
            pk[d] = md.version(d)
        except md.PackageNotFoundError:
            pass
    commit = None
    try:
        import subprocess
        here = os.path.dirname(os.path.abspath(__file__))
        commit = subprocess.run(['git', '-C', here, 'describe', '--always', '--dirty', '--abbrev=12'],
                                capture_output=True, text=True, timeout=10).stdout.strip() or None
    except Exception:
        pass
    return dict(buddi_version=BUDDI_VERSION, git_commit=commit, script_md5=md5(os.path.abspath(__file__)),
                run_started=time.strftime('%Y-%m-%d %H:%M:%S %Z'), command=' '.join(sys.argv),
                python=platform.python_version(), platform=platform.platform(), host=platform.node(),
                slurm_job=os.environ.get('SLURM_JOB_ID'), slurm_array_task=os.environ.get('SLURM_ARRAY_TASK_ID'),
                packages=pk, params=dict(p),
                support_files={k: dict(file=os.path.abspath(v), md5=md5(v)) for k, v in extra_files.items() if v},
                inputs=[dict(gland=gland_name(f), file=os.path.abspath(f), md5=md5(f)) for f in images])


def add_sheets(xlsx, prov, meta):
    from openpyxl import load_workbook
    from openpyxl.styles import Font
    wb = load_workbook(xlsx)
    if meta is not None and len(meta):
        ws = wb.create_sheet('Sample key', 1)
        ws.append(list(meta.columns))
        for c in ws[1]:
            c.font = Font(bold=True)
        for r in meta.itertuples(index=False):
            ws.append(list(r))
    ws = wb.create_sheet('Provenance')
    for k in ('buddi_version', 'git_commit', 'script_md5', 'run_started', 'command', 'python', 'platform',
              'host', 'slurm_job', 'slurm_array_task'):
        ws.append([k, str(prov[k])])
    for k, v in prov['packages'].items():
        ws.append([k, v])
    for k, v in prov['support_files'].items():
        ws.append([k, v['file'], v['md5']])
    ws.append([]); ws.append(['gland', 'image file', 'md5'])
    for r in prov['inputs']:
        ws.append([r['gland'], r['file'], r['md5']])
    ws.column_dimensions['A'].width = 22; ws.column_dimensions['B'].width = 100
    wb.save(xlsx)


def merge_outputs(dirs, out):
    """Stack the tidy TSVs of several BuDDI output folders (e.g. one per batch)."""
    os.makedirs(out, exist_ok=True)
    for fn in ('BuDDI_per_gland.tsv', 'BuDDI_tertiaries.tsv', 'BuDDI_buds.tsv', 'BuDDI_other_branches.tsv', 'BuDDI_branch_points.tsv'):
        parts = [pd.read_csv(os.path.join(d, fn), sep='\t', dtype={'gland': str})
                 for d in dirs if os.path.exists(os.path.join(d, fn))]
        if parts:
            pd.concat(parts, ignore_index=True).to_csv(os.path.join(out, fn), sep='\t', index=False)
            print(f'merged {fn}: {sum(map(len, parts))} rows from {len(parts)} folders')
    prov = []
    for d in dirs:
        f = os.path.join(d, 'BuDDI_provenance.json')
        if os.path.exists(f):
            prov.append(dict(folder=os.path.abspath(d), **json.load(open(f))))
    json.dump(dict(merged=time.strftime('%Y-%m-%d %H:%M:%S %Z'), runs=prov),
              open(os.path.join(out, 'BuDDI_provenance_merged.json'), 'w'), indent=2, default=str)
    if len({(r['buddi_version'], r['git_commit'], r['script_md5']) for r in prov}) > 1:
        print('WARNING: the merged folders were produced by different BuDDI versions / commits - see BuDDI_provenance_merged.json')


def ask_um():
    """Interactive runs without a key: ask for the pixel size in um per pixel."""
    print()
    while True:
        v = input('Pixel size of these images in um per pixel (measured for your microscope, e.g. 2.61): ').strip()
        try:
            um = float(v)
            if um > 0:
                return um
        except ValueError:
            pass
        print('  Please enter a number greater than 0.')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('images', nargs='*')
    ap.add_argument('--file-list', default=None, help='text file, one image path per line (paths may contain spaces)')
    ap.add_argument('--key', default=None, help='sample key TSV: col 1 pixel size (um per pixel), col 2 ID, extra columns kept')
    ap.add_argument('--group-col', default=None, help='key column used for the group figure/statistics (optional)')
    ap.add_argument('--batch-name', default=None, help='label written into the batch column of the outputs')
    ap.add_argument('--merge', nargs='+', default=None, metavar='DIR', help='combine finished output folders into --out')
    ap.add_argument('--out', default='BuDDI_results')
    ap.add_argument('--pregnant', choices=['yes', 'no'], type=str.lower, default=None,
                    help='yes = pregnancy mode (lymph node must also be dark in the red channel); no = non-pregnancy mode. '
                         'Default: the key\'s "pregnant" column, else asked (interactive runs only)')
    ap.add_argument('--um-per-px', type=float, default=None,
                    help='pixel size in um per pixel (required without a key; with a key it must match the key)')
    ap.add_argument('--min-bud-um', type=float, default=PARAMS['min_bud_um'])
    ap.add_argument('--max-bud-um', type=float, default=PARAMS['max_bud_um'])
    ap.add_argument('--max-tertiary-um', type=float, default=PARAMS['max_tertiary_um'])
    ap.add_argument('--sensitivity', action='store_true')
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--groups', default=None, help='CSV with columns gland,group')
    a = ap.parse_args()
    if a.merge:
        return merge_outputs(a.merge, a.out)
    if a.file_list:
        a.images += [l.rstrip('\n') for l in open(a.file_list) if l.strip()]
    if not a.images:
        ap.error('no images given (positional paths or --file-list)')
    key = read_key(a.key) if a.key else None
    if key is not None:
        known = set(key.gland)
        nokey = [f for f in a.images if gland_name(f) not in known]
        if nokey:
            print('Not in the key, skipped:', ', '.join(os.path.basename(f) for f in nokey))
        a.images = [f for f in a.images if gland_name(f) in known]
        if not a.images:
            sys.exit('None of the images matched an ID in the key.')
        ums = sorted(set(key.set_index('gland').loc[[gland_name(f) for f in a.images], 'um_per_px']))
        if len(ums) > 1:
            sys.exit(f'Images in one run must share a pixel size; the key gives {ums} um/px. '
                     'Run them separately (Step01_setup.py splits batches by pixel size).')
        if a.um_per_px is not None and abs(a.um_per_px - ums[0]) > 1e-9:
            sys.exit(f'--um-per-px {a.um_per_px} disagrees with the key ({ums[0]} um/px) for these images.')
        a.um_per_px = ums[0]
        a.scale_label = f'from the sample key ({os.path.basename(a.key)})'
        km = key_modes(key, a.key)
        if km is not None:
            modes = sorted({km[gland_name(f)] for f in a.images})
            if len(modes) > 1:
                sys.exit('Images in one run must share a pregnancy mode, but the key marks some as pregnant and some '
                         'not. Run them separately (Step01_setup.py splits batches by pregnancy mode).')
            if a.pregnant is not None and (a.pregnant == 'yes') != modes[0]:
                sys.exit(f'--pregnant {a.pregnant} disagrees with the key\'s "{preg_column(key)}" column for these images.')
            a.pregnant = 'yes' if modes[0] else 'no'
    if a.pregnant is not None:
        preg = a.pregnant == 'yes'
    elif sys.stdin.isatty():
        preg = ask_pregnant()
    else:
        sys.exit('Pregnancy mode not given. Add --pregnant yes|no, or a "pregnant" (yes/no) column to the key.')
    print('Mode: ' + ('PREGNANCY' if preg else 'NON-PREGNANCY'))
    if a.um_per_px is not None:
        um, label = a.um_per_px, getattr(a, 'scale_label', 'given with --um-per-px')
    elif sys.stdin.isatty():
        um, label = ask_um(), 'entered when asked'
    else:
        sys.exit('Pixel size not given. Add a sample key (column 1 = um per pixel) or --um-per-px VALUE. '
                 'The TIFFs carry no usable calibration, and every rule BuDDI applies is a physical size.')
    print(f'Pixel size: {um} um per pixel ({label})')
    if scale_warning(um):
        print(scale_warning(um))
    if um > COARSE_UM:
        print(f'Note: {um} um/px is coarse. Each image will be cropped to the gland, cleaned of '
              f'slide marks outside the tissue and resampled to {COARSE_UM} um/px before analysis. '
              'Small buds (< ~50 um) are poorly resolved at this pixel size, so compare these '
              'results only with images taken at the same pixel size.')
    p = {**PARAMS, 'pregnancy_mode': preg, 'um_per_px': um, 'image_scale': label, 'min_bud_um': a.min_bud_um, 'max_bud_um': a.max_bud_um,
         'max_tertiary_um': a.max_tertiary_um}
    os.makedirs(a.out, exist_ok=True)
    names = [gland_name(f) for f in a.images]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        sys.exit(f'Two or more images map to the same gland ID: {", ".join(dup)}')
    batch = a.batch_name or os.path.basename(os.path.normpath(a.out))
    meta = pd.DataFrame(dict(gland=names, batch=batch, image_file=[os.path.basename(f) for f in a.images],
                             um_per_px=um, pregnancy_mode='yes' if preg else 'no'))
    if key is not None:
        meta = meta.merge(key.drop(columns='um_per_px'), on='gland', how='left')
        meta = meta[['gland', 'batch', 'um_per_px', 'pregnancy_mode', 'image_file'] + list(key.columns[2:])]
    prov = provenance(a.images, p, dict(key=a.key))
    with open(os.path.join(a.out, 'BuDDI_provenance.json'), 'w') as f:
        json.dump(prov, f, indent=2, default=str)
    jobs = [(path, p, a.out, a.sensitivity) for path in a.images]
    if a.workers > 1 and len(jobs) > 1:
        from multiprocessing import Pool
        with Pool(min(a.workers, len(jobs))) as pool:
            results = pool.map(_run_one, jobs, chunksize=1)
    else:
        results = [_run_one(j) for j in jobs]
    summaries = [r[0] for r in results]
    tdfs, bdfs, odfs, pdfs = [r[1] for r in results], [r[2] for r in results], [r[3] for r in results], [r[5] for r in results]
    sens = [x for r in results for x in r[4]]
    if len(summaries) >= 3:
        med = np.median([s['qc_duct_contrast'] for s in summaries])
        for s in summaries:
            if abs(s['qc_duct_contrast'] - med) > 0.25 * med:
                print(f"QC FLAG {s['gland']}: duct stain contrast {s['qc_duct_contrast']:.3f} vs batch median {med:.3f} "
                      "- check its overlay; a much paler or darker stain can shift what is detected")
    write_workbook(os.path.join(a.out, 'BuDDI_results.xlsx'), summaries, tdfs, bdfs, odfs, sens, p, pdfs)
    add_sheets(os.path.join(a.out, 'BuDDI_results.xlsx'), prov, meta)
    write_tidy(a.out, summaries, tdfs, bdfs, odfs, pdfs, meta)
    print('wrote', os.path.join(a.out, 'BuDDI_results.xlsx'), '+ BuDDI_*.tsv tables')
    if a.group_col:
        if a.group_col not in meta.columns:
            print(f'--group-col {a.group_col}: no such key column - group report skipped')
        else:
            g = meta[['gland', a.group_col]].rename(columns={a.group_col: 'group'})
            g = g[g.group.astype(str).str.strip() != '']
            group_report(summaries, None, a.out, key_df=g)
    elif a.groups:
        group_report(summaries, a.groups, a.out)

if __name__ == '__main__':
    main()
