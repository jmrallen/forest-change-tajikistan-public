"""
KH-9 HEXAGON texture segmentation pipeline

Overview: this script segments KH-9 imagery using superpixels, and then calculates per-superpixel GLCM texture metrics. 
The output is a 28-band raster stack, with each band containing a unique "feature", that is, an independent variable 
that can be used as input to a random forest model. 

Quick start: if you would like to run the script on your own data, proceed to the bottom of the file (line 452) and 
edit the 'Entry point' section to specify the input and output paths. 
"""

# Packages

import argparse
import heapq
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import ExitStack

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject
from rasterio.windows import Window
from scipy import ndimage as ndi
from skimage.feature import graycomatrix

# Configuration

# Constants
GLCM_LEVELS = 64
GLCM_ANGLES = [0, np.pi / 4, np.pi / 2, 3 * np.pi / 4]
N_ANGLES    = len(GLCM_ANGLES)

# SNIC parameters 
SUPERPIXEL_SIZE_PX  = 10    # seed grid spacing (pixels)
SNIC_CONNECTIVITY   = 8     # 4 or 8
SNIC_M_RAW          = 10.0
TILE_OVERLAP = 3 * SUPERPIXEL_SIZE_PX  # 30 px
BAND_NAMES = [
    "b1",
    "b1_asm", "b1_contrast", "b1_corr", "b1_var", "b1_idm",
    "b1_savg", "b1_svar", "b1_sent", "b1_ent", "b1_dvar", "b1_dent",
    "b1_imcorr1",
]

# SNIC superpixel segmentation

# Reference: Achanta & Süsstrunk, "Superpixels and Polygons Using Simple Non-Iterative Clustering", CVPR 2017.
# This approach is a simplified version of the SNIC algorithm, which is implemented in Google Earth Engine. 

if SNIC_CONNECTIVITY == 8:
    _NBRS = ((-1,-1),(-1,0),(-1,1),(0,-1),(0,1),(1,-1),(1,0),(1,1))
else:
    _NBRS = ((-1,0),(1,0),(0,-1),(0,1))
_M_OVER_S2 = (SNIC_M_RAW / SUPERPIXEL_SIZE_PX) ** 2  # (M/S)²

# Squared SNIC distance 
def _snic_dist(I_pix, I_cls, r_pix, r_cls, c_pix, c_cls):
    di = I_pix - I_cls          # raw uint8 difference
    dr = r_pix - r_cls
    dc = c_pix - c_cls
    return di * di + _M_OVER_S2 * (dr * dr + dc * dc)

# SNIC superpixel segmentation of a 2-D uint8 image.

# For origin_r, origin_c: global pixel coordinate of the top-left corner of `image`. 
# Seeds are placed on a grid anchored to (0, 0) globally so that tiles with different 
# origins agree on seed positions in their shared overlap region, eliminating stitching 
# seams at tile boundaries. This function returns a (H, W) int32 label array (1-indexed, no gaps).

def snic(image, origin_r=0, origin_c=0):
    H, W   = image.shape
    img    = image.astype(np.float32)
    labels = np.full((H, W), -1, dtype=np.int32)
    step = SUPERPIXEL_SIZE_PX
    half = step // 2
    max_k = ((H // step) + 2) * ((W // step) + 2)

    # Per-cluster running stats
    cr = np.empty(max_k, dtype=np.float64)
    cc = np.empty(max_k, dtype=np.float64)
    cI = np.empty(max_k, dtype=np.float64)
    cn = np.empty(max_k, dtype=np.int32)

    queue = []
    k = 0

    # Global seed grid
    n_r     = max(0, (origin_r - half + step - 1) // step)
    first_r = half + n_r * step - origin_r
    n_c     = max(0, (origin_c - half + step - 1) // step)
    first_c = half + n_c * step - origin_c

    seed_rows = list(range(first_r, H, step))
    seed_cols = list(range(first_c, W, step))

    for sr in seed_rows:
        for sc in seed_cols:
            labels[sr, sc] = k
            cr[k] = float(sr)
            cc[k] = float(sc)
            cI[k] = float(img[sr, sc])
            cn[k] = 1
            for dr, dc in _NBRS:
                nr = sr + dr; nc = sc + dc
                if 0 <= nr < H and 0 <= nc < W:
                    d = _snic_dist(img[nr, nc], cI[k], nr, cr[k], nc, cc[k])
                    heapq.heappush(queue, (d, nr, nc, k))
            k += 1

    # Priority-queue expansion
    while queue:
        _, r, c, lab = heapq.heappop(queue)
        if labels[r, c] >= 0:
            continue
        labels[r, c] = lab
        n        = cn[lab] + 1
        cn[lab]  = n
        cI[lab] += (img[r, c]   - cI[lab]) / n
        cr[lab] += (float(r)    - cr[lab]) / n
        cc[lab] += (float(c)    - cc[lab]) / n
        for dr, dc in _NBRS:
            nr = r + dr; nc = c + dc
            if 0 <= nr < H and 0 <= nc < W and labels[nr, nc] < 0:
                d = _snic_dist(img[nr, nc], cI[lab], nr, cr[lab], nc, cc[lab])
                heapq.heappush(queue, (d, nr, nc, lab))

    # Assign any remaining unlabeled pixels
    if (labels < 0).any():
        sr_arr = np.array(seed_rows, dtype=np.float32)
        sc_arr = np.array(seed_cols, dtype=np.float32)
        for r, c in np.argwhere(labels < 0):
            ri = int(np.argmin(np.abs(sr_arr - r)))
            ci = int(np.argmin(np.abs(sc_arr - c)))
            labels[r, c] = ri * len(sc_arr) + ci

    return labels + 1  # 1-indexed

# Module-level precomputed grids
_L = GLCM_LEVELS
_i = np.arange(_L, dtype=np.float64)
_I2d, _J2d    = np.meshgrid(_i, _i, indexing="ij")
_diff_sq       = (_I2d - _J2d) ** 2
_IDM_W         = 1.0 / (1.0 + _diff_sq)
_I3d           = _I2d[:, :, np.newaxis]
_J3d           = _J2d[:, :, np.newaxis]
_diff_sq3d     = _diff_sq[:, :, np.newaxis]
_IDM_W3d       = _IDM_W[:, :, np.newaxis]
_Ii            = _I2d.astype(np.int32)
_Ji            = _J2d.astype(np.int32)
_IJ_sum_flat   = (_Ii + _Ji).ravel()
_IJ_diff_flat  = np.abs(_Ii - _Ji).ravel()
_k_sum         = np.arange(2 * (_L - 1) + 1, dtype=np.float64)
_k_diff        = np.arange(_L, dtype=np.float64)


# GLCM metrics for one superpixel

# 12 GLCM metrics from a 2D uint8 patch belonging to one superpixel
def _glcm_metrics(pixels_2d):
    if pixels_2d.size < 4:
        return [0.0] * 12

    img = (pixels_2d.astype(np.float32) / 255.0 * (_L - 1)).astype(np.uint8)
    P   = graycomatrix(img, distances=[1], angles=GLCM_ANGLES,
                       levels=_L, symmetric=True, normed=True)[:, :, 0, :]  # (L,L,4)

    # Vectorised over angles 
    mu_i  = (_I3d * P).sum(axis=(0, 1))
    mu_j  = (_J3d * P).sum(axis=(0, 1))
    var_i = (P * (_I3d - mu_i) ** 2).sum(axis=(0, 1))
    sig_i = np.sqrt(np.maximum(var_i, 1e-15))
    sig_j = np.sqrt(np.maximum((P * (_J3d - mu_j) ** 2).sum(axis=(0, 1)), 1e-15))

    asm_v      = (P ** 2).sum(axis=(0, 1))
    contrast_v = (P * _diff_sq3d).sum(axis=(0, 1))
    corr_v     = (P * (_I3d - mu_i) * (_J3d - mu_j)).sum(axis=(0, 1)) / (sig_i * sig_j)
    idm_v      = (P * _IDM_W3d).sum(axis=(0, 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        ent_v = -(P * np.log(np.where(P > 0, P, 1.0))).sum(axis=(0, 1))

    # Bincount-based metrics
    savg_v = np.empty(N_ANGLES); svar_v = np.empty(N_ANGLES); sent_v = np.empty(N_ANGLES)
    dvar_v = np.empty(N_ANGLES); dent_v = np.empty(N_ANGLES); imc1_v = np.empty(N_ANGLES)

    for a in range(N_ANGLES):
        p_flat = P[:, :, a].ravel()

        pxy    = np.bincount(_IJ_sum_flat,  weights=p_flat, minlength=len(_k_sum))
        mu_xy  = np.dot(_k_sum, pxy)
        savg_v[a] = mu_xy
        svar_v[a] = np.dot(pxy, (_k_sum - mu_xy) ** 2)
        with np.errstate(divide="ignore", invalid="ignore"):
            sent_v[a] = -np.dot(pxy, np.log(np.where(pxy > 0, pxy, 1.0)))

        pdiff  = np.bincount(_IJ_diff_flat, weights=p_flat, minlength=_L)
        mu_d   = np.dot(_k_diff, pdiff)
        dvar_v[a] = np.dot(pdiff, (_k_diff - mu_d) ** 2)
        with np.errstate(divide="ignore", invalid="ignore"):
            dent_v[a] = -np.dot(pdiff, np.log(np.where(pdiff > 0, pdiff, 1.0)))

        P_a = P[:, :, a]
        px  = P_a.sum(axis=1); py = P_a.sum(axis=0)
        with np.errstate(divide="ignore", invalid="ignore"):
            hxy  = -(P_a * np.log(np.where(P_a > 0, P_a, 1.0))).sum()
            opxy = np.outer(px, py)
            hxy1 = -(P_a * np.log(np.where(opxy > 0, opxy, 1.0))).sum()
            hx   = -(px * np.log(np.where(px > 0, px, 1.0))).sum()
            hy   = -(py * np.log(np.where(py > 0, py, 1.0))).sum()
        imc1_v[a] = (hxy - hxy1) / max(hx, hy, 1e-15)

    return [
        float(asm_v.mean()),      float(contrast_v.mean()), float(corr_v.mean()),
        float(var_i.mean()),      float(idm_v.mean()),      float(savg_v.mean()),
        float(svar_v.mean()),     float(sent_v.mean()),     float(ent_v.mean()),
        float(dvar_v.mean()),     float(dent_v.mean()),     float(imc1_v.mean()),
    ]


# Tile processor: convert per-superpixel GLCM metrics to pixel space

def process_tile(band_uint8, origin_r=0, origin_c=0, core_slice=None, landsat_bands=None):
    timings = {}

    # SNIC
    t0 = time.perf_counter()
    labels = snic(band_uint8, origin_r, origin_c)
    timings["snic"] = time.perf_counter() - t0

    # Segment IDs that contribute to the output region
    if core_slice is not None:
        r0, c0, r1, c1 = core_slice
        seg_ids = np.unique(labels[r0:r1, c0:c1])
    else:
        seg_ids = np.unique(labels)

    # Per-superpixel GLCM
    t0 = time.perf_counter()
    seg_metrics = np.zeros((len(seg_ids), 12), dtype=np.float32)

    for s_idx, sid in enumerate(seg_ids):
        mask = labels == sid
        rows = np.where(mask.any(axis=1))[0]
        cols = np.where(mask.any(axis=0))[0]
        if rows.size == 0:
            continue
        patch      = band_uint8[rows[0]:rows[-1]+1, cols[0]:cols[-1]+1]
        patch_mask = mask[rows[0]:rows[-1]+1, cols[0]:cols[-1]+1]
        seg_metrics[s_idx] = _glcm_metrics(np.where(patch_mask, patch, 0).astype(np.uint8))
    timings["glcm"] = time.perf_counter() - t0

    # Broadcast segment means to pixel space
    t0 = time.perf_counter()
    max_label = int(labels.max()) + 1
    n_ls = landsat_bands.shape[0] if landsat_bands is not None else 0

    lut = np.zeros((max_label, 13 + n_ls), dtype=np.float32)
    b1_means = ndi.mean(band_uint8.astype(np.float64), labels=labels, index=seg_ids)
    lut[seg_ids, 0]    = b1_means
    lut[seg_ids, 1:13] = seg_metrics
    if landsat_bands is not None:
        for b_idx in range(n_ls):
            lut[seg_ids, 13 + b_idx] = ndi.mean(
                landsat_bands[b_idx].astype(np.float64), labels=labels, index=seg_ids)

    # Index LUT and crop to core in one step to avoid materialising the full padded stack when core_slice is set.
    if core_slice is not None:
        r0, c0, r1, c1 = core_slice
        stack = lut[labels[r0:r1, c0:c1]].transpose(2, 0, 1).copy()
    else:
        stack = lut[labels].transpose(2, 0, 1).copy()
    timings["aggregation"] = time.perf_counter() - t0

    return stack, timings


# Define the worker

def _tile_worker(args):
    band_data, origin_r, origin_c, core_slice, col_off, row_off, tile_w, tile_h, landsat = args
    result, timings = process_tile(band_data, origin_r, origin_c, core_slice, landsat)
    return result, timings, (col_off, row_off, tile_w, tile_h)


# Main pipeline

def run_pipeline(input_path, output_path, landsat_path=None, aux_paths=None,
                 tile_size=512, n_workers=1):
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)
    if os.path.exists(output_path):
        os.remove(output_path)

    cumulative  = {"glcm": 0.0, "snic": 0.0, "aggregation": 0.0, "io": 0.0}
    pipeline_start = time.perf_counter()

    # Collect all auxiliary raster paths: Landsat first if available
    all_aux_paths = ([landsat_path] if landsat_path else []) + list(aux_paths or [])

    with ExitStack() as es:
        src      = es.enter_context(rasterio.open(input_path))
        aux_srcs = [es.enter_context(rasterio.open(p)) for p in all_aux_paths]

        profile  = src.profile.copy()
        H, W     = src.height, src.width
        input_mb = os.path.getsize(input_path) / 1e6

        # Build band names from filename stems so output is self-describing
        aux_band_names = []
        for path, asrc in zip(all_aux_paths, aux_srcs):
            stem = os.path.splitext(os.path.basename(path))[0]
            aux_band_names += [f"{stem}_b{i}" for i in range(1, asrc.count + 1)]

        n_aux  = sum(s.count for s in aux_srcs)
        n_out  = 13 + n_aux
        band_names = BAND_NAMES + aux_band_names

        profile.update(count=n_out, dtype="float32", compress="lzw",
                       tiled=True, blockxsize=tile_size, blockysize=tile_size,
                       bigtiff="YES")

        # Core windows (what gets written to output — no overlap)
        windows = [
            Window(col_off, row_off,
                   min(tile_size, W - col_off),
                   min(tile_size, H - row_off))
            for row_off in range(0, H, tile_size)
            for col_off in range(0, W, tile_size)
        ]
        total = len(windows)
        aux_info = f"  |  aux bands: {n_aux}" if n_aux else ""
        print(f"Image: {W}x{H} px  |  {input_mb:.1f} MB  |  "
              f"{total} tiles ({tile_size}px, overlap={TILE_OVERLAP}px)  |  "
              f"workers: {n_workers}{aux_info}")

        def _read_padded(win):
            pr0 = max(0, win.row_off - TILE_OVERLAP)
            pc0 = max(0, win.col_off - TILE_OVERLAP)
            pr1 = min(H, win.row_off + win.height + TILE_OVERLAP)
            pc1 = min(W, win.col_off + win.width  + TILE_OVERLAP)
            pad_win = Window(pc0, pr0, pc1 - pc0, pr1 - pr0)
            band = src.read(1, window=pad_win)
            core_slice = (win.row_off - pr0, win.col_off - pc0,
                          win.row_off - pr0 + win.height,
                          win.col_off - pc0 + win.width)
            if aux_srcs:
                tile_tf = rasterio.windows.transform(pad_win, src.transform)
                parts = []
                for asrc in aux_srcs:
                    tile = np.zeros(
                        (asrc.count, pad_win.height, pad_win.width), dtype=np.float32)
                    for b in range(1, asrc.count + 1):
                        reproject(
                            source=rasterio.band(asrc, b),
                            destination=tile[b - 1],
                            src_transform=asrc.transform,
                            src_crs=asrc.crs,
                            dst_transform=tile_tf,
                            dst_crs=src.crs,
                            resampling=Resampling.bilinear,
                        )
                    parts.append(tile)
                aux_tile = np.concatenate(parts, axis=0)
            else:
                aux_tile = None
            return band, pr0, pc0, core_slice, aux_tile

        with rasterio.open(output_path, "w", **profile) as dst:

            if n_workers == 1:
                # Single-process
                for idx, win in enumerate(windows, 1):
                    t_io = time.perf_counter()
                    band, orig_r, orig_c, core_slice, landsat_tile = _read_padded(win)
                    cumulative["io"] += time.perf_counter() - t_io

                    result, timings = process_tile(band, orig_r, orig_c, core_slice, landsat_tile)
                    for k in ("glcm", "snic", "aggregation"):
                        cumulative[k] += timings[k]

                    t_io = time.perf_counter()
                    dst.write(result, window=win)
                    cumulative["io"] += time.perf_counter() - t_io

                    print(f"  {idx}/{total}  glcm={timings['glcm']:.1f}s  "
                          f"snic={timings['snic']:.2f}s", flush=True)

            else:
                max_inflight = n_workers * 2
                completed    = 0

                with ProcessPoolExecutor(max_workers=n_workers) as pool:
                    pending  = {}
                    win_iter = iter(windows)

                    def _submit_next():
                        win = next(win_iter, None)
                        if win is None:
                            return
                        t = time.perf_counter()
                        band, orig_r, orig_c, core_slice, landsat_tile = _read_padded(win)
                        cumulative["io"] += time.perf_counter() - t
                        args = (band, orig_r, orig_c, core_slice,
                                win.col_off, win.row_off, win.width, win.height,
                                landsat_tile)
                        pending[pool.submit(_tile_worker, args)] = win

                    # Seed the pool
                    for _ in range(min(max_inflight, total)):
                        _submit_next()

                    while pending:
                        fut = next(as_completed(pending))
                        win = pending.pop(fut)
                        result, timings, _ = fut.result()
                        for k in ("glcm", "snic", "aggregation"):
                            cumulative[k] += timings[k]

                        t_io = time.perf_counter()
                        dst.write(result, window=win)
                        cumulative["io"] += time.perf_counter() - t_io

                        completed += 1
                        print(f"  {completed}/{total}  "
                              f"glcm={timings['glcm']:.1f}s  "
                              f"snic={timings['snic']:.2f}s", flush=True)

                        _submit_next()  # keep pool fed

    total_elapsed = time.perf_counter() - pipeline_start

    print("\n--- Benchmark ---")
    print(f"{'Stage':<22} {'Time (s)':>10} {'% Total':>10}")
    print("-" * 44)
    for stage, label in [("snic", "SNIC segmentation"),
                          ("glcm", "GLCM texture"),
                          ("aggregation", "Aggregation"),
                          ("io", "I/O")]:
        t = cumulative[stage]
        print(f"{label:<22} {t:>10.2f} {100*t/total_elapsed:>9.1f}%")
    print("-" * 44)
    print(f"{'Total':<22} {total_elapsed:>10.2f} {'100.0%':>10}")

    gb = input_mb / 1e3
    if gb > 0:
        secs_per_gb   = total_elapsed / gb
        hours_100gb   = secs_per_gb * 100 / 3600
        print(f"\nInput: {input_mb:.1f} MB  |  {secs_per_gb:.0f} s/GB  |  "
              f"100 GB estimate: ~{hours_100gb:.1f} h (single-core equivalent)")
    print(f"Output: {output_path}  ({n_out} bands: {', '.join(band_names)})")


# Entry point: define I/O paths

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="KH-9 GLCM + SNIC pipeline")
    parser.add_argument("--input",     default="assets/image.tif")
    parser.add_argument("--output",    default="output/stack.tif")
    parser.add_argument("--landsat",   default=None,
                        help="Landsat composite GeoTIFF (any CRS/resolution; resampled per tile)")
    parser.add_argument("--aux",       nargs="*", default=[],
                        help="Additional raster(s) to average per superpixel (e.g. DEM, slope)")
    parser.add_argument("--tile-size", type=int, default=512)
    parser.add_argument("--workers",   type=int, default=1,
                        help="Parallel worker processes (set to $SLURM_CPUS_PER_TASK on HPC)")
    args = parser.parse_args()
    run_pipeline(args.input, args.output, args.landsat, args.aux, args.tile_size, args.workers)
