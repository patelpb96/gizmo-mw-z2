"""
Render GIZMO snapshots of the z~2 Milky Way progenitor into movie frames.

Each frame:
  [left]  face-on composite: cold gas (amber/magenta), warm/hot gas (blue), old stars (faint gold), young stars (white-blue)
  [right-top]    edge-on composite, same colouring
  [right-bottom] star-formation rate vs time with a moving marker
Labels: elapsed time (Myr) and the corresponding redshift, starting at z = 2.

Projection: each particle is splatted with a Gaussian of width ~ its kernel size, by grouping
particles into log-spaced smoothing-length bins and gaussian-filtering a histogram per bin.
"""
import argparse
import glob
import os
from multiprocessing import Pool

import h5py
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

T_UNIT_MYR = 977.8
Z0 = 2.0
H0, OM, OL = 70.0, 0.3, 0.7


def cosmic_time_gyr(z):
    a = 1.0 / (1 + z)
    H0_gyr = H0 / 977.8  # km/s/Mpc -> 1/Gyr
    return 2.0 / (3 * H0_gyr * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / OM) * a ** 1.5)


T_Z0 = cosmic_time_gyr(Z0)


def z_at(t_myr):
    target = T_Z0 + t_myr / 1000.0
    return brentq(lambda z: cosmic_time_gyr(z) - target, 0.0, 20.0)


def splat(x, y, w, h, extent, npix):
    """project weights w at (x,y) with Gaussian kernels of width h onto an npix grid over extent"""
    (x0, x1), (y0, y1) = extent
    nx, ny = npix
    dx = (x1 - x0) / nx
    img = np.zeros((nx, ny))
    m = (x > x0 - 3 * h) & (x < x1 + 3 * h) & (y > y0 - 3 * h) & (y < y1 + 3 * h)
    x, y, w, h = x[m], y[m], w[m], h[m]
    if len(x) == 0:
        return img
    sig = np.clip(h / dx * 0.5, 0.5, 60)          # kernel radius -> Gaussian sigma in pixels
    edges = np.geomspace(0.5, 60.0001, 18)
    idx = np.clip(np.digitize(sig, edges) - 1, 0, len(edges) - 2)
    for b in range(len(edges) - 1):
        s = idx == b
        if not s.any():
            continue
        H, _, _ = np.histogram2d(x[s], y[s], bins=npix, range=extent, weights=w[s])
        sb = np.sqrt(edges[b] * edges[b + 1])
        img += gaussian_filter(H, sb, mode="constant") if sb > 0.6 else H
    return img / dx ** 2


def star_h(pos, k=8):
    tree = cKDTree(pos)
    d, _ = tree.query(pos, k=k + 1)
    return d[:, -1]


def find_center(pos, mass):
    c = np.average(pos, axis=0, weights=mass)
    r = 20.0
    for _ in range(12):
        s = np.linalg.norm(pos - c, axis=1) < r
        if s.sum() < 100:
            break
        c = np.average(pos[s], axis=0, weights=mass[s])
        r *= 0.75
    return c


def tone(img, lo, hi):
    """log stretch to [0,1]"""
    v = (np.log10(img + 1e-30) - lo) / (hi - lo)
    return np.clip(v, 0, 1)


def load(fn):
    with h5py.File(fn, "r") as f:
        t = f["Header"].attrs["Time"]
        g = f["PartType0"]
        gas = dict(pos=g["Coordinates"][:].astype(np.float64), m=g["Masses"][:], h=g["KernelMaxRadius"][:],
                   T=g["Temperature"][:])
        old_pos, old_m = [], []
        for pt in ("PartType2", "PartType3"):
            if pt in f:
                old_pos.append(f[pt]["Coordinates"][:]); old_m.append(f[pt]["Masses"][:])
        new = None
        if "PartType4" in f and f["PartType4"]["Coordinates"].shape[0] > 0:
            p4 = f["PartType4"]
            new = dict(pos=p4["Coordinates"][:].astype(np.float64), m=p4["Masses"][:],
                       age=(t - p4["StellarFormationTime"][:]) * T_UNIT_MYR)
    return t, gas, np.vstack(old_pos).astype(np.float64), np.concatenate(old_m), new


def composite(gas, old, oldm, oldh, new, newh, axes, extent, npix, scale):
    """build an RGB image for the projection onto the given axes (i, j)"""
    i, j = axes
    gx, gy = gas["pos"][:, i], gas["pos"][:, j]
    cold = gas["T"] < 3e4
    # surface densities in Msun/pc^2 (mass unit 1e10 Msun, length kpc -> 1e10/1e6 = 1e4)
    sc = splat(gx[cold], gy[cold], gas["m"][cold] * 1e4, gas["h"][cold], extent, npix)
    sh = splat(gx[~cold], gy[~cold], gas["m"][~cold] * 1e4, gas["h"][~cold], extent, npix)
    so = splat(old[:, i], old[:, j], oldm * 1e4, oldh, extent, npix)
    c = tone(sc, 0.3 + scale, 3.4 + scale) ** 1.6
    hh = 0.9 * tone(sh, 0.4 + scale, 2.4 + scale) ** 1.3
    o = 0.8 * tone(so, 1.0 + scale, 4.0 + scale) ** 1.3
    # cold gas: amber -> magenta-white at high column; hot gas: deep blue/cyan; old stars: faint gold
    R = 1.00 * c ** 0.9 + 0.10 * hh + 0.35 * o
    Gc = 0.55 * c ** 1.3 + 0.35 * hh ** 1.2 + 0.28 * o
    B = 0.25 * c ** 2.5 + 0.95 * hh + 0.12 * o
    img = np.stack([R, Gc, B], axis=-1)
    if new is not None:
        young = new["age"] < 10.0
        if young.any():
            sy = splat(new["pos"][young, i], new["pos"][young, j], new["m"][young] * 1e4, newh[young], extent, npix)
            y = tone(sy, 0.0 + scale, 2.5 + scale)
            img += np.stack([0.75 * y, 0.85 * y, 1.0 * y], axis=-1)
    img = 1 - np.exp(-1.8 * img)                 # soft highlight compression
    return np.transpose(np.clip(img, 0, 1), (1, 0, 2))


def render(job):
    fn, out, sfr_t, sfr_v, tmax_myr = job
    t, gas, old, oldm, new = load(fn)
    t_myr = t * T_UNIT_MYR
    allpos = np.vstack([old, gas["pos"]] + ([new["pos"]] if new is not None else []))
    allm = np.concatenate([oldm, gas["m"]] + ([new["m"]] if new is not None else []))
    c = find_center(allpos, allm)
    gas["pos"] -= c; old -= c
    oldh = np.maximum(star_h(old), 0.03)
    newh = None
    if new is not None:
        new["pos"] -= c
        newh = np.maximum(star_h(new["pos"]) if len(new["m"]) > 9 else np.full(len(new["m"]), 0.05), 0.02)

    W = 16.0  # half-width, kpc
    face = composite(gas, old, oldm, oldh, new, newh, (0, 1), [[-W, W], [-W, W]], (1000, 1000), 0.0)
    edge = composite(gas, old, oldm, oldh, new, newh, (0, 2), [[-W, W], [-W / 2, W / 2]], (1000, 500), 0.25)

    fig = plt.figure(figsize=(19.2, 10.8), dpi=100, facecolor="black")
    axf = fig.add_axes([0.012, 0.03, 0.52, 0.925])
    axf.imshow(face, origin="lower", extent=[-W, W, -W, W], interpolation="bilinear")
    axe = fig.add_axes([0.555, 0.43, 0.43, 0.53])
    axe.imshow(edge, origin="lower", extent=[-W, W, -W / 2, W / 2], interpolation="bilinear", aspect="equal")
    for ax in (axf, axe):
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_color("#333")
    # scale bar
    axf.plot([-W + 1.5, -W + 6.5], [-W + 1.5, -W + 1.5], color="w", lw=2.5)
    axf.text(-W + 4, -W + 2.0, "5 kpc", color="w", ha="center", va="bottom", fontsize=15)
    axf.text(-W + 1.2, W - 1.4, "face-on", color="#bbb", fontsize=14, va="top")
    axe.text(-W + 0.8, W / 2 - 0.7, "edge-on", color="#bbb", fontsize=14, va="top")

    zz = z_at(t_myr)
    fig.text(0.555, 0.385, "Milky Way progenitor at z ≈ 2", color="w", fontsize=24, weight="bold")
    fig.text(0.555, 0.34, f"t = {t_myr:6.1f} Myr      z = {zz:.3f}", color="#ffd27f", fontsize=22, family="monospace")
    fig.text(0.555, 0.305, "GIZMO  ·  meshless finite-mass hydro  ·  cooling + z=2 UVB  ·  SF + mechanical SNe",
             color="#999", fontsize=12.5)
    fig.text(0.555, 0.28, "M_halo 3e11 M☉  ·  gas 2.1e10 M☉ (55% of disk)  ·  4.9e5 particles",
             color="#999", fontsize=12.5)

    axs = fig.add_axes([0.6, 0.06, 0.375, 0.18], facecolor="black")
    axs.plot(sfr_t, sfr_v, color="#555", lw=1.2)
    s = sfr_t <= t_myr
    axs.plot(sfr_t[s], sfr_v[s], color="#7fd4ff", lw=2)
    axs.plot([t_myr], [np.interp(t_myr, sfr_t, sfr_v)], "o", color="w", ms=6)
    axs.set_xlim(0, tmax_myr); axs.set_ylim(0, max(1, np.nanmax(sfr_v) * 1.1))
    axs.set_xlabel("time [Myr]", color="#ccc", fontsize=12); axs.set_ylabel("SFR [M☉/yr]", color="#ccc", fontsize=12)
    axs.tick_params(colors="#aaa", labelsize=10)
    for sp in axs.spines.values():
        sp.set_color("#555")
    # legend swatches
    for k, (lab, col) in enumerate([("cold gas", "#ffb050"), ("hot gas", "#4f8cff"), ("young stars", "#e8f0ff"), ("old stars", "#8a7440")]):
        fig.text(0.555 + 0.105 * k, 0.245, "●", color=col, fontsize=16)
        fig.text(0.568 + 0.105 * k, 0.247, lab, color="#bbb", fontsize=12)

    fig.savefig(out, facecolor="black")
    plt.close(fig)
    return out


def load_sfr(snapfile):
    """SFR history from formation times of all stars born during the run (latest snapshot), in 1 Myr bins"""
    with h5py.File(snapfile, "r") as f:
        t_end = f["Header"].attrs["Time"] * T_UNIT_MYR
        if "PartType4" not in f or f["PartType4"]["Masses"].shape[0] == 0:
            return np.array([0, t_end]), np.array([0, 0])
        tf = f["PartType4"]["StellarFormationTime"][:] * T_UNIT_MYR
        m = f["PartType4"]["Masses"][:] * 1e10
    bins = np.arange(0, np.floor(t_end) + 0.5, 1.0)
    H, _ = np.histogram(tf, bins=bins, weights=m)
    return 0.5 * (bins[1:] + bins[:-1]), H / 1e6


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="output")
    ap.add_argument("--frames", default="frames")
    ap.add_argument("--nproc", type=int, default=12)
    ap.add_argument("--only", type=int, default=None, help="render only this snapshot index")
    a = ap.parse_args()
    os.makedirs(a.frames, exist_ok=True)
    snaps = sorted(glob.glob(os.path.join(a.outdir, "snapshot_*.hdf5")))
    sfr_t, sfr_v = load_sfr(snaps[-1])
    with h5py.File(snaps[-1], "r") as f:
        tmax = max(150.0, f["Header"].attrs["Time"] * T_UNIT_MYR)
    jobs = []
    for k, fn in enumerate(snaps):
        if a.only is not None and k != a.only:
            continue
        jobs.append((fn, os.path.join(a.frames, f"frame_{k:04d}.png"), sfr_t, sfr_v, tmax))
    with Pool(a.nproc) as p:
        for o in p.imap_unordered(render, jobs):
            print(o, flush=True)


if __name__ == "__main__":
    main()
