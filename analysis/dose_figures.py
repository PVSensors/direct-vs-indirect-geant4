"""Radiographs at real dose levels + DQE, from the Geant4 response library (analysis/engine.py, event mode).

The same tungsten bar pattern as the full Geant4 run (src/dvi_sim.cc, 60 keV, 200 um pixels), but now with
as many X-rays as real exposures use. At 60 keV, 1 uGy of air kerma is ~34 000 X-rays per mm2 = ~1 360 per pixel.

Writes results/figure_dose_series.png, results/figure_dqe.png, results/dqe.csv
"""
import os, sys, csv, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
import engine

RES = os.path.join(engine.ROOT, "results")
NX, NY, PITCH = 96, 32, engine.PITCH
LPMM = [0.625, 1.0, 1.25, 1.667, 2.0, 2.5]
BG, PANEL, INK, MUTED, GRID = "#08131c", "#0e1d29", "#e8f0f4", "#9fb0be", "#25384a"
COL = {"csi_septa": "#9d9aff", "czt": "#3fd6c8"}
NAME = {"csi_septa": "CsI:Tl + photodiodes (indirect)", "czt": "CdZnTe (direct, photon counting)"}
KEV = 60
DOSES = [("fluoroscopy frame", 0.03), ("our first figure", 0.41), ("radiograph", 2.5), ("high dose", 10.0)]  # uGy


def tables():
    d = os.path.join(engine.ROOT, "data")
    mu = np.genfromtxt(os.path.join(d, "mu_tables.csv"), delimiter=",", names=True)
    sp = np.loadtxt(os.path.join(d, "spectrum_80kVp.csv"), delimiter=",", skiprows=1)
    return mu, sp


def xrays_per_pixel(uGy, keV=KEV):
    """X-rays per 0.2 mm pixel for an air kerma of uGy at the detector (mono-energetic)"""
    mu, _ = tables()
    muen = np.interp(keV, mu["keV"], mu["air_muen"]) * 0.1                 # cm2/g -> m2/kg
    phi = uGy * 1e-6 / (keV * 1.602e-16 * muen)                            # X-rays per m2
    return phi * (PITCH * 1e-3) ** 2


def bar_transmission():
    mu, _ = tables()
    T = np.exp(-np.interp(KEV, mu["keV"], mu["tungsten"]) * 19.3 * 0.01)   # 0.1 mm W
    edges = []
    x = 1.0
    for f in LPMM:
        w = 1 / (2 * f)
        for b in range(3):
            edges.append((x, x + w)); x += 2 * w
        x += 0.8
    edges = np.array(edges)
    y0, y1 = NY * PITCH / 2 - 2.0, NY * PITCH / 2 + 2.0

    def trans(xm, ym):
        inside = ((xm[:, None] >= edges[:, 0]) & (xm[:, None] < edges[:, 1])).any(1) & (ym >= y0) & (ym < y1)
        return np.where(inside, T, 1.0)
    return trans, T


def dose_series():
    trans, T = bar_transmission()
    rng = np.random.default_rng(5)
    imgs, noise = {}, {}
    for det in COL:
        for label, uGy in DOSES:
            n = xrays_per_pixel(uGy)
            img = engine.event_image(det, KEV, NX, NY, n, transmission=trans, rng=rng)[0]
            flat = engine.event_image(det, KEV, NX, NY, n, rng=rng)[0][4:-4, 4:-4]      # open field, same dose
            imgs[(det, uGy)] = img / flat.mean()
            noise[(det, uGy)] = flat.std() / flat.mean() * 100
            print(f"{det} {uGy} uGy: {n:.0f} X-rays/pixel")
    fig, axs = plt.subplots(len(DOSES), 2, figsize=(14, 2.25 * len(DOSES) + 1.2), dpi=140, facecolor=BG)
    fig.subplots_adjust(left=0.03, right=0.99, top=0.85, bottom=0.03, hspace=0.42, wspace=0.05)
    for j, det in enumerate(COL):
        fig.text(0.03 + j * 0.4925, 0.885, NAME[det], color=COL[det], fontsize=13.5, weight="bold")
    fig.text(0.03, 0.955, "More X-rays, real dose levels – the same bar pattern", color=INK, fontsize=17, weight="bold")
    fig.text(0.03, 0.925, "60 keV · 200 µm pixels · Geant4 detector response, every X-ray sampled · "
             "numbers = X-rays per pixel and air kerma at the detector", color=MUTED, fontsize=10.5)
    for j, det in enumerate(COL):
        for i, (label, uGy) in enumerate(DOSES):
            ax = axs[i, j]
            im = imgs[(det, uGy)][4:28]
            ax.imshow(im, cmap="gray", vmin=0.25, vmax=1.2, interpolation="nearest", aspect="auto",
                      extent=[0, NX * PITCH, 24 * PITCH, 0])
            ax.set_box_aspect(24 / NX)
            ax.set_xticks([]); ax.set_yticks([])
            for s in ax.spines.values(): s.set_color(GRID)
            ax.set_title(f"{label}: {xrays_per_pixel(uGy):,.0f} X-rays/pixel, {uGy:g} µGy  ·  noise {noise[(det, uGy)]:.1f} %",
                         color=INK, fontsize=10, loc="left")

    fig.savefig(os.path.join(RES, "figure_dose_series.png"), facecolor=BG)
    plt.close(fig)


def dqe_figure():
    f = np.linspace(0, 2.5, 51)
    mu, sp = tables()
    rows = {}
    fig, ax = plt.subplots(figsize=(10, 5.6), dpi=140, facecolor=BG)
    ax.set_facecolor(PANEL)
    for det in COL:
        m, d = engine.presampled_mtf_dqe(det, KEV, f)
        rows[f"{det}_mtf_60keV"] = m; rows[f"{det}_dqe_60keV"] = d
        ax.plot(f, d, color=COL[det], lw=3, label=f"{NAME[det]}, 60 keV")
        # polychromatic 80 kVp: energy-weighted (CsI) or counted (CZT) signal of the whole spectrum
        E = engine.lib_energies(det)
        w = np.interp(E, sp[:, 0], sp[:, 1]); w /= w.sum()
        mS = np.zeros(len(f), complex); m2 = np.zeros(len(f))
        for e, we in zip(E, w):
            mm, dd, s1, s2 = _moments(det, e, f)
            mS += we * s1; m2 += we * s2
        dp = np.abs(mS) ** 2 / m2
        rows[f"{det}_dqe_80kVp"] = dp
        ax.plot(f, dp, color=COL[det], lw=1.8, ls="--", label=f"{NAME[det]}, 80 kVp spectrum")
        ax.annotate(f"{d[0]:.2f}", (0, d[0]), xytext=(6, 4), textcoords="offset points", color=COL[det], fontsize=11, weight="bold")
    ax.set_xlim(0, 2.5); ax.set_ylim(0, 1)
    ax.set_xlabel("spatial frequency (line pairs per mm)", color=MUTED)
    ax.set_ylabel("DQE (presampled, no electronic noise)", color=MUTED)
    ax.tick_params(colors=MUTED)
    for s in ax.spines.values(): s.set_color(GRID)
    ax.grid(color=GRID, lw=0.6)
    ax.legend(facecolor=PANEL, edgecolor=GRID, labelcolor=INK, fontsize=9.5, loc="upper right")
    fig.suptitle("Detective quantum efficiency – how much of the X-ray information each detector keeps",
                 color=INK, fontsize=13.5, weight="bold", x=0.08, ha="left")
    fig.text(0.08, 0.005, "DQE(0) = absorbed X-rays × Swank factor (CsI: septa, light statistics; CdZnTe: K-escape, charge "
             "sharing, double counts) · higher = less dose for the same noise", color=MUTED, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(RES, "figure_dqe.png"), facecolor=BG)
    plt.close(fig)
    with open(os.path.join(RES, "dqe.csv"), "w", newline="") as fh:
        wr = csv.writer(fh, lineterminator="\n"); wr.writerow(["lp_per_mm"] + list(rows))
        for i, fi in enumerate(f): wr.writerow([round(fi, 3)] + [round(float(v[i]), 4) for v in rows.values()])
    print("DQE(0) 60 keV:", {k: round(float(v[0]), 3) for k, v in rows.items() if "dqe" in k})


def _moments(det, keV, f):
    """mean S(f) and mean |S(f)|^2 per incident X-ray (see engine.presampled_mtf_dqe)"""
    rng = np.random.default_rng(3)
    b, raw = engine.load_raw(det, keV)
    reps = 1 if det.startswith("csi") else 4
    rr = np.concatenate([engine.readout(det, raw, rng) for _ in range(reps)]).sum(1)
    bx = np.concatenate([b[:, 0]] * reps)
    col = rr.sum(1); xs = np.arange(-3, 4) * PITCH
    s1 = np.zeros(len(f), complex); s2 = np.zeros(len(f))
    for i, fi in enumerate(f):
        S = (col * np.exp(-2j * np.pi * fi * (xs[None, :] - bx[:, None]))).sum(1)
        s1[i] = S.mean(); s2[i] = (np.abs(S) ** 2).mean()
    return None, None, s1, s2


if __name__ == "__main__":
    if "--dose-only" not in sys.argv:
        dqe_figure()
    dose_series()
