"""
Figures for "Direct vs indirect conversion" from the Geant4 results in ../results.

    pip install -r requirements.txt
    python3 analysis/make_figures.py

Writes
  results/figure_detector_to_image.png   bar-pattern images (CsI:Tl with septa vs CdZnTe) + MTF of both below
  results/figure_detector_to_image_video.png  the same at 1920x1080 for the explainer video
  results/figure_three_detectors.png     CsI:Tl without septa, CsI:Tl with septa and CdZnTe: images + MTF (article Figure 5)
  results/figure_supplementary.png       all three detectors: images, pixel crosstalk, line spread functions
  results/mtf.csv, results/ctf_bars.csv, results/crosstalk.csv
"""
import csv
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
NX, NY, PITCH = 96, 32, 0.2                       # pixels, mm (must match src/dvi_sim.cc)
LPMM = [0.625, 1.0, 1.25, 1.667, 2.0, 2.5]         # bar groups (must match src/dvi_sim.cc)
DET = {
    "csi_septa": dict(name="CsI:Tl + photodiodes (indirect, with septa)", short="CsI:Tl with septa", color="#9d9aff"),
    "czt": dict(name="CdZnTe (direct, photon counting)", short="CdZnTe, direct", color="#3fd6c8"),
    "csi_bulk": dict(name="CsI:Tl + photodiodes (indirect, without septa)", short="CsI:Tl without septa", color="#d9a6ff"),
}
BG, PANEL, INK, MUTED, GRID = "#08131c", "#0e1d29", "#e8f0f4", "#9fb0be", "#25384a"


def read_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def load_image(det):
    img = np.zeros((NY, NX))
    for r in read_csv(os.path.join(RES, f"{det}_bars_image.csv")):
        img[int(r["iy"]), int(r["ix"])] = float(r["signal"])
    # flat-field correction with the open rows above and below the bars (the bars cover y = -2...+2 mm)
    flat = np.concatenate([img[2:5], img[27:30]]).mean(axis=0)
    flat[flat <= 0] = np.nan
    return img / flat


def load_lsf(det):
    rows = read_csv(os.path.join(RES, f"{det}_psf_lsf.csv"))
    u = np.array([float(r["u_mm"]) for r in rows])
    v = np.array([float(r["mean_signal"]) for r in rows])
    return u, v


def mtf_from_lsf(u, v, fmax=5.0):
    """Presampled MTF = |Fourier transform| of the presampled line spread function (scanned pencil beam)."""
    du = np.median(np.diff(u))
    grid = np.arange(u.min(), u.max() + du / 2, du)
    lsf = np.interp(grid, u, v)
    lsf = lsf - min(lsf[:10].mean(), lsf[-10:].mean(), lsf.min())   # remove a flat baseline, if any
    lsf = np.clip(lsf, 0, None)
    n = 8 * len(grid)
    spec = np.abs(np.fft.rfft(lsf, n=n))
    f = np.fft.rfftfreq(n, d=du)
    m = spec / spec[0]
    keep = f <= fmax
    return f[keep], m[keep], grid, lsf / lsf.max()


def crosstalk(det):
    g = {}
    for r in read_csv(os.path.join(RES, f"{det}_psf_psf2d.csv")):
        g[(int(r["dx"]), int(r["dy"]))] = float(r["signal"])
    tot = sum(g.values())
    ring = lambda k: sum(v for (x, y), v in g.items() if max(abs(x), abs(y)) == k) / tot
    return [ring(k) for k in range(4)]


def ctf_bars(norm):
    """Modulation of each bar group, from the column profile through the bars."""
    prof = np.nanmean(norm[8:24], axis=0)
    out, x = [], 1.0
    for f in LPMM:
        w = 1 / (2 * f)
        a, b = int((x - 0.0) / PITCH), int(np.ceil((x + 6 * w - w) / PITCH))
        seg = prof[a:b + 1]
        hi, lo = np.percentile(seg, 90), np.percentile(seg, 10)
        out.append((hi - lo) / (hi + lo))
        x += 6 * w + 0.8
    return prof, out


def style(ax):
    ax.set_facecolor(PANEL)
    for s in ax.spines.values():
        s.set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=10)
    ax.xaxis.label.set_color(MUTED); ax.yaxis.label.set_color(MUTED)


def summary(det, mode):
    d = {}
    for line in open(os.path.join(RES, f"{det}_{mode}_summary.txt")):
        k, *v = line.split()
        d[k] = " ".join(v)
    return d


def image_panel(ax, det, mtf2, frac, show_y=True):
    style(ax)
    norm = load_image(det)
    ax.imshow(norm[4:28], cmap="gray", vmin=0.25, vmax=1.15, interpolation="nearest",
              extent=[0, NX * PITCH, 24 * PITCH, 0], aspect="auto")
    ax.set_title(DET[det]["name"], color=DET[det]["color"], fontsize=12, weight="bold", pad=26, loc="left")
    ax.text(1.0, 1.0, f"MTF(2 lp/mm) {mtf2:.2f} · signal from {100 * frac:.0f} % of X-rays",
            transform=ax.transAxes, ha="right", va="bottom", color=INK, fontsize=10,
            bbox=dict(boxstyle="square,pad=0.0", fc=BG, ec="none"), zorder=5).set_y(1.135)
    centres, x = [], 1.0
    for f in LPMM:
        w = 1 / (2 * f)
        centres.append(x + 2.5 * w)
        x += 6 * w + 0.8
    top = ax.secondary_xaxis("top")
    top.set_xticks(centres)
    top.set_xticklabels([f"{f:g}" for f in LPMM], fontsize=9, color=MUTED)
    top.tick_params(colors=MUTED, length=3)
    ax.set_xlabel("x (mm)  ·  numbers above: line pairs per mm")
    if show_y:
        ax.set_ylabel("y (mm)")
    else:
        ax.set_yticklabels([])


def main_figure(path, video=False, three=False):
    """three=True: all three detectors (without septa, with septa, direct) - Figure 5 of the article"""
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    rows = {}
    for det in ("csi_septa", "czt", "csi_bulk"):
        u, v = load_lsf(det)
        f, m, _, _ = mtf_from_lsf(u, v)
        rows[det] = (f, m)
    frac = {d: int(summary(d, "psf")["events_with_signal"]) / int(summary(d, "psf")["events"]) for d in DET}
    if video:
        fig = plt.figure(figsize=(19.2, 10.8), dpi=100, facecolor=BG)
        gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.55], hspace=0.42, wspace=0.07,
                              left=0.055, right=0.975, top=0.80, bottom=0.075)
        img_axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])]
        mtf_ax = fig.add_subplot(gs[1, :])
        fig.text(0.055, 0.93, "3 · From detector to image – Geant4 simulation", color=INK, fontsize=24, weight="bold")
        fig.text(0.055, 0.895, "60 keV X-rays through tungsten bars · 200 µm pixels · the same X-rays for both detectors",
                 color=MUTED, fontsize=14)
    elif three:
        fig = plt.figure(figsize=(11, 15.5), dpi=160, facecolor=BG)
        gs = fig.add_gridspec(4, 1, height_ratios=[1.0, 1.0, 1.0, 1.5], hspace=0.55,
                              left=0.08, right=0.97, top=0.885, bottom=0.06)
        img_axes = [fig.add_subplot(gs[k]) for k in range(3)]
        mtf_ax = fig.add_subplot(gs[3])
        fig.text(0.08, 0.962, "Three detectors, the same X-rays – Geant4 simulation", color=INK, fontsize=18, weight="bold")
        fig.text(0.08, 0.942, "CsI:Tl without septa · CsI:Tl with septa · CdZnTe   |   60 keV X-rays through tungsten bars, "
                 "200 µm pixels", color=MUTED, fontsize=11)
    else:
        fig = plt.figure(figsize=(11, 12.5), dpi=160, facecolor=BG)
        gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.0, 1.5], hspace=0.5,
                              left=0.08, right=0.97, top=0.86, bottom=0.07)
        img_axes = [fig.add_subplot(gs[0]), fig.add_subplot(gs[1])]
        mtf_ax = fig.add_subplot(gs[2])
        top_y = 0.962 if three else 0.955
        fig.text(0.08, top_y, "From detector to image – Geant4 simulation", color=INK, fontsize=18, weight="bold")
        fig.text(0.08, top_y - (0.02 if three else 0.025),
                 "60 keV X-rays through tungsten bars · 200 µm pixels · the same X-rays for "
                 + ("all three detectors" if three else "both detectors"), color=MUTED, fontsize=11)
    for a in img_axes:
        a.set_box_aspect(24 / NX)       # keep square pixels and use the full width
    shown = ("csi_bulk", "csi_septa", "czt") if three else ("csi_septa", "czt")
    for k, det in enumerate(shown):
        image_panel(img_axes[k], det, np.interp(2.0, *rows[det]), frac[det], show_y=(k == 0 or not video))
    ax = mtf_ax; style(ax)
    for det in (("csi_bulk", "csi_septa", "czt") if three else ("csi_septa", "czt", "csi_bulk")):
        f, m = rows[det]
        lw, ls = (3.0, "-") if (det != "csi_bulk" or three) else (1.8, ":")
        ax.plot(f, m, color=DET[det]["color"], lw=lw, ls=ls, label=DET[det]["short"])
    fs = np.linspace(0, 5, 400)
    ax.plot(fs, np.abs(np.sinc(fs * PITCH)), color=MUTED, lw=1.2, ls="--", label="ideal 200 µm pixel")
    ny = 1 / (2 * PITCH)
    ax.axvline(ny, color="#ff6b6b", lw=1.2, alpha=0.8)
    ax.text(ny + 0.05, 0.93, f"Nyquist {ny:g} lp/mm", color="#ff9b9b", fontsize=10 if not video else 13)
    ax.set_xlim(0, 5); ax.set_ylim(0, 1.03)
    ax.set_xlabel("spatial frequency (line pairs per mm)")
    ax.set_ylabel("MTF (presampled)")
    ax.grid(color=GRID, lw=0.6)
    leg = ax.legend(facecolor=PANEL, edgecolor=GRID, fontsize=11 if not video else 14, loc="upper right")
    for t in leg.get_texts():
        t.set_color(INK)
    for det in shown:
        f, m = rows[det]
        m2 = np.interp(2.0, f, m)
        ax.plot([2.0], [m2], "o", color=DET[det]["color"], ms=7)
        ax.annotate(f"{m2:.2f}", (2.0, m2), xytext=(-40, 6 if det != "csi_septa" else -18), textcoords="offset points",
                    color=DET[det]["color"], fontsize=12 if not video else 15, weight="bold")
    if video:
        for a in img_axes + [mtf_ax]:
            a.tick_params(labelsize=12); a.xaxis.label.set_size(13); a.yaxis.label.set_size(13)
    fig.text(0.08 if not video else 0.055, 0.015, "Geant4 11.4 (Livermore EM; optical photons tracked in CsI:Tl; charge drift + diffusion in CdZnTe)  ·  "
             "github.com/PVSensors/direct-vs-indirect-geant4", color=MUTED, fontsize=9 if not video else 12)
    fig.savefig(path, facecolor=BG)
    plt.close(fig)
    return rows


def supplementary(path):
    fig = plt.figure(figsize=(13, 7.6), dpi=140, facecolor=BG)
    gs = fig.add_gridspec(2, 3, height_ratios=[0.55, 1.1], hspace=0.38, wspace=0.18, left=0.06, right=0.98, top=0.88, bottom=0.1)
    fig.text(0.06, 0.95, "Geant4: all three detectors (60 keV, 200 µm pixels)", color=INK, fontsize=16, weight="bold")
    for k, det in enumerate(("csi_septa", "czt", "csi_bulk")):
        ax = fig.add_subplot(gs[0, k]); style(ax)
        ax.imshow(load_image(det)[4:28], cmap="gray", vmin=0.25, vmax=1.15, interpolation="nearest",
                  extent=[0, NX * PITCH, 24 * PITCH, 0], aspect="auto")
        ax.set_box_aspect(24 / NX)
        ax.set_title(DET[det]["short"], color=DET[det]["color"], fontsize=12, weight="bold")
    ax = fig.add_subplot(gs[1, 0:2]); style(ax)
    for det in ("csi_septa", "czt", "csi_bulk"):
        u, v = load_lsf(det)
        _, _, grid, lsf = mtf_from_lsf(u, v)
        ax.plot(grid, lsf, color=DET[det]["color"], lw=2, label=DET[det]["short"])
    ax.set_xlim(-1.6, 1.6); ax.set_xlabel("distance from the X-ray (mm)"); ax.set_ylabel("line spread function (norm.)")
    ax.grid(color=GRID, lw=0.6)
    leg = ax.legend(facecolor=PANEL, edgecolor=GRID); [t.set_color(INK) for t in leg.get_texts()]
    ax = fig.add_subplot(gs[1, 2]); style(ax)
    labels = ["hit pixel", "8 neighbours", "next ring", "3rd ring"]
    xs = np.arange(4)
    for j, det in enumerate(("csi_septa", "czt", "csi_bulk")):
        ax.bar(xs + (j - 1) * 0.27, [100 * r for r in crosstalk(det)], width=0.27, color=DET[det]["color"], label=DET[det]["short"])
    ax.set_xticks(xs); ax.set_xticklabels(labels, rotation=20)
    ax.set_ylabel("share of the signal (%)"); ax.grid(axis="y", color=GRID, lw=0.6)
    fig.savefig(path, facecolor=BG)
    plt.close(fig)


if __name__ == "__main__":
    rows = main_figure(os.path.join(RES, "figure_detector_to_image.png"))
    main_figure(os.path.join(RES, "figure_three_detectors.png"), three=True)
    main_figure(os.path.join(RES, "figure_detector_to_image_video.png"), video=True)
    supplementary(os.path.join(RES, "figure_supplementary.png"))
    with open(os.path.join(RES, "mtf.csv"), "w") as f:
        f.write("lp_per_mm," + ",".join(rows) + "\n")
        fr = rows["czt"][0]
        for i, x in enumerate(fr):
            f.write(f"{x:.4f}," + ",".join(f"{np.interp(x, rows[d][0], rows[d][1]):.4f}" for d in rows) + "\n")
    with open(os.path.join(RES, "ctf_bars.csv"), "w") as f:
        f.write("lp_per_mm," + ",".join(DET) + "\n")
        ctf = {d: ctf_bars(load_image(d))[1] for d in DET}
        for i, lp in enumerate(LPMM):
            f.write(f"{lp}," + ",".join(f"{ctf[d][i]:.3f}" for d in DET) + "\n")
    with open(os.path.join(RES, "crosstalk.csv"), "w") as f:
        f.write("detector,hit_pixel,ring1,ring2,ring3,mean_signal_per_xray,events_with_signal\n")
        for d in DET:
            s = summary(d, "psf")
            f.write(f"{d}," + ",".join(f"{r:.4f}" for r in crosstalk(d)) + f",{s['mean_signal_per_xray']},{int(s['events_with_signal'])/int(s['events']):.3f}\n")
    for d in DET:
        f, m = rows[d]
        print(f"{d:10s} MTF at 1 / 2 / 2.5 lp/mm: " + " / ".join(f"{np.interp(x, f, m):.2f}" for x in (1, 2, 2.5)))
    print(open(os.path.join(RES, "ctf_bars.csv")).read())
    print(open(os.path.join(RES, "crosstalk.csv")).read())
