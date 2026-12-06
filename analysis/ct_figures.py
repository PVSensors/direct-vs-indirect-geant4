"""Figures and numbers for the virtual CT scan (run analysis/ct_sim.py first).

Writes results/ct/figure_ct_overview.png   axial slices (iodine + bone section, Derenzo section) and a coronal cut
       results/ct/figure_ct_iodine.png     iodine rods at three doses + CNR vs iodine concentration
       results/ct/figure_ct_spectral.png   CdZnTe energy bins, iodine map, measured vs true mg/mL
       results/ct/metrics.json
"""
import os, sys, json, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm
sys.path.insert(0, os.path.dirname(__file__))
import ct_sim
import engine

CT = ct_sim.OUT
BG, PANEL, INK, MUTED, GRID = "#08131c", "#0e1d29", "#e8f0f4", "#9fb0be", "#25384a"
COL = {"csi_septa": "#9d9aff", "czt": "#3fd6c8", "czt_w": "#ffb35a"}
NAME = {"csi_septa": "CsI:Tl + photodiodes (indirect, energy-integrating)",
        "czt": "CdZnTe (direct, photon counting)"}
SHORT = {"csi_septa": "CsI:Tl, indirect", "czt": "CdZnTe, counting", "czt_w": "CdZnTe, energy bins weighted"}
N = ct_sim.NCOL
ROWS_A, ROWS_B = slice(3, 21), slice(27, 45)
x = (np.arange(N) - N / 2 + 0.5) * ct_sim.PITCH
X, Y = np.meshgrid(x, -x)
R = np.hypot(X, Y)
BGM = (R > 1.0) & (R < 3.0)        # water reference for HU and contrast
NOISEM = R < 9.0                     # noise: whole phantom section, noise-free scan subtracted (pure noise)


def insert_masks():
    out = []
    for c, a in zip(ct_sim.IODINE, ct_sim.IODINE_ANG):
        cx, cy = ct_sim.ROD_RING * np.cos(np.deg2rad(a)), ct_sim.ROD_RING * np.sin(np.deg2rad(a))
        out.append((c, np.hypot(X - cx, Y - cy) < 1.0, (cx, cy)))
    return out


INS = insert_masks()
HA_XY = (ct_sim.ROD_RING * np.cos(np.deg2rad(ct_sim.HA_ROD[0])), ct_sim.ROD_RING * np.sin(np.deg2rad(ct_sim.HA_ROD[0])))


SOFT_SIGMA_MM, SLICE_MM = 0.3, 1.0      # "soft-tissue kernel": Gaussian 0.3 mm in-plane, 1 mm slices (5 x 0.2 mm)


def soft(vol):
    """same smoothing for both detectors (matched resolution, as in clinical iodine CNR measurements)"""
    f = np.fft.fftfreq(N, ct_sim.PITCH)
    G = np.exp(-2 * (np.pi * SOFT_SIGMA_MM) ** 2 * (f[:, None] ** 2 + f[None, :] ** 2))
    v = np.real(np.fft.ifft2(np.fft.fft2(vol, axes=(-2, -1)) * G, axes=(-2, -1)))
    k = int(round(SLICE_MM / ct_sim.PITCH)); out = np.copy(v)
    for z in range(v.shape[0]):
        lo, hi = max(0, z - k // 2), min(v.shape[0], z + k // 2 + 1)
        out[z] = v[lo:hi].mean(0)
    return out


_MATCH = {}


def match_filter():
    """CdZnTe -> CsI:Tl resolution: filter = MTF_CsI(f) / MTF_CZT(f) (80 kVp detector MTFs from the library),
    in-plane (radial) and along z, so that both volumes have the same spatial resolution"""
    if not _MATCH:
        E, sp, _ = ct_sim.tables()
        f = np.arange(0, 2.51, 0.125)
        mc, _ = engine.spectrum_mtf_dqe("csi_septa", f, E, sp)
        mz, _ = engine.spectrum_mtf_dqe("czt", f, E, sp)
        _MATCH["f"], _MATCH["r"] = f, mc / mz
    return _MATCH["f"], _MATCH["r"]


def match_resolution(vol):
    f0, r0 = match_filter()
    fx = np.fft.fftfreq(N, ct_sim.PITCH); fz = np.fft.fftfreq(vol.shape[0], ct_sim.PITCH)
    Hxy = np.interp(np.hypot(fx[:, None], fx[None, :]), f0, r0)
    Hz = np.interp(np.abs(fz), f0, r0)
    V = np.fft.fftn(vol) * Hz[:, None, None] * Hxy[None]
    return np.real(np.fft.ifftn(V))


def load(det, tag, smooth=False):
    d = dict(np.load(os.path.join(CT, f"{det}_{tag}.npz")))
    if smooth:
        if det == "czt":
            d = {k: (match_resolution(v) if np.ndim(v) == 3 else v) for k, v in d.items()}
        d = {k: (soft(v) if np.ndim(v) == 3 else v) for k, v in d.items()}
    return d


def hu(vol, ref):
    w = ref[ROWS_A][:, BGM].mean()
    return 1000 * (vol - w) / w


def style(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color(GRID)


def weighted_czt(noisy, mean):
    """bin images combined with iodine-CNR weights w_b ~ contrast_b / noise_b^2"""
    bins = sorted(k for k in mean if k.startswith("bin"))
    H = {b: hu(noisy[b], mean[b]) for b in bins}
    Hm = {b: hu(mean[b], mean[b]) for b in bins}
    c = np.array([Hm[b][ROWS_A][:, INS[3][1]].mean() for b in bins])      # 10 mg/mL contrast per bin
    s = np.array([(H[b] - Hm[b])[ROWS_A][:, NOISEM].std() for b in bins])     # noise only (noise-free scan subtracted)
    w = c / s ** 2; w /= w.sum()
    return sum(wi * H[b] for wi, b in zip(w, bins)), sum(wi * Hm[b] for wi, b in zip(w, bins)), w


def cnr_table(info):
    res = {}
    for det in ["csi_septa", "czt"]:
        mean = load(det, "mean", smooth=True)
        raw_mean = load(det, "mean")
        for d in info[det]["doses_mGy"]:
            noisy = load(det, f"{d:g}mGy", smooth=True)
            voxel_noise = (hu(load(det, f"{d:g}mGy")["total"], raw_mean["total"])
                           - hu(raw_mean["total"], raw_mean["total"]))[ROWS_A][:, NOISEM].std()
            res[f"{det}_{d:g}_voxel_noise_HU"] = round(float(voxel_noise), 1)
            chans = {det: (hu(noisy["total"], mean["total"]), hu(mean["total"], mean["total"]))}
            if det == "czt":
                hw, hmw, w = weighted_czt(noisy, mean)
                chans["czt_w"] = (hw, hmw)
                res[f"czt_w_weights_{d:g}"] = [round(float(v), 3) for v in w]
            for ch, (hn, hm) in chans.items():
                sig = (hn - hm)[ROWS_A][:, NOISEM].std()                         # noise only
                con = [hm[ROWS_A][:, m].mean() for _, m, _ in INS]
                res[f"{ch}_{d:g}"] = dict(noise_HU=round(float(sig), 1), contrast_HU=[round(float(v), 1) for v in con],
                                          CNR=[round(float(v / sig), 2) for v in con])
    return res


def fig_overview(info, dose):
    fig, axs = plt.subplots(2, 3, figsize=(15, 9.4), dpi=130, facecolor=BG,
                            gridspec_kw=dict(width_ratios=[1, 1, 1.15]))
    fig.subplots_adjust(left=0.02, right=0.99, top=0.86, bottom=0.03, wspace=0.06, hspace=0.2)
    fig.text(0.02, 0.95, f"Virtual CT of an iodine test phantom – {dose:g} mGy, 80 kVp", color=INK, fontsize=18, weight="bold")
    fig.text(0.02, 0.915, "Geant4 detector response · 360 views · 0.2 mm voxels · water cylinder 20 mm · "
             "left: iodine 1–15 mg/mL + bone rod, middle: rods 1.0–0.3 mm, right: side cut through both sections",
             color=MUTED, fontsize=10.5)
    for i, det in enumerate(["csi_septa", "czt"]):
        mean = load(det, "mean"); v = hu(load(det, f"{dose:g}mGy")["total"], mean["total"])
        a = axs[i, 0]; a.imshow(v[12], cmap="gray", vmin=-250, vmax=650); style(a)
        for c, _, (cx, cy) in INS:
            a.text((cx + 12.8) / 0.2, (12.8 - cy) / 0.2 + (14 if cy < 0 else -12), f"{c}", color="#ffd38a",
                   ha="center", va="center", fontsize=10, weight="bold")
        a.text((HA_XY[0] + 12.8) / 0.2 + 2, (12.8 - HA_XY[1]) / 0.2 - 12, "bone", color="#ffd38a", ha="center", fontsize=9)
        a.set_title(NAME[det], color=COL[det], fontsize=12.5, weight="bold", loc="left")
        a = axs[i, 1]; a.imshow(v[36], cmap="gray", vmin=-300, vmax=1500); style(a)
        for k, dmm in enumerate(ct_sim.DERENZO_D):
            ang = np.deg2rad(90 + 60 * k); rr = 9.9
            a.text((rr * np.cos(ang) + 12.8) / 0.2, (12.8 - rr * np.sin(ang)) / 0.2, f"{dmm:g}", color="#ffd38a",
                   ha="center", va="center", fontsize=9)
        a = axs[i, 2]; a.imshow(v[::-1, int(round(N / 2 - 0.5 + 3.0 / 0.2)), :], cmap="gray",
                                vmin=-300, vmax=1200, aspect=1); style(a)
        a.axhline(23.5, color="#ffd38a", lw=0.6, ls=":", alpha=0.6)
        noise = (v - hu(mean["total"], mean["total"]))[ROWS_A][:, NOISEM].std()
        axs[i, 0].text(2, 124, f"voxel noise {noise:.0f} HU", color=INK, fontsize=10)
    axs[0, 2].set_title("side cut at y = −3 mm: rods on top, iodine 5 and 15 mg/mL below", color=MUTED, fontsize=10, loc="left")
    axs[0, 1].set_title("rod diameters in mm", color=MUTED, fontsize=10, loc="left")
    fig.savefig(os.path.join(CT, "figure_ct_overview.png"), facecolor=BG); plt.close(fig)


def fig_iodine(doses, cnr):
    fig = plt.figure(figsize=(16, 8.6), dpi=130, facecolor=BG)
    gs = fig.add_gridspec(2, len(doses) + 1, width_ratios=[1] * len(doses) + [1.55], left=0.02, right=0.98,
                          top=0.84, bottom=0.08, wspace=0.08, hspace=0.16)
    fig.text(0.02, 0.94, "Iodine contrast: the same scan, three doses", color=INK, fontsize=18, weight="bold")
    fig.text(0.02, 0.905, "iodine rods 1, 2, 5, 10, 15 mg/mL in water · matched resolution (CdZnTe filtered to the CsI:Tl MTF), soft-tissue kernel, 1 mm slices · "
             "window −100…300 HU · CNR = (HU in rod − HU in water) / noise in water", color=MUTED, fontsize=10.5)
    crop = (slice(14, 114), slice(14, 114))
    for i, det in enumerate(["csi_septa", "czt"]):
        mean = load(det, "mean", smooth=True)
        for j, d in enumerate(doses):
            v = hu(load(det, f"{d:g}mGy", smooth=True)["total"], mean["total"])[12]
            ax = fig.add_subplot(gs[i, j]); ax.imshow(v[crop], cmap="gray", vmin=-100, vmax=300); style(ax)
            k = cnr[f"{det}_{d:g}"]
            ax.set_title(f"{d:g} mGy · noise {k['noise_HU']:.0f} HU · CNR(2 mg/mL) {k['CNR'][1]:.1f}",
                         color=INK, fontsize=9.5, loc="left")
            if j == 0:
                ax.text(-0.02, 0.5, SHORT[det], transform=ax.transAxes, rotation=90, color=COL[det], fontsize=12,
                        weight="bold", ha="right", va="center")
    ax = fig.add_subplot(gs[:, -1]); ax.set_facecolor(PANEL)
    conc = ct_sim.IODINE
    ls = {doses[0]: ":", doses[1]: "-", doses[2]: "--"}
    for ch in ["csi_septa", "czt", "czt_w"]:
        for d in doses:
            ax.plot(conc, cnr[f"{ch}_{d:g}"]["CNR"], ls=ls[d], color=COL[ch], lw=2.6 if d == doses[1] else 1.4,
                    marker="o" if d == doses[1] else None, label=f"{SHORT[ch]}" if d == doses[1] else None)
    ax.axhline(3, color="#ff8f8f", lw=1, alpha=0.7)
    ax.text(15, 3.3, "CNR 3 ≈ reliably visible (Rose)", color="#ff8f8f", ha="right", fontsize=9)
    ax.set_xlabel("iodine concentration (mg/mL)", color=MUTED); ax.set_ylabel("CNR", color=MUTED)
    ax.tick_params(colors=MUTED); ax.grid(color=GRID, lw=0.6)
    for s in ax.spines.values(): s.set_color(GRID)
    h = ax.legend(facecolor=PANEL, edgecolor=GRID, labelcolor=INK, fontsize=9.5, loc="upper left",
                  title=f"solid = {doses[1]:g} mGy, dotted = {doses[0]:g}, dashed = {doses[2]:g}")
    h.get_title().set_color(MUTED); h.get_title().set_fontsize(8.5)
    alld = sorted({float(k.split("_")[-1]) for k in cnr if k.startswith("czt_w_") and "weights" not in k})
    r1 = [np.mean(np.array(cnr[f"czt_{d:g}"]["CNR"]) / np.array(cnr[f"csi_septa_{d:g}"]["CNR"])) for d in alld]
    r2 = [np.mean(np.array(cnr[f"czt_w_{d:g}"]["CNR"]) / np.array(cnr[f"csi_septa_{d:g}"]["CNR"])) for d in alld]
    g1, g2 = float(np.mean(r1)), float(np.mean(r2))
    ax.set_title(f"CdZnTe vs CsI:Tl iodine CNR: ×{g1:.2f} (×{min(r1):.2f}–{max(r1):.2f} over {len(alld)} doses, "
                 f"{alld[0]:g}–{alld[-1]:g} mGy)\n= the same CNR with ≈{1 / g1 ** 2:.0%} of the dose · "
                 f"weighting the 3 energy bins: ×{g2:.2f}", color=INK, fontsize=10.5, loc="left")
    fig.savefig(os.path.join(CT, "figure_ct_iodine.png"), facecolor=BG); plt.close(fig)
    return g1, g2


def decompose(noisy, mean):
    """two-material (water + iodine) decomposition from the CdZnTe energy-bin images"""
    bins = sorted(k for k in mean if k.startswith("bin"))
    mw = np.array([mean[b][ROWS_A][:, BGM].mean() for b in bins])
    k = []
    for b, w in zip(bins, mw):
        dm = np.array([mean[b][ROWS_A][:, m].mean() - w for _, m, _ in INS])
        c = np.array(ct_sim.IODINE, float)
        k.append(np.sum(dm * c) / np.sum(c * c))                           # per mg/mL, line through 0
    B = np.c_[mw, k]                                                       # (bins, 2)
    sig = np.array([(noisy[b] - mean[b])[ROWS_A][:, NOISEM].std() for b in bins])
    Wt = np.diag(1 / sig ** 2)
    A = np.linalg.solve(B.T @ Wt @ B, B.T @ Wt)                           # (2, bins)
    V = np.stack([noisy[b] for b in bins], -1)
    out = V @ A.T
    return out[..., 0], out[..., 1], B


def fig_spectral(info, dose):
    mean = load("czt", "mean", smooth=True); noisy = load("czt", f"{dose:g}mGy", smooth=True)
    water, iod, B = decompose(noisy, mean)
    bins = sorted(k for k in mean if k.startswith("bin"))
    th = info["czt"]["bins"] + [80]
    fig = plt.figure(figsize=(16, 7.6), dpi=130, facecolor=BG)
    gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 1.25], left=0.02, right=0.98, top=0.84, bottom=0.08, wspace=0.1, hspace=0.18)
    fig.text(0.02, 0.94, f"Photon counting sees colour: CdZnTe energy bins and an iodine map ({dose:g} mGy)",
             color=INK, fontsize=17, weight="bold")
    fig.text(0.02, 0.905, "each X-ray is sorted by its energy · iodine absorbs most just above its K-edge (33.2 keV) · "
             "two-material decomposition (water + iodine) – not possible with one energy-integrating scan",
             color=MUTED, fontsize=10.5)
    crop = (slice(14, 114), slice(14, 114))
    for j, b in enumerate(bins):
        ax = fig.add_subplot(gs[0, j]); v = hu(noisy[b], mean[b])[12]
        ax.imshow(v[crop], cmap="gray", vmin=-200, vmax=900); style(ax)
        ax.set_title(f"bin {j + 1}: {th[j]:g}–{th[j + 1]:g} keV", color=INK, fontsize=10.5, loc="left")
    ax = fig.add_subplot(gs[1, 0]); ax.imshow(iod[12][crop], cmap="magma", vmin=0, vmax=16); style(ax)
    ax.set_title("iodine map (mg/mL)", color="#ffb35a", fontsize=11, loc="left", weight="bold")
    ax = fig.add_subplot(gs[1, 1]); ax.imshow(water[12][crop], cmap="gray", vmin=0.6, vmax=1.4); style(ax)
    ax.set_title("water map", color=INK, fontsize=11, loc="left")
    ax = fig.add_subplot(gs[1, 2])
    rgb = np.zeros((100, 100, 3))
    g = np.clip((hu(noisy["total"], mean["total"])[12][crop] + 200) / 1100, 0, 1)
    io = np.clip((iod[12][crop] - 1.5) / 10, 0, 1)                         # colour only > 1.5 mg/mL
    rgb[..., 0] = np.clip(g + io * 0.9, 0, 1); rgb[..., 1] = np.clip(g + io * 0.45, 0, 1); rgb[..., 2] = g * (1 - io * 0.6)
    ax.imshow(rgb); style(ax); ax.set_title("iodine overlay (> 1.5 mg/mL)", color=INK, fontsize=11, loc="left")
    # measured vs true
    ax = fig.add_subplot(gs[:, 3]); ax.set_facecolor(PANEL)
    m = [iod[ROWS_A][:, mk].mean() for _, mk, _ in INS]
    s = [iod[ROWS_A][:, mk].std() for _, mk, _ in INS]
    c = ct_sim.IODINE
    ax.plot([0, 16], [0, 16], color=MUTED, lw=1, ls="--")
    ax.errorbar(c, m, yerr=s, fmt="o", color="#ffb35a", ms=7, capsize=4, lw=2, label="measured (mean ± voxel SD)")
    ax.set_xlabel("true iodine (mg/mL)", color=MUTED); ax.set_ylabel("measured iodine (mg/mL)", color=MUTED)
    ax.tick_params(colors=MUTED); ax.grid(color=GRID, lw=0.6)
    for sp in ax.spines.values(): sp.set_color(GRID)
    bgsd = iod[ROWS_A][:, BGM].std()
    ax.set_title(f"iodine quantification · water reads {iod[ROWS_A][:, BGM].mean():+.2f} ± {bgsd:.1f} mg/mL",
                 color=INK, fontsize=10.5, loc="left")
    ax.legend(facecolor=PANEL, edgecolor=GRID, labelcolor=INK, fontsize=9.5, loc="upper left")
    fig.savefig(os.path.join(CT, "figure_ct_spectral.png"), facecolor=BG); plt.close(fig)
    return dict(true=c, measured=[round(float(v), 2) for v in m], voxel_sd=[round(float(v), 2) for v in s],
                water_reads=round(float(iod[ROWS_A][:, BGM].mean()), 2), water_sd=round(float(bgsd), 2))


def wire_mtf(det):
    v = load(det, "mean")["total"][ROWS_A].mean(0)
    c = N // 2
    p = v[c - 16:c + 16, c - 16:c + 16].copy()
    p -= np.median(v[BGM])
    F = np.abs(np.fft.fftshift(np.fft.fft2(p))); F /= F[16, 16]
    fy, fx = np.meshgrid(np.fft.fftshift(np.fft.fftfreq(32, 0.2)), np.fft.fftshift(np.fft.fftfreq(32, 0.2)), indexing="ij")
    fr = np.hypot(fx, fy)
    f = np.arange(0, 2.51, 0.125)
    mtf = np.array([F[(fr >= a - 0.0625) & (fr < a + 0.0625)].mean() for a in f])
    return f, mtf


if __name__ == "__main__":
    import glob
    info = {d: json.load(open(os.path.join(CT, f"{d}_info.json"))) for d in ["csi_septa", "czt"]}
    scan_doses = info["czt"]["doses_mGy"]                       # doses of the last ct_sim.py run
    found = sorted({float(os.path.basename(f)[4:-7]) for f in glob.glob(os.path.join(CT, "czt_*mGy.npz"))})
    for d in info: info[d]["doses_mGy"] = found                 # CNR table for every dose on disk
    show = max(scan_doses)
    cnr = cnr_table(info)
    fig_overview(info, show)
    g1, g2 = fig_iodine(sorted(scan_doses), cnr)
    quant = fig_spectral(info, show)
    mtf = {d: wire_mtf(d) for d in ["csi_septa", "czt"]}
    met = dict(cnr=cnr, cnr_gain_counting=round(float(g1), 3), cnr_gain_weighted=round(float(g2), 3),
               gain_doses_mGy=found, iodine_quant=quant, iodine_quant_mGy=show,
               ct_mtf={d: dict(lp_mm=m[0].tolist(), mtf=np.round(m[1], 3).tolist()) for d, m in mtf.items()},
               mean_keV=info["czt"]["mean_keV"], sigma_e=info["csi_septa"]["sigma_e"],
               kerma_per_view_per_N0_mGy=info["czt"]["kerma_per_view_per_N0_mGy"], views=info["czt"]["views"])
    json.dump(met, open(os.path.join(CT, "metrics.json"), "w"), indent=1)
    print(json.dumps({k: met[k] for k in ["cnr_gain_counting", "cnr_gain_weighted", "iodine_quant"]}, indent=1))
    for d in mtf: print(d, "CT MTF at 0.5/1/1.5 lp/mm", np.round(np.interp([0.5, 1, 1.5], *mtf[d]), 2))
