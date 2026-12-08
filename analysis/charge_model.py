"""Charge-sharing model for CdZnTe / CdTe pixel detectors after Bhattarai et al. (2025).

  M. Bhattarai, R. K. Panta, W. P. Segars, E. Abadi, E. Samei, "Development of a customizable model for
  spectral photon-counting detector CT", Med Phys 52, e70195 (2025), doi:10.1002/mp.70195

The same split as in that paper:
  1. Geant4 (scripts/run_dep.sh, dvi_sim ... dep) tracks every X-ray, its photo- or Compton electron and the
     Cd/Te fluorescence X-rays with the Livermore physics, and stores the interaction sites:
     results/dep/<det>_<thickness>mm_<E>keV_sites.f32  (event, x, y [mm], drift length [mm], keV, r95 [um])
  2. This module turns every site into a 2D Gaussian charge cloud with Eq. 1 of the paper,
         sigma^2 = 2 kB T z d / (q U)  +  z d N q / (10 pi eps U) / (sqrt(5) sigma_i)  +  sigma_i^2
     (diffusion + Coulomb repulsion + initial cloud size; z = drift length, d = thickness, U = bias,
     N = number of electron-hole pairs with Fano fluctuations), integrates it over the pixels, adds
     electronic noise and counts the pixels above each energy threshold.
  sigma_i(E) is the radius that holds 95 % of the deposited energy of a site (the definition of the paper),
  taken from our own Geant4 sites and fitted with a power law in the site energy.

Because pitch, bias, temperature, noise and thresholds are applied here, one Geant4 run per energy serves any
pixel design.  Not modelled (as in the paper): pulse pile-up, charge trapping, crystal defects.

  python3 analysis/charge_model.py          -> results/charge_model/*.csv, *.png, summary.json
Only numpy and matplotlib are needed.
"""
import os, glob, json, math
import numpy as np

ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
DEP = os.path.join(ROOT, "results", "dep")
OUT = os.path.join(ROOT, "results", "charge_model")

KB, Q, EPS0 = 1.380649e-23, 1.602176634e-19, 8.8541878128e-12
# Table 1 of Bhattarai et al. 2025
MAT = {"czt": dict(name="CdZnTe", dE_eV=4.6, fano=0.14, eps_r=10.0),
       "cdte": dict(name="CdTe", dE_eV=4.4, fano=0.12, eps_r=10.2)}
W = 3                     # half window: 7 x 7 pixels around the hit pixel

# Fig. 5 of Bhattarai et al. 2025, CdTe / CZT initial cloud radius (95 % radius around a point electron source),
# read from the plot (+-10 %): keV -> um
PAPER_SI = (np.array([1, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120.]),
            np.array([0.0025, 0.05, 0.2, 0.55, 1.05, 1.7, 2.5, 3.3, 4.4, 5.4, 6.6, 8.0, 9.4, 10.5]))
# Fig. 6 of the paper, hit pixel (2,2), 1.6 mm, 0.50 x 0.60 mm, read from the plot (+-0.03)
PAPER_FIG6 = {
    ("cdte", 20): [(24, .94), (26, .96), (28, .78), (30, .78), (35, .73), (40, .78), (45, .88), (50, .99), (70, .97),
                   (75, .94), (80, .92), (90, .84), (110, .67), (119, .60)],
    ("cdte", 65): [(75, .77), (80, .76), (90, .77)],
    ("czt", 20): [(24, .955), (26, .97), (28, .82), (35, .77), (40, .81), (45, .91), (50, .98), (55, .99), (60, .975),
                  (119, .51)],
    ("czt", 65): [(70, .745), (75, .75), (80, .73)],
}


def erf(x):
    """vectorised erf (Abramowitz & Stegun 7.1.26, |error| < 1.5e-7) - keeps the model numpy-only"""
    s = np.sign(x); x = np.abs(x)
    t = 1.0 / (1.0 + 0.3275911 * x)
    y = 1.0 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * np.exp(-x * x)
    return s * y


def summary(path):
    d = {}
    for line in open(path):
        k, *v = line.split()
        if v: d[k] = v[0]
    return d


def energies(det, t_mm):
    fs = glob.glob(os.path.join(DEP, f"{det}_{t_mm:.1f}mm_*keV_sites.f32"))
    return sorted(int(os.path.basename(f).split("_")[-2][:-3]) for f in fs)


def load_sites(det, t_mm, keV):
    base = os.path.join(DEP, f"{det}_{t_mm:.1f}mm_{keV}keV")
    a = np.fromfile(base + "_sites.f32", dtype=np.float32).reshape(-1, 6).astype(np.float64)
    n_ev = int(summary(base + "_summary.txt")["events"])
    return a, n_ev        # columns: event, x, y, drift, keV, r95


# ---------------------------------------------------------------- initial cloud radius sigma_i(E)
def fit_initial_radius(det, t_mm):
    """power law r95 = a * E^b through the median r95 of sites in energy bins (sites >= 5 keV)"""
    e_all, r_all = [], []
    for E in energies(det, t_mm):
        a, _ = load_sites(det, t_mm, E)
        e_all.append(a[:, 4]); r_all.append(a[:, 5])
    e, r = np.concatenate(e_all), np.concatenate(r_all)
    bins = np.arange(5, 125, 5.0)
    ec, rm = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (e >= lo) & (e < hi) & (r > 0)
        if m.sum() > 50:
            ec.append(np.median(e[m])); rm.append(np.median(r[m]))
    ec, rm = np.array(ec), np.array(rm)
    b, ln_a = np.polyfit(np.log(ec), np.log(rm), 1)
    return dict(a=float(np.exp(ln_a)), b=float(b), E=ec.tolist(), r95_um=rm.tolist())


def sigma_i_um(E_keV, fit):
    """initial cloud radius: fit = our Geant4 fit (binned medians, log-interpolated) or "paper" (Fig. 5)"""
    E = np.maximum(np.asarray(E_keV, dtype=float), 1.0)
    if fit == "paper":
        x, y = PAPER_SI
    else:
        x, y = np.array(fit["E"]), np.maximum(np.array(fit["r95_um"]), 1e-3)
    return np.maximum(np.exp(np.interp(np.log(E), np.log(x), np.log(y))), 0.05)


def cloud_sigma_um(det, t_mm, U, T, drift_mm, E_keV, si_um, diffusion=True, repulsion=True, initial=True):
    """Eq. 1 of Bhattarai et al. 2025, lateral sigma of the charge cloud at the anodes (um)"""
    m = MAT[det]
    z, d = drift_mm * 1e-3, t_mm * 1e-3
    si = si_um * 1e-6
    N = E_keV * 1e3 / m["dE_eV"]
    s2 = np.zeros_like(np.asarray(z, dtype=float) + np.asarray(E_keV, dtype=float))
    if diffusion: s2 = s2 + 2 * KB * T * z * d / (Q * U)
    if repulsion: s2 = s2 + z * d * N * Q / (10 * math.pi * m["eps_r"] * EPS0 * U) / (math.sqrt(5) * si)
    if initial: s2 = s2 + si ** 2
    return np.sqrt(np.maximum(s2, 1e-18)) * 1e6


# ---------------------------------------------------------------- pixel response
def response(det, t_mm, keV, px_mm, py_mm, U, T, thresholds, noise_keV=1.0, model="bhattarai",
             fit=None, seed=1, lsf_bin_mm=0.005, z_from_entrance=False):
    """Counts of one X-ray in the 7 x 7 pixels around the hit pixel, for every threshold.
    model: "bhattarai" (Eq. 1 + Fano), or "diffusion" (thermal diffusion only, no Fano - the model of the article)
    z_from_entrance: use the depth below the entrance face as z in Eq. 1 instead of the drift length to the anodes
    (X-rays entering on the anode side); only for the comparison with the paper's Fig. 6
    Returns dict with mean[thr, 7, 7] (counts per incident X-ray), S1/S2 (first and second moment of the total
    count of one X-ray, for DQE(0)) and the presampled LSF of every threshold (column sums vs beam offset)."""
    rng = np.random.default_rng(seed + keV)
    a, n_ev = load_sites(det, t_mm, keV)
    ev = a[:, 0].astype(np.int64)
    ids, inv = np.unique(ev, return_inverse=True)
    n_hit = len(ids)
    bx = (rng.random(n_hit) - 0.5) * px_mm          # beam position inside the central pixel
    by = (rng.random(n_hit) - 0.5) * py_mm
    x = a[:, 1] + bx[inv]; y = a[:, 2] + by[inv]
    E = a[:, 4].copy()
    m = MAT[det]
    if model == "bhattarai":
        N = E * 1e3 / m["dE_eV"]
        N = np.maximum(N + rng.normal(0, 1, len(N)) * np.sqrt(m["fano"] * N), 0)   # Fano fluctuation
        E = N * m["dE_eV"] / 1e3
        z = t_mm - a[:, 3] if z_from_entrance else a[:, 3]
        sig = cloud_sigma_um(det, t_mm, U, T, z, a[:, 4], sigma_i_um(a[:, 4], fit)) * 1e-3   # mm
    else:
        sig = cloud_sigma_um(det, t_mm, U, T, a[:, 3], a[:, 4], 1.0, repulsion=False, initial=False) * 1e-3
    sig = np.maximum(sig, 0.5e-3)
    k = np.arange(-W, W + 1)
    s2 = np.sqrt(2) * sig[:, None]
    fx = 0.5 * (erf(((k + 0.5) * px_mm - x[:, None]) / s2) - erf(((k - 0.5) * px_mm - x[:, None]) / s2))
    fy = 0.5 * (erf(((k + 0.5) * py_mm - y[:, None]) / s2) - erf(((k - 0.5) * py_mm - y[:, None]) / s2))
    q = np.zeros((n_hit, 2 * W + 1, 2 * W + 1))
    np.add.at(q, inv, E[:, None, None] * fy[:, :, None] * fx[:, None, :])
    q += rng.normal(0, noise_keV, q.shape)
    # X-rays without any deposit give only noise; their counts are added below (rare above 15 keV thresholds)
    n_miss = n_ev - n_hit
    res = dict(n_events=n_ev, mean=[], S1=[], S2=[], lsf=[])
    nb = int(round((2 * W + 1) * px_mm / lsf_bin_mm))
    for thr in thresholds:
        c = (q > thr).astype(np.float64)
        p_noise = 0.5 * (1 - math.erf(thr / (math.sqrt(2) * noise_keV)))           # noise-only count rate
        tot = c.sum(axis=(1, 2))
        S1 = (tot.sum() + n_miss * p_noise * (2 * W + 1) ** 2) / n_ev
        S2 = ((tot ** 2).sum()) / n_ev
        res["mean"].append(c.sum(axis=0) / n_ev)
        res["S1"].append(S1); res["S2"].append(S2)
        col = c.sum(axis=1)                            # (n_hit, 7) counts per column
        u = k[None, :] * px_mm - bx[:, None]           # column centre - beam position
        b = np.floor((u + (W + 0.5) * px_mm) / lsf_bin_mm).astype(int)
        ok = (b >= 0) & (b < nb)
        s = np.bincount(b[ok], weights=col[ok], minlength=nb)
        n = np.bincount(b[ok], minlength=nb)
        lsf = np.where(n > 0, s / np.maximum(n, 1), 0) * n_hit / n_ev   # per incident X-ray
        res["lsf"].append(lsf)
    res["lsf_u"] = (np.arange(nb) + 0.5) * lsf_bin_mm - (W + 0.5) * px_mm
    return res


def mtf(u, lsf, fmax=5.0):
    du = u[1] - u[0]
    f = np.arange(0, fmax + 1e-9, 0.025)
    F = np.abs(np.exp(-2j * np.pi * np.outer(f, u)) @ lsf) * du
    return f, F / F[0]


def spectrum_120kV(Ebins):
    """120 kV, W anode 8 deg, 4 mm Al (the spectrum of Bhattarai et al. 2025, Table 2 / Fig. 3), from data/"""
    kev, frac = np.loadtxt(os.path.join(ROOT, "data", "spectrum_120kVp.csv"), delimiter=",", skiprows=1).T
    w = np.array([frac[(kev >= E - 2.5) & (kev < E + 2.5)].sum() for E in Ebins])
    return w / w.sum()


# ---------------------------------------------------------------- the studies
def run():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(OUT, exist_ok=True)
    out = {}
    BG, PANEL, INK, MUTED, GRID = "#08131c", "#0e1d29", "#e8f0f4", "#9fb0be", "#25384a"
    COL = {"czt": "#3fd6c8", "cdte": "#ffb35a"}
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.facecolor": PANEL, "figure.facecolor": BG,
                         "axes.edgecolor": GRID, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6})

    # 1) initial cloud radius and cloud size (Fig. 5 of the paper: 95 % radius at 120 keV, CZT 11.9 um, CdTe 10.5 um)
    fits = {d: fit_initial_radius(d, 1.6) for d in ("czt", "cdte")}
    fits["czt_1.0"] = fit_initial_radius("czt", 1.0)
    out["initial_radius_fit"] = fits
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.4), layout="constrained")
    Eg = np.linspace(5, 120, 200)
    for d in ("czt", "cdte"):
        f = fits[d]
        ax[0].plot(f["E"], f["r95_um"], "o", color=COL[d], ms=4)
        ax[0].plot(Eg, sigma_i_um(Eg, f), color=COL[d], label=f"{MAT[d]['name']}, Geant4 sites (median r95)")
    ax[0].plot(Eg, sigma_i_um(Eg, "paper"), "--", color="white", lw=1.4, label="Bhattarai 2025, Fig. 5 (CdTe/CZT)")
    ax[0].plot([120], [11.876], "*", color=COL["czt"], ms=13, mec="white", label="paper, 120 keV: CZT 11.9 / CdTe 10.5 µm")
    ax[0].plot([120], [10.522], "*", color=COL["cdte"], ms=13, mec="white")
    ax[0].set(yscale="log", ylim=(0.05, 30), xlabel="energy of the interaction site (keV)", ylabel="initial cloud radius r95 (µm)",
              title="Initial charge-cloud size (Geant4 sites)")
    ax[0].legend(fontsize=9, facecolor=PANEL, edgecolor=GRID)
    zz = np.linspace(0, 1.0, 101)
    for lab, kw, ls in (("diffusion", dict(repulsion=False, initial=False), ":"),
                        ("repulsion", dict(diffusion=False, initial=False), "--"),
                        ("all (Eq. 1)", {}, "-")):
        s = cloud_sigma_um("czt", 1.0, 650.0, 313.15, zz, 60.0, sigma_i_um(60.0, fits["czt_1.0"]), **kw)
        ax[1].plot(zz, s, ls, color=COL["czt"], lw=2, label=lab)
    s_old = cloud_sigma_um("czt", 1.0, 100.0, 300.0, zz, 60.0, 1.0, repulsion=False, initial=False)
    ax[1].plot(zz, s_old, color="#9d9aff", lw=2, label="article model (diffusion, 1000 V/cm)")
    ax[1].set(xlabel="drift length to the anodes (mm)", ylabel="cloud sigma at the anodes (µm)",
              title="60 keV in 1 mm CdZnTe, 650 V (6500 V/cm), 313 K")
    ax[1].legend(fontsize=9, facecolor=PANEL, edgecolor=GRID)
    fig.savefig(os.path.join(OUT, "figure_charge_cloud.png"), dpi=140)
    plt.close(fig)

    # 2) spatio-energetic 3 x 3 response, the geometry of the paper (Fig. 6): 1.6 mm, 0.50 x 0.60 mm, 1000 V, 313 K
    thr = [20.0, 65.0]
    resp = {}
    for d in ("cdte", "czt"):
        Es = [E for E in energies(d, 1.6) if E >= 15]
        rows = []
        for E in Es:
            r = response(d, 1.6, E, 0.50, 0.60, 1000.0, 313.15, thr, fit=fits[d])
            for ti, t in enumerate(thr):
                mm = r["mean"][ti][W - 1:W + 2, W - 1:W + 2]
                rows.append([E, t, *mm.ravel(), r["mean"][ti].sum() - mm.sum()])
        resp[d] = np.array(rows)
        np.savetxt(os.path.join(OUT, f"response_3x3_{d}_1.6mm_0.5x0.6.csv"), resp[d], delimiter=",", fmt="%.6g",
                   header="keV,threshold_keV," + ",".join(f"p{i}{j}" for i in (1, 2, 3) for j in (1, 2, 3))
                   + ",outside_3x3  # counts per incident X-ray; p(row=y)(col=x), p22 = hit pixel", comments="")
    fig, axs = plt.subplots(3, 3, figsize=(12, 9.5), layout="constrained")
    for i in range(3):
        for j in range(3):
            a = axs[i, j]
            for d in ("cdte", "czt"):
                for ti, (t, ls) in enumerate(zip(thr, ("--", ":"))):
                    m = resp[d][resp[d][:, 1] == t]
                    a.plot(m[:, 0], m[:, 2 + 3 * i + j], ls, color=COL[d], lw=2,
                           label=f"{MAT[d]['name']}: {t:.0f} keV")
            a.set_title(f"({i + 1},{j + 1})" + ("  hit pixel" if (i, j) == (1, 1) else ""), fontsize=11)
            a.set_xlim(0, 120)
    axs[1, 1].legend(fontsize=8, facecolor=PANEL, edgecolor=GRID)
    for a in axs[2]: a.set_xlabel("X-ray energy (keV)")
    for a in axs[:, 0]: a.set_ylabel("counts per X-ray")
    fig.suptitle("3 × 3 response, 1.6 mm, 0.50 × 0.60 mm pixels, 1000 V, 313 K (geometry of Bhattarai et al. 2025, Fig. 6)",
                 color=INK, fontsize=13)
    fig.savefig(os.path.join(OUT, "figure_response_3x3.png"), dpi=140)
    plt.close(fig)
    pick = {}
    for d in ("cdte", "czt"):
        m = resp[d]
        def g(E, t, col): return float(m[(m[:, 0] == E) & (m[:, 1] == t)][0, col])
        pick[d] = {"hit_20keV_at_35": g(35, 20, 6), "hit_20keV_at_120": g(120, 20, 6),
                   "hit_65keV_at_70": g(70, 65, 6), "hit_65keV_at_120": g(120, 65, 6),
                   "x_neighbour_20keV_at_80": g(80, 20, 7), "y_neighbour_20keV_at_80": g(80, 20, 9),
                   "corner_20keV_at_80": g(80, 20, 2)}
    out["fig6_check"] = pick

    # 2b) direct comparison with the hit-pixel curves of the paper's Fig. 6
    var = {"ours": dict(fit=None, z_from_entrance=False), "paper_like": dict(fit="paper", z_from_entrance=True)}
    hit = {}
    for d in ("cdte", "czt"):
        Es = [E for E in energies(d, 1.6) if E >= 20]
        for vn, kw in var.items():
            rows = []
            for E in Es:
                r = response(d, 1.6, E, 0.50, 0.60, 1000.0, 313.15, thr, fit=fits[d] if kw["fit"] is None else "paper",
                             z_from_entrance=kw["z_from_entrance"])
                rows.append([E] + [r["mean"][ti][W, W] for ti in range(len(thr))])
            hit[(d, vn)] = np.array(rows)
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.6), layout="constrained", sharey=True)
    for a, d in zip(axs, ("cdte", "czt")):
        for ti, (t, ls) in enumerate(zip(thr, ("-", "--"))):
            h = hit[(d, "ours")]; a.plot(h[:, 0], h[:, 1 + ti], ls, color=COL[d], lw=2.2,
                                         label=f"this model, {t:.0f} keV (X-rays enter at the cathode)")
            h = hit[(d, "paper_like")]; a.plot(h[:, 0], h[:, 1 + ti], ls, color="#9fb0be", lw=1.5,
                                               label=f"paper's σᵢ, z from the entrance face, {t:.0f} keV")
            pts = np.array(PAPER_FIG6[(d, int(t))])
            a.plot(pts[:, 0], pts[:, 1], "o" if ti == 0 else "s", color="white", ms=5, mfc="none" if ti else "white",
                   label=f"Bhattarai et al. 2025, Fig. 6, {t:.0f} keV")
        a.axvspan(26.7, 31.8, color="#e0605f", alpha=0.12)
        a.text(29.2, 0.05, "Cd, Te\nK-edges", ha="center", fontsize=8, color="#e0a0a0")
        a.set(xlim=(15, 121), ylim=(0, 1.05), xlabel="X-ray energy (keV)",
              title=f"{MAT[d]['name']} 1.6 mm, 0.50 × 0.60 mm, 1000 V: hit pixel")
    axs[0].set_ylabel("counts per incident X-ray")
    axs[1].legend(fontsize=7.8, facecolor=PANEL, edgecolor=GRID, loc="lower center")
    fig.savefig(os.path.join(OUT, "figure_paper_check.png"), dpi=140)
    plt.close(fig)
    rows = []
    for d in ("cdte", "czt"):
        for vn in var:
            for r_ in hit[(d, vn)]: rows.append([0 if d == "cdte" else 1, 0 if vn == "ours" else 1, *r_])
    np.savetxt(os.path.join(OUT, "hit_pixel_paper_check.csv"), np.array(rows), delimiter=",", fmt="%.5g",
               header="material(0=CdTe;1=CZT),variant(0=this model;1=paper sigma_i + z from entrance),keV,hit_20keV,hit_65keV",
               comments="")
    cmp_ = {}
    for d in ("cdte", "czt"):
        for t in (20, 65):
            pts = np.array(PAPER_FIG6[(d, t)]); ti = thr.index(float(t))
            for vn in var:
                h = hit[(d, vn)]
                dev = np.interp(pts[:, 0], h[:, 0], h[:, 1 + ti]) - pts[:, 1]
                cmp_[f"{d}_{t}keV_{vn}"] = {"mean_abs_dev": float(np.mean(np.abs(dev))),
                                            "dev_above_60keV": float(np.mean(np.abs(dev[pts[:, 0] >= 60]))) if (pts[:, 0] >= 60).any() else None}
    out["paper_fig6_deviation"] = cmp_

    # 3) the article's detector: 1 mm CdZnTe, 0.2 mm pixels, 20 keV threshold - does the article's MTF hold?
    spec_E = [E for E in energies("czt", 1.0) if E >= 15]
    w120 = spectrum_120kV(spec_E)
    cases = [("article model: diffusion, 1000 V/cm, 300 K", dict(model="diffusion", U=100.0, T=300.0)),
             ("Bhattarai model, 1000 V/cm, 313 K", dict(model="bhattarai", U=100.0, T=313.15)),
             ("Bhattarai model, 6500 V/cm, 313 K", dict(model="bhattarai", U=650.0, T=313.15))]
    post = {}
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.4), layout="constrained")
    rows = []
    for ci, (lab, kw) in enumerate(cases):
        lsf60 = None; lsf_poly = 0; S1 = 0; S2 = 0
        for E, wE in zip(spec_E, w120):
            r = response("czt", 1.0, E, 0.2, 0.2, kw["U"], kw["T"], [20.0], model=kw["model"], fit=fits["czt_1.0"])
            if E == 60: lsf60 = r["lsf"][0]; d60 = r["S1"][0] ** 2 / r["S2"][0]
            lsf_poly = lsf_poly + wE * r["lsf"][0]
            S1 += wE * r["S1"][0]; S2 += wE * r["S2"][0]
        u = r["lsf_u"]
        f, m60 = mtf(u, lsf60); _, mp = mtf(u, lsf_poly)
        post[lab] = {"MTF_2lpmm_60keV": float(np.interp(2.0, f, m60)), "MTF_2lpmm_120kV": float(np.interp(2.0, f, mp)),
                     "MTF_1lpmm_60keV": float(np.interp(1.0, f, m60)),
                     "DQE0_60keV": float(d60), "DQE0_120kV": float(S1 ** 2 / S2)}
        c = ["#9d9aff", "#3fd6c8", "#ffb35a"][ci]
        ax[0].plot(f, m60, color=c, lw=2, label=lab)
        ax[0].plot(f, mp, "--", color=c, lw=1.4)
        rows.append(m60); rows.append(mp)
    old = np.genfromtxt(os.path.join(ROOT, "results", "mtf.csv"), delimiter=",", names=True)
    ax[0].plot(old["lp_per_mm"], old["czt"], "o", color="white", ms=3, label="article Figure 5 (dvi_sim psf)")
    ax[0].axvline(2.5, color="#e0605f", lw=1)
    ax[0].set(xlim=(0, 5), ylim=(0, 1.02), xlabel="spatial frequency (line pairs per mm)", ylabel="presampled MTF",
              title="1 mm CdZnTe, 200 µm pixels, 20 keV threshold (solid 60 keV, dashed 120 kV)")
    ax[0].legend(fontsize=8.5, facecolor=PANEL, edgecolor=GRID, loc="lower left")
    labs = [l.split(":")[0].replace("Bhattarai model, ", "Bhattarai\n") for l, _ in cases]
    x = np.arange(len(cases))
    ax[1].bar(x - 0.18, [post[l]["DQE0_60keV"] for l, _ in cases], 0.36, color="#9fb0be", label="60 keV")
    ax[1].bar(x + 0.18, [post[l]["DQE0_120kV"] for l, _ in cases], 0.36, color="#3fd6c8", label="120 kV spectrum")
    ax[1].set_xticks(x, ["article model", "Bhattarai\n1000 V/cm", "Bhattarai\n6500 V/cm"])
    ax[1].set(ylim=(0, 1), ylabel="DQE(0) = <S>² / <S²>", title="Zero-frequency DQE (detection + double counting)")
    ax[1].legend(fontsize=9, facecolor=PANEL, edgecolor=GRID)
    fig.savefig(os.path.join(OUT, "figure_article_check.png"), dpi=140)
    plt.close(fig)
    np.savetxt(os.path.join(OUT, "mtf_article_check.csv"), np.c_[f, np.array(rows).T], delimiter=",", fmt="%.5f",
               header="lp_per_mm," + ",".join(f"{k}_{s}" for k in ("article", "bh1000Vcm", "bh6500Vcm") for s in ("60keV", "120kV")),
               comments="")
    out["article_check"] = post
    out["settings"] = {"electronic_noise_keV": 1.0, "spectrum": "SpekPy 120 kV, W 8 deg, 4 mm Al",
                       "site_link_um": 10, "materials": MAT}
    json.dump(out, open(os.path.join(OUT, "summary.json"), "w"), indent=1)
    print(json.dumps({"fig6_check": pick, "paper_fig6_deviation": cmp_, "article_check": post}, indent=1))


if __name__ == "__main__":
    run()
