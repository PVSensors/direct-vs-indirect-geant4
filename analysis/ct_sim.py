"""Virtual CT scan of an iodine / bone test phantom with the two Geant4 detectors (CsI:Tl indirect, CdZnTe direct).

Object  : analytic phantom, polychromatic 80 kVp beam (SpekPy) and NIST-type attenuation (xraylib tables in
          data/), Beer-Lambert line integrals (no scatter in the object - narrow phantom, parallel beam).
Detector: Geant4 response library (results/lib) through analysis/engine.py - absorption, septa, light spread,
          Swank noise, K-escape, charge sharing, double counts, threshold, energy bins, electronic noise.
Geometry: parallel beam, 360 views over 180 deg, detector 128 x 48 pixels of 0.2 mm (25.6 x 9.6 mm).
Recon   : filtered back-projection (ramp x Hann), 128 x 128 x 48 voxels of 0.2 mm.

Phantom (water cylinder, 20 mm diameter):
  section A (rows 0-23)  : iodine rods 3 mm diameter, 1 / 2 / 5 / 10 / 15 mg/mL; bone rod (hydroxyapatite
                           200 mg/mL); 50 um tungsten wire in the centre (CT MTF)
  section B (rows 24-47) : Derenzo-type rods of hydroxyapatite 1000 mg/mL, 1.0 / 0.8 / 0.6 / 0.5 / 0.4 / 0.3 mm

Usage: python3 analysis/ct_sim.py [--doses 0.5 2 10] [--views 360]     -> results/ct/*.npz, figures by ct_figures.py
"""
import os, sys, json, argparse, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import engine

ROOT = engine.ROOT
OUT = os.path.join(ROOT, "results", "ct")
NCOL, NROW = 128, 48
PITCH = engine.PITCH
FINE = 4                                     # fine samples per sub-pixel column for the line integrals
R_PHANTOM = 10.0                             # mm
IODINE = [1, 2, 5, 10, 15]                   # mg/mL
ROD_R, ROD_RING = 1.5, 6.0                   # mm
IODINE_ANG = [90, 150, 210, 270, 330]        # deg
HA_ROD = (30, 200.0)                         # angle, mg/mL
WIRE_R = 0.025                               # mm, tungsten
DERENZO_D = [1.0, 0.8, 0.6, 0.5, 0.4, 0.3]   # mm
DERENZO_HA = 1000.0                          # mg/mL
CZT_BINS = [20.0, 33.0, 45.0]                # keV thresholds: bins 20-33, 33-45, 45-80


def tables():
    d = os.path.join(ROOT, "data")
    sp = np.loadtxt(os.path.join(d, "spectrum_80kVp.csv"), delimiter=",", skiprows=1)
    mu = np.genfromtxt(os.path.join(d, "mu_tables.csv"), delimiter=",", names=True)
    keep = sp[:, 1] > 1e-6
    return sp[keep, 0], sp[keep, 1], {k: np.interp(sp[keep, 0], mu["keV"], mu[k]) for k in mu.dtype.names[1:]}


def derenzo_rods():
    rods = []
    for k, d in enumerate(DERENZO_D):
        ang = np.deg2rad(90 + 60 * k)
        u = np.array([np.cos(ang), np.sin(ang)]); v = np.array([-u[1], u[0]])
        s = 2 * d; r0 = 1.2 + d; h = s * np.sqrt(3) / 2
        for j in range(60):
            rad = r0 + j * h
            if rad > 9.0 - d: break
            for i in range(j + 1):
                p = rad * u + (i - j / 2) * s * v
                # keep the rod inside its 60 deg sector and inside the phantom
                a = np.degrees(np.arctan2(p @ v, p @ u))
                if abs(a) < 27 and np.hypot(*p) + d / 2 < 9.2:
                    rods.append((p[0], p[1], d / 2))
    return rods


def phantom():
    """list of (x, y, r, material, concentration g/cm3) per section"""
    A = [(0, 0, R_PHANTOM, "water", 1.0)]
    for c, a in zip(IODINE, IODINE_ANG):
        A.append((ROD_RING * np.cos(np.deg2rad(a)), ROD_RING * np.sin(np.deg2rad(a)), ROD_R, "iodine", c / 1000))
    a, c = HA_ROD
    A.append((ROD_RING * np.cos(np.deg2rad(a)), ROD_RING * np.sin(np.deg2rad(a)), ROD_R, "hydroxyapatite", c / 1000))
    A.append((0, 0, WIRE_R, "tungsten", 19.3))
    B = [(0, 0, R_PHANTOM, "water", 1.0)] + [(x, y, r, "hydroxyapatite", DERENZO_HA / 1000) for x, y, r in derenzo_rods()]
    return A, B


def line_integrals(section, theta, t):
    """mass per area (g/cm2) of each material along the rays at detector positions t (mm), view angle theta"""
    out = {}
    ct, st = np.cos(theta), np.sin(theta)
    for x, y, r, mat, rho in section:
        t0 = x * ct + y * st
        ch = 2 * np.sqrt(np.clip(r * r - (t - t0) ** 2, 0, None)) / 10.0      # cm
        out[mat] = out.get(mat, 0) + rho * ch
        if mat == "tungsten":                                                 # wire displaces water
            out["water"] = out.get("water", 0) - 1.0 * ch
    return out


def transmissions(E, mu, section, theta, t_fine):
    m = line_integrals(section, theta, t_fine)
    A = sum(np.outer(mu[k], v) for k, v in m.items())                        # (nE, nfine)
    T = np.exp(-A)
    return T.reshape(len(E), -1, FINE).mean(2)                                # per sub-pixel column


def lib_weights(E, lib_E):
    """split each spectrum keV bin between the two nearest library energies (linear)"""
    lib_E = np.asarray(lib_E, float)
    Wm = np.zeros((len(lib_E), len(E)))
    for j, e in enumerate(E):
        e = np.clip(e, lib_E[0], lib_E[-1])
        i = min(np.searchsorted(lib_E, e, side="right") - 1, len(lib_E) - 2)
        f = (e - lib_E[i]) / (lib_E[i + 1] - lib_E[i])
        Wm[i, j] += 1 - f; Wm[i + 1, j] += f
    return Wm


def air_kerma_per_view(N0, E, sp, mu):
    """mGy of air kerma per view for N0 incident X-rays per 0.2 mm pixel"""
    phi = N0 * sp / (PITCH / 10) ** 2                                         # per cm2
    return np.sum(phi * E * 1.602e-16 * mu["air_muen"] * 1000) * 1000        # J/kg -> mGy


def fbp(sino, angles, n=NCOL, du=PITCH):
    """sino (V, rows, C) of -ln(I/I0) -> mu (rows, n, n) in 1/mm"""
    V, rows, C = sino.shape
    P = 1 << int(np.ceil(np.log2(2 * C)))
    f = np.fft.rfftfreq(P, d=du)
    H = f * (0.5 + 0.5 * np.cos(np.pi * f / f[-1]))                           # ramp x Hann
    q = np.fft.irfft(np.fft.rfft(sino, n=P, axis=2) * H, n=P, axis=2)[:, :, :C]
    x = (np.arange(n) - n / 2 + 0.5) * du
    X, Y = np.meshgrid(x, -x)                                                  # image row 0 = +y (top)
    t0 = -(C / 2 - 0.5) * du
    img = np.zeros((rows, n, n))
    for v, th in enumerate(angles):
        idx = (X * np.cos(th) + Y * np.sin(th) - t0) / du
        i0 = np.clip(np.floor(idx).astype(int), 0, C - 2); w = np.clip(idx - i0, 0, 1)
        img += q[v][:, i0] * (1 - w) + q[v][:, i0 + 1] * w
    return img * np.pi / V


def scan(det, doses_mGy, views=360, seed=11, sigma_e=None):
    E, sp, mu = tables()
    thr = CZT_BINS if det == "czt" else None
    mom = engine.Moments(det, thresholds=thr)
    imager = engine.MomentImager(mom, sigma_e=sigma_e)
    Wm = lib_weights(E, mom.energies)
    secA, secB = phantom()
    nsub = 2 * NCOL
    t_fine = (np.arange(nsub * FINE) - nsub * FINE / 2 + 0.5) * (PITCH / 2 / FINE)
    angles = np.arange(views) * np.pi / views
    kv1 = air_kerma_per_view(1.0, E, sp, mu)
    rng = np.random.default_rng(seed)

    def lam_maps(N0, TA, TB):
        """TA/TB: (nE, nsub) transmissions -> dict libE -> (2*NROW, nsub) incident X-rays per sub-pixel"""
        LA = (Wm * sp) @ TA * N0 / 4; LB = (Wm * sp) @ TB * N0 / 4
        return {e: np.vstack([np.repeat(LA[i][None], NROW, 0), np.repeat(LB[i][None], NROW, 0)])
                for i, e in enumerate(mom.energies)}

    ones = np.ones((len(E), nsub))
    flat1 = imager.mean_image(lam_maps(1.0, ones, ones))                      # I0 per incident X-ray/pixel
    res = {"det": det, "energies_lib": mom.energies, "absorbed": [mom.absorbed[e] for e in mom.energies]}
    sinos = {d: np.zeros((views, mom.nb, NROW, NCOL)) for d in doses_mGy}
    sino_mean = np.zeros((views, mom.nb, NROW, NCOL))
    for v, th in enumerate(angles):
        TA = transmissions(E, mu, secA, th, t_fine); TB = transmissions(E, mu, secB, th, t_fine)
        lam1 = lam_maps(1.0, TA, TB)
        sino_mean[v] = imager.mean_image(lam1)
        for d in doses_mGy:
            N0 = d / views / kv1
            img = imager.image({e: L * N0 for e, L in lam1.items()}, rng)
            sinos[d][v] = img / N0
        if v % 60 == 0: print(f"  {det} view {v}/{views}", flush=True)

    def recon(s):
        """s: (V, nb, rows, C) normalised signal -> dict of mu volumes (1/mm)"""
        out = {}
        tot = s.sum(1) / flat1.sum(0)
        out["total"] = fbp(-np.log(np.clip(tot, 1e-4, None)), angles)
        if mom.nb > 1:
            for b in range(mom.nb):
                out[f"bin{b}"] = fbp(-np.log(np.clip(s[:, b] / flat1[b], 1e-4, None)), angles)
        return out

    os.makedirs(OUT, exist_ok=True)
    vol = recon(sino_mean)
    np.savez_compressed(os.path.join(OUT, f"{det}_mean.npz"), **vol)
    for d in doses_mGy:
        vol = recon(sinos[d])
        N0 = d / views / kv1
        np.savez_compressed(os.path.join(OUT, f"{det}_{d:g}mGy.npz"), **vol, N0=N0)
        print(f"  {det} {d:g} mGy: N0 = {N0:.0f} X-rays per pixel per view")
    res.update(views=views, kerma_per_view_per_N0_mGy=kv1, doses_mGy=list(doses_mGy),
               N0={f"{d:g}": d / views / kv1 for d in doses_mGy},
               sigma_e=imager.sigma_e if det.startswith("csi") else None,
               bins=thr, mean_keV=float(np.sum(E * sp)))
    json.dump(res, open(os.path.join(OUT, f"{det}_info.json"), "w"), indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--doses", type=float, nargs="+", default=[0.5, 2.0, 10.0])
    ap.add_argument("--views", type=int, default=360)
    ap.add_argument("--dets", nargs="+", default=["csi_septa", "czt"])
    a = ap.parse_args()
    for det in a.dets:
        print("scan", det)
        scan(det, a.doses, a.views)
