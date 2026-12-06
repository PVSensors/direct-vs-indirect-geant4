"""Image engine driven by the Geant4 detector-response library (results/lib, made by scripts/run_lib.sh).

Geant4 tracks single X-rays through each detector once (optical photons in CsI:Tl, charge drift and
diffusion in CdZnTe) and stores, for every X-ray, its raw signal in the 7 x 7 pixels around the hit.
This module turns that library into images with any number of X-rays:

  * event mode  - every X-ray of the image is one library X-ray placed at its pixel (exact, slower)
  * moment mode - per pixel, the sum of many X-rays is drawn from a Gaussian with the exact mean and
                  covariance of the library response (Poisson arrival + Swank noise + light/charge
                  sharing + double counting), split into 2 x 2 sub-pixel hit classes; fast at any dose

Detector read-out applied here (not in Geant4):
  csi_septa : signal = detected optical photons / yield_scale (= photodiode electrons); integrating,
              plus electronic noise SIGMA_E electrons rms per pixel and frame
  czt       : per pixel charge + Gaussian noise (CZT_NOISE keV rms); counted in energy bins with
              thresholds CZT_THRESHOLDS (keV); no pile-up (low count-rate limit)
Only numpy is needed.
"""
import os, glob, numpy as np

ROOT = os.path.join(os.path.dirname(__file__), "..")
LIB_DIR = os.path.join(ROOT, "results", "lib")
PITCH = 0.2           # mm
W = 7; R = 3          # library window
SIGMA_E = 1000.0      # electrons rms per pixel per frame, CsI + Si photodiode read-out (flat-panel-like)
CZT_NOISE = 1.0       # keV rms
CZT_THRESHOLDS = [20.0]   # keV; e.g. [20, 33, 45] for energy bins

_cache = {}


def lib_energies(det):
    fs = glob.glob(os.path.join(LIB_DIR, f"{det}_*keV_lib.f32"))
    return sorted(int(os.path.basename(f).split("_")[-2][:-3]) for f in fs)


def _summary(path):
    d = {}
    for line in open(path):
        k, *v = line.split()
        d[k] = v[0] if v else ""
    return d


def load_raw(det, keV):
    """beam offsets (N, 2) in mm and raw responses (N, 7, 7)"""
    key = (det, keV)
    if key not in _cache:
        base = os.path.join(LIB_DIR, f"{det}_{keV}keV")
        a = np.fromfile(base + "_lib.f32", dtype=np.float32).reshape(-1, 2 + W * W + 1)
        s = _summary(base + "_summary.txt")
        scale = 1.0 / float(s["yield_scale"]) if det.startswith("csi") else 1.0
        _cache[key] = (a[:, :2].astype(np.float64), a[:, 2:2 + W * W].reshape(-1, W, W).astype(np.float64) * scale)
    return _cache[key]


def channels(det, thresholds=None):
    return 1 if det.startswith("csi") else len(thresholds or CZT_THRESHOLDS)


def readout(det, raw, rng, thresholds=None):
    """raw (N, 7, 7) -> per X-ray image contribution (N, nb, 7, 7).
    csi: electrons (one channel). czt: counts in bins [t0, t1), ..., [t_last, inf)."""
    if det.startswith("csi"):
        return raw[:, None]
    th = np.asarray(thresholds or CZT_THRESHOLDS, float)
    q = raw + rng.normal(0.0, CZT_NOISE, raw.shape)
    edges = np.append(th, np.inf)
    return np.stack([(q >= edges[b]) & (q < edges[b + 1]) for b in range(len(th))], axis=1).astype(np.float64)


# ------------------------------------------------------------------ moment model
class Moments:
    """mean kernels and covariance components per library energy and 2 x 2 sub-pixel class"""

    def __init__(self, det, thresholds=None, energies=None, noise_draws=4, keep=0.998, kmax=16, seed=7):
        self.det, self.thresholds = det, thresholds
        self.energies = energies or lib_energies(det)
        self.nb = channels(det, thresholds)
        rng = np.random.default_rng(seed)
        self.mean = {}    # (E, c) -> (nb, 7, 7) mean per incident X-ray
        self.comp = {}    # (E, c) -> (K, nb, 7, 7); sum_k u u^T = E[r r^T]
        self.absorbed = {}
        for E in self.energies:
            b, raw = load_raw(det, E)
            reps = 1 if det.startswith("csi") else noise_draws
            rr = np.concatenate([readout(det, raw, rng, thresholds) for _ in range(reps)])
            bb = np.concatenate([b] * reps)
            cls = (bb[:, 0] >= 0).astype(int) + 2 * (bb[:, 1] >= 0).astype(int)
            self.absorbed[E] = np.mean(rr.reshape(len(rr), -1).sum(1) > 0)
            for c in range(4):
                x = rr[cls == c].reshape(-1, self.nb * W * W)
                self.mean[(E, c)] = x.mean(0).reshape(self.nb, W, W)
                m2 = x.T @ x / len(x)                       # non-central second moment
                w, v = np.linalg.eigh(m2)
                w, v = w[::-1].clip(0), v[:, ::-1]
                if w.sum() <= 0:                            # no signal at all (e.g. below the threshold)
                    self.comp[(E, c)] = np.zeros((1, self.nb, W, W)); continue
                k = int(np.searchsorted(np.cumsum(w) / w.sum(), keep) + 1)
                k = min(k, kmax)
                self.comp[(E, c)] = (v[:, :k] * np.sqrt(w[:k])).T.reshape(k, self.nb, W, W)

    def nearest(self, keV):
        e = np.asarray(self.energies)
        return int(e[np.argmin(np.abs(e - keV))])


def _fft_conv_sum(fields, kernels, shape):
    """sum_m conv(fields[m], kernels[m]) -> (nb, H, W); X-ray in pixel p gives kernel[dy+3, dx+3] at p + (dy, dx)"""
    H, Wd = shape
    Hp, Wp = H + 2 * R, Wd + 2 * R
    F = np.fft.rfft2(fields, s=(Hp, Wp))                                   # (M, Hp, Wp/2+1)
    K = np.fft.rfft2(kernels, s=(Hp, Wp))                                  # (M, nb, ...)
    out = np.fft.irfft2(np.einsum("mij,mbij->bij", F, K), s=(Hp, Wp))
    return out[:, R:R + H, R:R + Wd]


class MomentImager:
    """images from sub-pixel fluence maps lam[E] of shape (2H, 2W) (incident X-rays per sub-pixel)"""

    def __init__(self, mom: Moments, sigma_e=None):
        self.m = mom
        self.sigma_e = SIGMA_E if sigma_e is None else sigma_e
        self.keys = [(E, c) for E in mom.energies for c in range(4)]
        self.kmean = np.stack([mom.mean[k] for k in self.keys])
        self.cidx, self.ckern = [], []
        for i, k in enumerate(self.keys):
            for u in mom.comp[k]:
                self.cidx.append(i); self.ckern.append(u)
        self.cidx = np.array(self.cidx); self.ckern = np.stack(self.ckern)

    def _class_maps(self, lam):
        """lam: dict E -> (2H, 2W) -> array (len(keys), H, W)"""
        out = []
        for E, c in self.keys:
            L = lam.get(E)
            cx, cy = c % 2, c // 2
            out.append(L[cy::2, cx::2] if L is not None else None)
        H, Wd = next(o for o in out if o is not None).shape
        return np.stack([o if o is not None else np.zeros((H, Wd)) for o in out])

    def mean_image(self, lam):
        maps = self._class_maps(lam)
        return _fft_conv_sum(maps, self.kmean, maps.shape[1:])

    def image(self, lam, rng):
        maps = self._class_maps(lam)
        mean = _fft_conv_sum(maps, self.kmean, maps.shape[1:])
        z = rng.standard_normal((len(self.cidx),) + maps.shape[1:]) * np.sqrt(maps[self.cidx])
        img = mean + _fft_conv_sum(z, self.ckern, maps.shape[1:])
        if self.m.det.startswith("csi") and self.sigma_e > 0:
            img = img + rng.normal(0.0, self.sigma_e, img.shape)
        return img


# ------------------------------------------------------------------ event model (exact, for checks and radiographs)
def event_image(det, keV, nx, ny, xrays_per_pixel, transmission=None, rng=None, thresholds=None,
                sigma_e=None, chunk=400_000):
    """Every X-ray: random pixel + random library X-ray (its own sub-pixel hit position).
    transmission(x_mm, y_mm) -> probability the X-ray passes the object. Returns (nb, ny, nx)."""
    rng = rng or np.random.default_rng(1)
    b, raw = load_raw(det, keV)
    nb = channels(det, thresholds)
    pad = R
    img = np.zeros((nb, ny + 2 * pad, nx + 2 * pad))
    total = rng.poisson(xrays_per_pixel * nx * ny)
    dy, dx = np.mgrid[-R:R + 1, -R:R + 1]
    done = 0
    while done < total:
        n = min(chunk, total - done); done += n
        ix = rng.integers(0, nx, n); iy = rng.integers(0, ny, n)
        e = rng.integers(0, len(raw), n)
        if transmission is not None:
            x = (ix + 0.5) * PITCH + b[e, 0]; y = (iy + 0.5) * PITCH + b[e, 1]
            keep = rng.random(n) < transmission(x, y)
            ix, iy, e = ix[keep], iy[keep], e[keep]
        r = readout(det, raw[e], rng, thresholds)                        # (n, nb, 7, 7)
        py = (iy[:, None, None] + pad + dy).ravel()
        for ch in range(nb):
            px = (ix[:, None, None] + pad + dx)
            flat = (py * (nx + 2 * pad) + px.ravel())
            img[ch].ravel()[:] += np.bincount(flat, weights=r[:, ch].ravel(), minlength=img[ch].size)
    img = img[:, pad:pad + ny, pad:pad + nx]
    s_e = SIGMA_E if sigma_e is None else sigma_e
    if det.startswith("csi") and s_e > 0:
        img = img + rng.normal(0.0, s_e, img.shape)
    return img


# ------------------------------------------------------------------ DQE straight from the library
def presampled_mtf_dqe(det, keV, freqs, thresholds=None, noise_draws=4, seed=3):
    """Presampled MTF and quantum-limited DQE(f) along x for X-rays of one energy.
    Each X-ray's response S(f) = sum_pixels r_p exp(-2 pi i f (x_p - x_hit)) (columns summed = line response);
    MTF = |<S(f)>| / <S(0)>,  DQE(f) = |<S(f)>|^2 / <|S(f)|^2>   (<> over all incident X-rays, incl. lost ones).
    DQE(0) = absorption x Swank factor (x counting losses / double counts for CZT)."""
    rng = np.random.default_rng(seed)
    b, raw = load_raw(det, keV)
    reps = 1 if det.startswith("csi") else noise_draws
    rr = np.concatenate([readout(det, raw, rng, thresholds) for _ in range(reps)]).sum(1)   # all bins together
    bx = np.concatenate([b[:, 0]] * reps)
    col = rr.sum(1)                                                        # (N, 7) column sums
    xs = np.arange(-R, R + 1) * PITCH
    mS = np.zeros(len(freqs), complex); m2 = np.zeros(len(freqs))
    for i, f in enumerate(freqs):
        S = (col * np.exp(-2j * np.pi * f * (xs[None, :] - bx[:, None]))).sum(1)
        mS[i] = S.mean(); m2[i] = (np.abs(S) ** 2).mean()
    mtf = np.abs(mS) / np.abs(mS[0])
    dqe = np.abs(mS) ** 2 / m2
    return mtf, dqe


def spectrum_mtf_dqe(det, freqs, spec_keV, spec_w, thresholds=None):
    """presampled MTF and DQE(f) for a whole X-ray spectrum (signal of all X-rays together:
    energy-weighted for CsI, counted for CdZnTe). spec_w: relative number of X-rays per spec_keV bin;
    every bin is split between the two nearest library energies."""
    E = np.asarray(lib_energies(det), float)
    w = np.zeros(len(E))
    for e, we in zip(spec_keV, spec_w):
        e = np.clip(e, E[0], E[-1]); i = min(np.searchsorted(E, e, side="right") - 1, len(E) - 2)
        f = (e - E[i]) / (E[i + 1] - E[i]); w[i] += we * (1 - f); w[i + 1] += we * f
    w /= w.sum()
    rng = np.random.default_rng(3)
    xs = np.arange(-R, R + 1) * PITCH
    mS = np.zeros(len(freqs), complex); m2 = np.zeros(len(freqs))
    for e, we in zip(E, w):
        if we <= 0: continue
        b, raw = load_raw(det, int(e))
        reps = 1 if det.startswith("csi") else 4
        col = np.concatenate([readout(det, raw, rng, thresholds) for _ in range(reps)]).sum((1, 2))
        bx = np.concatenate([b[:, 0]] * reps)
        for i, fi in enumerate(freqs):
            S = (col * np.exp(-2j * np.pi * fi * (xs[None, :] - bx[:, None]))).sum(1)
            mS[i] += we * S.mean(); m2[i] += we * (np.abs(S) ** 2).mean()
    return np.abs(mS) / np.abs(mS[0]), np.abs(mS) ** 2 / m2
