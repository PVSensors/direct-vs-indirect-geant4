# Direct vs indirect conversion – Geant4 simulation (CsI:Tl vs CdZnTe)

This repository contains the Geant4 simulation behind Figure 5 and Table 1 in the PV Sensors article [*Direct vs indirect conversion in X-ray and gamma-ray detectors*](https://pvsensors.com/blog/materials/direct-vs-indirect-detector-materials).

## View the results in JupyterLab

Open [`direct-vs-indirect-results.ipynb`](direct-vs-indirect-results.ipynb) to see the saved figures. GitHub can display the notebook outputs directly. To rerun the notebook locally, open a terminal in the repository folder and set up a Python environment.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-notebook.txt
jupyter lab direct-vs-indirect-results.ipynb
```

In JupyterLab, select the Python 3 kernel and choose **Run → Run All Cells**. The notebook reads the saved files in `results/` and only needs the Python environment. [JupyterLab installation guide](https://jupyterlab.readthedocs.io/en/stable/getting_started/installation.html)

## 1. Install Geant4 for new simulations

The supplied results were generated with Geant4 **11.4.3**. Use a C++17 compiler and CMake 3.16 or newer. On macOS, install the Xcode command-line tools with `xcode-select --install`. If you installed CMake as an app, use `export PATH="/Applications/CMake.app/Contents/bin:$PATH"` in the terminal. Linux users can install the compiler and CMake through their distribution. The shell scripts can also run on Windows through WSL. [Geant4 11.4.3 release](https://geant4.web.cern.ch/download/11.4.3.html) · [Geant4 installation guide](https://geant4.web.cern.ch/documentation/dev/ig_html/InstallationGuide/)

If Geant4 11.4.3 is already installed, set `GEANT4_INSTALL` to the directory containing `bin/geant4.sh` and skip to section 2. Use a clean terminal to install it from source.

```sh
mkdir -p "$HOME/geant4"
cd "$HOME/geant4"
git clone --depth 1 --branch v11.4.3 https://gitlab.cern.ch/geant4/geant4.git geant4-src
cmake -S geant4-src -B geant4-build \
  -DCMAKE_INSTALL_PREFIX="$HOME/geant4/geant4-install" \
  -DCMAKE_BUILD_TYPE=Release \
  -DGEANT4_BUILD_MULTITHREADED=ON \
  -DGEANT4_INSTALL_DATA=ON
cmake --build geant4-build --parallel 6
cmake --install geant4-build

export GEANT4_INSTALL="$HOME/geant4/geant4-install"
"$GEANT4_INSTALL/bin/geant4-config" --version
```

The first build downloads the Geant4 physics datasets. The version check should print `11.4.3`.

## 2. Run the detector comparison

From the repository folder, activate the environment from the notebook section or install the smaller analysis environment below.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Set `GEANT4_INSTALL` to the path on your machine and run the detector comparison.

```sh
export GEANT4_INSTALL="$HOME/geant4/geant4-install"
THREADS=6 bash scripts/run_all.sh
```

The script builds the application, runs the bar and point-spread simulations for each geometry, and regenerates the figures in `results/`. At the default settings it launches 40,000 primaries for each central-pixel response and 600 primary X-rays per pixel for each bar image. A full run can take an hour or more. Keep a copy of the shipped results if you want to compare them to a new run.

For a quick pipeline check, start from a separate clone or copy so the short-run results go into their own `results/` directory.

```sh
THREADS=4 N_PSF=4000 N_BARS=20 bash scripts/run_all.sh
```

The reduced sample sizes produce noisier images and MTF estimates. For the detector-response library, dose series, DQE, and iodine phantom simulation, see sections 6 and 7.

## Detector configurations and saved results

The comparison uses three detector geometries at 200 µm pitch with the same incident beam.

| Detector | Structure (beam enters from the top) | Signal |
|---|---|---|
| **Indirect – CsI:Tl** (`csi_septa`) | Teflon top reflector 50 µm · CsI:Tl 0.6 mm, one cell per pixel, separated by 20 µm white reflective septa (TiO₂–epoxy) · optical coupling 20 µm (n = 1.5) · Si photodiode array | scintillation photons are **tracked one by one** (Geant4 optical physics) to the photodiodes; each pixel adds up the light (energy-integrating) |
| **Direct – CdZnTe** (`czt`) | Cd₀.₉Zn₀.₁Te 1.0 mm · pixel anodes at the back, cathode at the front, 1000 V/cm | the charge of every energy deposit drifts to the anodes with thermal diffusion; a pixel **counts** an X-ray when its charge is above 20 keV (1 keV rms noise) |
| Reference – CsI:Tl without septa (`csi_bulk`) | as the indirect detector, but one continuous CsI:Tl layer | as above |

Each detector is simulated in two configurations.

* **Bar pattern** – a parallel 60 keV beam through 0.1 mm tungsten bars, 0.625–2.5 line pairs/mm (Nyquist of 200 µm pixels = 2.5 lp/mm), 600 X-rays per pixel → image.
* **Pencil beam** – 40 000 X-rays spread uniformly over one pixel → point spread, pixel crosstalk and the
  **presampled line spread function (LSF)**, whose Fourier transform is the **presampled MTF**.

The project also includes two extended simulations.

* **Detector-response library** – Geant4 stores the raw response of every single X-ray (light per pixel for CsI:Tl,
  charge per pixel for CdZnTe) at 14 energies, 15–80 keV. A small Python engine then builds images with **any number of
  X-rays – real dose levels** – and the **DQE**, without tracking billions of light photons again.
* **Virtual CT with iodine** – a 3D scan (360 views, 80 kVp) of a water phantom with **iodine rods 1–15 mg/mL**, a bone
  rod and fine Derenzo rods, for both detectors: CT images at several doses, **iodine CNR vs concentration**, and for
  CdZnTe the **energy bins and an iodine map**.

## Results (60 keV, 200 µm pixels, `results/*.csv`)

| | CdZnTe (direct) | CsI:Tl with septa (indirect) | CsI:Tl without septa |
|---|---|---|---|
| MTF at 1 / 2 / 2.5 lp/mm | 0.88 / 0.65 / 0.52 | 0.80 / 0.58 / 0.49 | 0.09 / 0.02 / 0.01 |
| Share of full-array signal in the illuminated pixel | 77.2 % | 72.6 % | 4.2 % |
| Primaries producing signal in at least one pixel | 95.5 % | 70.8 % | 87.2 % |
| signal per X-ray | 1.18 counts (shared events count twice) | 33 detected optical photons (5 % yield) | 77 detected optical photons |

An ideal 200 µm pixel has MTF 0.94, 0.76 and 0.64 at 1, 2 and 2.5 lp/mm, respectively. The full-array fractions use the raw `*_psf_summary.txt` files. The neighbourhood crosstalk plot normalises over a smaller recorded window. In that window, continuous CsI:Tl puts 6.0 % of the recorded signal in the illuminated pixel.

![Three detectors: without septa, with septa, direct](results/figure_three_detectors.png)
![All three detectors: crosstalk and line spread functions](results/figure_supplementary.png)

## 3. Reproduce the figure of the article

The article’s Figure 5 is `results/figure_three_detectors.png`. From top to bottom, it shows continuous CsI:Tl, CsI:Tl with septa and CdZnTe. The two-detector version `results/figure_detector_to_image.png` and its 1920×1080 copy
`figure_detector_to_image_video.png` are used in the explainer video. It is drawn by
[`analysis/make_figures.py`](analysis/make_figures.py) from these files:

| File | Content |
|---|---|
| `<det>_bars_image.csv` | `ix, iy, signal` – detected optical photons (CsI:Tl) or counts (CdZnTe) per pixel, 96 × 32 pixels |
| `<det>_psf_lsf.csv` | `u_mm, mean_signal, n` – presampled LSF: column signal versus distance between column centre and X-ray, 5 µm bins |
| `<det>_psf_psf2d.csv` | `dx, dy, signal` – summed signal around the hit pixel (crosstalk) |
| `<det>_*_summary.txt` | number of X-rays, events with signal, signal per X-ray, fraction in the hit pixel |
| `mtf.csv`, `ctf_bars.csv`, `crosstalk.csv` | the numbers plotted (written by `make_figures.py`) |

Image noise is set by the number of X-rays: the relative noise of a pixel is about 1/√N, so 600 X-rays per pixel
give ~4 % and 80 give ~11 %. The MTF comes from the pencil-beam runs and does not depend on `N_BARS`.

Image processing is minimal and stated in the script: flat-field correction with the open rows above and below the
bars, grey scale 0.25–1.15. MTF = |FFT(LSF)| normalised at zero frequency, no smoothing; the dashed line is the MTF of an
ideal 200 µm pixel, |sinc(f · 0.2 mm)|. Random seeds are fixed (1 for pencil beam, 2 for bars), so runs are reproducible
with the same Geant4 version and number of threads.

## 4. What you can change (`src/dvi_sim.cc`, top of the file)

| Parameter | Default | Meaning |
|---|---|---|
| `NX, NY, pitch` | 96, 32, 0.2 mm | pixel grid (also change `NX, NY, PITCH` in `make_figures.py`) |
| `tCsI`, `septa` | 0.6 mm, 20 µm | scintillator thickness and septa width |
| `tCoup` | 20 µm | optical coupling between scintillator and photodiodes – **the main source of crosstalk** in the pixelated design (try 10–50 µm) |
| `REFLECTIVITY` of `Teflon`, `TiO2Septa` | 0.95 (ground, σα = 0.2) | top reflector and septa |
| `EFFICIENCY` of the photodiode surface | 0.8 | photodiode quantum efficiency |
| `yield_scale` (command line) | 0.05 | fraction of the real CsI:Tl light yield (54 000 photons/MeV) that is tracked – it only changes the light statistics, not where the light goes; 1.0 is 20× slower |
| `tCZT` (`DVI_SEMI_MM`), `fieldVcm` | 1.0 mm, 1000 V/cm | CdZnTe / CdTe thickness (environment variable) and bias field of the built-in diffusion model (σ ≈ 23 µm for a 1 mm drift); the fuller charge model of section 8 is applied in Python |
| `cztThreshold`, `cztNoise` | 20 keV, 1 keV | counting threshold and electronic noise |
| `kLpmm`, `barThick` | 0.625–2.5 lp/mm, 0.1 mm W | bar pattern |

## 5. What is simulated – and what is not

Simulated with Geant4: photoelectric absorption, Compton and Rayleigh scattering (Livermore models), K-fluorescence
of Cs, I, Cd and Te and its re-absorption in neighbouring pixels, electron transport (5 µm cut), scintillation and the
transport of every tracked optical photon with refraction and total internal reflection, reflection at the top reflector
and the septa (unified model), absorption at the photodiodes. For CdZnTe, charge collection is added in the stepping
action: each deposit's electron cloud drifts to the anodes with Gaussian thermal diffusion and is shared between pixels
by integrating the Gaussian over the pixel areas.

Not simulated: Swank noise from the light-yield statistics at full yield (5 % of the photons are tracked in the bar and pencil-beam runs, 25 % in the library), columnar
(needle) CsI, the photodiode fill factor and TFT read-out, electronic noise in the CsI:Tl image (added in the library engine, section 6), charge trapping, hole
signal and the small-pixel effect in CdZnTe, charge-cloud repulsion (added in section 8), polarisation, pile-up and dead time, an X-ray tube
spectrum (monoenergetic beam; the CT of section 7 uses an 80 kVp spectrum) and the anti-scatter grid. Results depend on these choices – they show the
*mechanisms* (light spread vs charge sharing) with realistic materials, not the performance of a specific product.

## 6. More X-rays: real dose levels and DQE (detector-response library)

Tracking every light photon is slow: a CsI:Tl image with 600 X-rays per pixel takes ~25 min, a real radiograph
(~3 600 per pixel) would take hours and a CT scan days. So Geant4 is run **once per detector and energy** and the
response of every X-ray is stored; images are then assembled from these single-X-ray responses.

```bash
GEANT4_INSTALL="$HOME/geant4/geant4-install" bash scripts/run_lib.sh   # ~8 min (CZT 20 s, CsI:Tl ~7 min, 8 threads)
python3 analysis/dose_figures.py                                       # radiographs at real doses + DQE (~10 min)
```

* `dvi_sim <det> lib <N> <out> [threads] [seed] [keV] [yield_scale]` – N X-rays uniformly over the central pixel;
  each record (`*_lib.f32`, float32) = hit position (x, y) relative to the pixel centre, the 7 × 7 pixel signals,
  and the signal outside the window. Raw signal = detected optical photons (CsI:Tl, run at `yield_scale` 0.25,
  i.e. 13 500 photons/MeV, divided back in the engine) or collected charge in keV before noise and threshold (CdZnTe).
  Defaults: 20 000 X-rays (CsI:Tl) and 40 000 (CdZnTe) at 15, 20, … 80 keV.
* [`analysis/engine.py`](analysis/engine.py) – read-out and two image models:
  *event mode* (every X-ray of the image is a library X-ray at its own sub-pixel position – exact) and
  *moment mode* (per pixel the sum of many X-rays is drawn with the exact mean and covariance of the library response,
  in 2 × 2 sub-pixel classes – fast at any dose, used for CT). Read-out added here: CsI:Tl electronic noise
  1 000 e⁻ rms per pixel and frame (flat-panel-like); CdZnTe 1 keV rms noise, threshold 20 keV, optional energy bins.
* **Checks:** the library reproduces the full Geant4 MTF at 2 lp/mm (CsI:Tl 0.59 vs 0.58, CdZnTe 0.65 vs 0.65);
  moment mode reproduces event mode (flat field, 500 X-rays/pixel: variance/mean 0.99 vs 1.00, neighbour
  correlation 0.07 vs 0.07) and the DQE(0) of the library (0.61 vs 0.61 CsI:Tl, 0.73 vs 0.72 CdZnTe).

How many X-rays is real? At 60 keV, 1 µGy of air kerma is ~34 000 X-rays/mm² ≈ 1 360 per 200 µm pixel:

| | fluoroscopy frame | our first figure | radiograph | high dose |
|---|---|---|---|---|
| air kerma at the detector | 0.03 µGy | 0.41 µGy | 2.5 µGy | 10 µGy |
| X-rays per pixel | 44 | 595 | 3 630 | 14 521 |
| pixel noise CsI:Tl / CdZnTe | 15.6 / 14.2 % | 4.2 / 3.8 % | 1.7 / 1.6 % | 0.9 / 0.8 % |

![Real dose levels](results/figure_dose_series.png)

**DQE** (detective quantum efficiency, presampled, from the library: DQE(f) = |⟨S(f)⟩|² / ⟨|S(f)|²⟩ over all
incident X-rays) – the share of the X-ray information each detector keeps; 1/DQE is the relative dose needed for the
same signal-to-noise ratio:

| | DQE(0) 60 keV | DQE(2 lp/mm) 60 keV | DQE(0) 80 kVp |
|---|---|---|---|
| CsI:Tl with septa | 0.64 | 0.33 | 0.61 |
| CdZnTe | 0.85 | 0.50 | 0.72 |

CsI:Tl loses the X-rays absorbed in the septa (fill factor 0.81) and adds light-statistics (Swank) noise; CdZnTe loses
X-rays to K-escape and below-threshold shared charge (more at low energy – hence 0.72 for the spectrum) and counts some
shared X-rays twice. Note: the *pixel* noise of CsI:Tl looks lower than its DQE suggests because light sharing blurs
(smooths) the noise as well as the image.

![DQE](results/figure_dqe.png)

## 7. Virtual CT with iodine (3D)

Generate the response library in section 6 before running these commands. To regenerate all six doses in the saved metrics, first run `python3 analysis/ct_sim.py --doses 0.5 2 8`. The second CT run sets the three doses displayed in the figures. Volume arrays are written under `results/ct/`.

Why iodine: iodine (Z = 53) is the CT contrast agent – it makes blood vessels, perfused organs and tumours visible.
Its K-edge (33.2 keV) lies inside the CT spectrum, so most of the iodine contrast is carried by low-energy X-rays.
An energy-integrating detector weights every X-ray by its energy (low-energy X-rays count least) and adds electronic
noise; a photon-counting detector gives every X-ray the same weight and can sort them into energy bins. Phantom studies
therefore scan rods of known concentration (here 1, 2, 5, 10, 15 mg/mL, as in Dabli et al. 2025) and compare the
contrast-to-noise ratio (CNR) at equal dose.

```bash
python3 analysis/ct_sim.py --doses 0.05 0.2 1
python3 analysis/ct_figures.py
```

* **Object** ([`analysis/ct_sim.py`](analysis/ct_sim.py)): water cylinder 20 mm. Lower half: iodine rods 3 mm
  (1/2/5/10/15 mg/mL), bone rod (hydroxyapatite 200 mg/mL), 50 µm tungsten wire in the centre (CT MTF). Upper half:
  Derenzo rods of hydroxyapatite 1 000 mg/mL, 1.0/0.8/0.6/0.5/0.4/0.3 mm. 80 kVp tungsten spectrum with 2.5 mm Al
  (SpekPy, mean 42.9 keV) and attenuation from xraylib (`data/`, made by `tools/make_tables.py`); exact line integrals,
  4 sub-samples per 0.1 mm.
* **Scan:** parallel beam, 360 views over 180°, detector 128 × 48 pixels of 0.2 mm, each view imaged with the Geant4
  library (moment mode, all 14 energies, 2 × 2 sub-pixel classes). Dose = air kerma summed over all views
  (1 mGy = 2 557 X-rays per pixel per view). CdZnTe bins: 20–33, 33–45, 45–80 keV.
* **Reconstruction:** filtered back-projection (ramp × Hann), 128 × 128 × 48 voxels of 0.2 mm. HU from the water
  around the centre.
* **Fair comparison:** light spread in CsI:Tl blurs the noise too, so voxel noise alone favours the blurrier detector.
  For the iodine CNR the CdZnTe volume is first filtered to the CsI:Tl resolution (filter = MTF_CsI/MTF_CZT, from the
  library), then both get the same soft-tissue kernel (Gaussian 0.3 mm) and 1 mm slices – as clinical iodine CNR
  measurements are made at matched resolution. Noise = SD of (noisy − noise-free scan), i.e. pure noise.

Results (`results/ct/metrics.json`):

| dose (air kerma) | noise CsI:Tl / CdZnTe | CNR 2 mg/mL CsI:Tl / CdZnTe | CNR 15 mg/mL CsI:Tl / CdZnTe |
|---|---|---|---|
| 0.05 mGy | 57 / 51 HU | 1.9 / 2.1 | 13.4 / 15.1 |
| 0.2 mGy | 28 / 25 HU | 3.9 / 4.4 | 27.8 / 31.3 |
| 1 mGy | 12 / 11 HU | 9.0 / 9.7 | 63.3 / 69.7 |

* **Iodine CNR: CdZnTe ×1.10** (×1.09–1.12 over six simulated air-kerma settings, 0.05–8 mGy). A square-root noise scaling estimate gives about 82 % of the simulated air kerma for the same CNR in this phantom.
  This is close to the +11 % measured at 80 kV by Yu et al. (2016). Most of it is the higher DQE; the energy weighting
  itself adds ~1 % iodine contrast (777 vs 769 HU at 15 mg/mL) at 80 kVp in this small phantom. Weighting the three
  bins for iodine gave ×1.10 – no extra gain here.
* **Iodine map** (CdZnTe only, water + iodine decomposition of the three bins, 1 mGy): 1.24 / 1.87 / 5.31 / 10.62 / 15.21
  mg/mL for 1 / 2 / 5 / 10 / 15, water reads 0.04 ± 1.3 mg/mL (voxel SD). An energy-integrating detector cannot do this
  from one scan.
* **CT resolution** (wire, includes the Hann filter): MTF at 1 lp/mm 0.41 (CsI:Tl) vs 0.46 (CdZnTe); in the Derenzo
  section both resolve 0.4 mm rods, neither 0.3 mm.

![CT overview](results/ct/figure_ct_overview.png)
![Iodine CNR](results/ct/figure_ct_iodine.png)
![Energy bins and iodine map](results/ct/figure_ct_spectral.png)

What the CT part does **not** include: scatter in the object (20 mm phantom, parallel beam – small), cone-beam geometry,
anti-scatter grid, pile-up and dead time at high count rates (the counting detector is in its low-rate limit), detector
afterglow and lag, iterative reconstruction. The phantom is small (20 mm), so it needs far fewer X-rays than a patient:
the 0.05–1 mGy scans here give photon numbers per pixel like a much higher dose through an adult. The CNR *ratio*
between the detectors is the meaningful result.

## 8. Charge sharing after Bhattarai et al. (2025) – a check of the CdZnTe model

Bhattarai et al. built a customizable model of photon-counting CT detectors (DukeCounter) in the same two steps as
this project – Geant4 with the Livermore physics for the X-ray and electron transport, then an analytical Gaussian
charge cloud for charge sharing – and validated it against a clinical CdTe scanner (Med. Phys. 52, e70195, 2025).
Their charge cloud is more complete than the thermal diffusion of `dvi_sim`: it adds Coulomb repulsion, the initial
size of the cloud and Fano fluctuations, at a realistic bias of about 6 000–7 000 V/cm. This section adds that model,
compares it with their published curves and repeats the CdZnTe result of the article with it.

```bash
GEANT4_INSTALL="$HOME/geant4/geant4-install" bash scripts/run_dep.sh   # 66 Geant4 runs, ~3 min with 8 threads
python3 analysis/charge_model.py                                       # ~15 s -> results/charge_model/
```

* **Geant4** (`dvi_sim czt|cdte dep N out`, thickness from `DVI_SEMI_MM`): N X-rays at one point; electron tracks are
  sampled in 1 µm steps and every energy deposit is kept. Deposits closer than 10 µm are joined into *interaction
  sites* – one electron track each; a re-absorbed fluorescence or Compton-scattered X-ray starts a new site. Every site
  is stored with its position, drift length to the anodes, energy and **r95**, the radius that holds 95 % of its energy
  (the paper's definition of the initial cloud size σᵢ). Sets: CdZnTe 1.0 mm (the article), CdZnTe and CdTe 1.6 mm
  (the paper), 15–120 keV in 5 keV steps, 40 000 X-rays each (`results/dep/`, 160 MB, not in git).
* **Charge model** ([`analysis/charge_model.py`](analysis/charge_model.py), numpy only): every site becomes a 2D
  Gaussian with Eq. 1 of the paper,
  σ² = 2k<sub>B</sub>T·zd/(qU) + zdNq/(10πεU)·1/(√5·σᵢ) + σᵢ² (diffusion, repulsion, initial size;
  z = drift length, d = thickness, U = bias, N = electron–hole pairs with Fano fluctuation), with the constants of their
  Table 1 (CdTe 4.4 eV, F = 0.12, ε<sub>r</sub> = 10.2; CZT 4.6 eV, 0.14, 10; 313 K) and σᵢ(E) from our own sites.
  Pixel pitch, bias, temperature, noise (1 keV rms) and thresholds (20 and 65 keV) are applied here, so one Geant4 run
  serves any pixel design. 120 kV spectrum as in the paper: SpekPy, 8° W anode, 4 mm Al (`data/spectrum_120kVp.csv`,
  mean 57.9 keV).

**Comparison with the paper** (CdTe and CZT 1.6 mm, 0.50 × 0.60 mm pixels, 1000 V; the paper's values are read from
its Figures 5 and 6, ±0.03):

| | Bhattarai et al. 2025 | This model |
|---|---|---|
| initial cloud radius r95 at ~60 keV / 115–120 keV | 3.3 / 10.5–11.9 µm | 4.1 / 9.0–9.2 µm |
| hit pixel, 20 keV threshold, CdTe at 50 / 80 / 120 keV | 0.99 / 0.92 / 0.60 | 0.93 / 0.90 / 0.56 |
| hit pixel in the K-escape dip, 30–35 keV | 0.73–0.78 | 0.70–0.72 |
| side neighbour / corner pixel, 20 keV, 80 keV | ≈ 0.03 / ≈ 0.004 | 0.032–0.042 / 0.003 |
| mean difference of the hit-pixel curve above 60 keV (20 keV threshold) | – | 0.02 (CdTe), 0.03 (CZT) |

![Comparison with Bhattarai et al. 2025](results/charge_model/figure_paper_check.png)
![3 x 3 response](results/charge_model/figure_response_3x3.png)

The shapes agree: the K-escape dip just above the Cd and Te K-edges (fluorescence leaves and the rest of the energy
falls below 20 keV), the maximum at 55–65 keV, the fall at high energies where more X-rays pass through, and the
crosstalk into the neighbours. The largest difference is just above a threshold (20–30 keV, and 65–75 keV for the
65 keV threshold): there our model loses more counts to charge sharing. In our geometry the X-rays enter through the
cathode, so a low-energy X-ray absorbed near the entrance drifts the full thickness and makes a large cloud. With the
paper's σᵢ curve and the depth measured from the entrance face instead, our model gives 0.94 at 25 keV and the mean
difference halves (0.06 → 0.03 for CdTe) – the grey lines in the figure. We cannot tell from the paper which convention
was used, so both are shown.

**The article's detector** (1 mm CdZnTe, 200 µm pixels, 20 keV threshold, `figure_article_check.png`):

| charge model | MTF at 2 lp/mm, 60 keV | MTF at 2 lp/mm, 120 kV | DQE(0) 60 keV / 120 kV |
|---|---|---|---|
| article: diffusion only, 1000 V/cm | 0.65 | 0.65 | 0.85 / 0.74 |
| Bhattarai et al., 6500 V/cm | 0.66 | 0.66 | 0.86 / 0.74 |
| Bhattarai et al., 1000 V/cm | 0.71 | 0.70 | 0.82 / 0.60 |

The article's numbers hold: with the full charge cloud at a realistic bias the MTF changes by 0.01. The last row is a
lesson about thresholds: at low bias the clouds are larger, more shared X-rays fall below 20 keV in *both* pixels and
are lost – the image gets slightly sharper, but the DQE drops. DQE(0) here is ⟨S⟩²/⟨S²⟩ of the total count of one X-ray,
so it includes absorption, K-escape, lost and double counts.

![Charge cloud](results/charge_model/figure_charge_cloud.png)
![Article check](results/charge_model/figure_article_check.png)

**A correction found during this check (8 Dec 2026).** `dvi_sim` placed the small local energy deposit of a photon
interaction (the atomic binding energy, 0.7–27 keV) at the middle of the photon's step instead of at the interaction
point. For the primary beam this only changes the depth, but for fluorescence and scattered X-rays it put that energy
too close to the hit pixel. Fixed in `Stepping` (photon deposits at the end of the step); all CdZnTe results were run
again (pencil beam, bars, library, DQE, CT). CdZnTe MTF at 2 lp/mm 0.67 → 0.65, share in the hit pixel 79.5 → 77.2 %;
CsI:Tl is not affected (its signal is the tracked optical photons).

Not modelled, as in the paper: pulse pile-up, charge trapping, hole signal, crystal defects, polarisation.

## Files

| File | |
|---|---|
| `src/dvi_sim.cc` | the whole Geant4 application (geometry, physics, beam, scoring, charge transport) |
| `CMakeLists.txt` | build file (needs Geant4 ≥ 11.0) |
| `scripts/run_all.sh` | build + all six runs + figures |
| `analysis/make_figures.py` | figures and CSV tables from `results/` |
| `scripts/run_lib.sh` | Geant4 detector-response library (`results/lib/`, not in git – ~170 MB, made in ~8 min) |
| `analysis/engine.py` | images from the library: read-out, event and moment models, DQE |
| `analysis/dose_figures.py` | radiographs at real dose levels, DQE figure and `dqe.csv` |
| `analysis/ct_sim.py`, `analysis/ct_figures.py` | virtual CT of the iodine phantom, figures, `results/ct/metrics.json` |
| `scripts/run_dep.sh` | Geant4 interaction sites in CdZnTe / CdTe (`results/dep/`, not in git – 160 MB, ~3 min) |
| `analysis/charge_model.py` | charge cloud after Bhattarai et al. 2025, 3 × 3 response, comparison with the paper, check of the article (`results/charge_model/`) |
| `data/`, `tools/make_tables.py` | 80 and 120 kVp spectra (SpekPy) and attenuation tables (xraylib) |
| `results/` | the CSV results and figures used in the article |

## References

* S. Agostinelli et al., *Geant4 – a simulation toolkit*, Nucl. Instrum. Methods A **506**, 250–303 (2003), [doi:10.1016/S0168-9002(03)01368-8](https://doi.org/10.1016/S0168-9002(03)01368-8)
* J. Allison et al., *Geant4 developments and applications*, IEEE Trans. Nucl. Sci. **53**, 270–278 (2006), [doi:10.1109/TNS.2006.869826](https://doi.org/10.1109/TNS.2006.869826)
* J. Allison et al., *Recent developments in Geant4*, Nucl. Instrum. Methods A **835**, 186–225 (2016), [doi:10.1016/j.nima.2016.06.125](https://doi.org/10.1016/j.nima.2016.06.125)
* G. F. Knoll, *Radiation Detection and Measurement*, 4th ed., Wiley (2010) – scintillators (ch. 8), semiconductor imaging detectors (ch. 13)
* T. Flohr et al., *Basic principles and clinical potential of photon-counting detector CT*, Chin. J. Acad. Radiol. **3**, 19–34 (2020), [doi:10.1007/s42058-020-00029-z](https://doi.org/10.1007/s42058-020-00029-z) – septa, charge sharing, K-escape

* Z. Yu et al., *Human imaging with photon-counting-based CT at clinical dose levels: contrast-to-noise ratio and cadaver studies*, Invest. Radiol. **51**, 421–429 (2016), [PMC4899181](https://pmc.ncbi.nlm.nih.gov/articles/PMC4899181) – iodine CNR +11/23/31/38 % at 80/100/120/140 kV
* D. Dabli et al., *Photon-counting versus energy-integrating CT of abdomen-pelvis: a phantom study on the potential for reducing iodine contrast media*, Eur. Radiol. Exp. (2025), [doi:10.1186/s41747-025-00573-2](https://doi.org/10.1186/s41747-025-00573-2) – iodine inserts 1, 2, 5, 10, 15 mg/mL
* G. Poludniowski et al., *SpekPy v2.0 – a software toolkit for modeling x-ray tube spectra*, Med. Phys. **48**, 3630–3637 (2021), [doi:10.1002/mp.14945](https://doi.org/10.1002/mp.14945)
* T. Schoonjans et al., *The xraylib library for X-ray–matter interactions. Recent developments*, Spectrochim. Acta B **66**, 776–784 (2011), [doi:10.1016/j.sab.2011.09.011](https://doi.org/10.1016/j.sab.2011.09.011)
* M. Bhattarai, R. K. Panta, W. P. Segars, E. Abadi, E. Samei, *Development of a customizable model for spectral photon-counting detector CT*, Med. Phys. **52**, e70195 (2025), [doi:10.1002/mp.70195](https://doi.org/10.1002/mp.70195) – charge-cloud model (Eq. 1, Table 1), 3 × 3 response (Fig. 6), initial cloud radius (Fig. 5), 120 kV spectrum
* E. S. Dreier et al., *Spectral correction algorithm for multispectral CdTe x-ray detectors*, Opt. Eng. **57**, 054117 (2018), [doi:10.1117/1.OE.57.5.054117](https://doi.org/10.1117/1.OE.57.5.054117) – origin of the charge-cloud formula
* R. K. Swank, *Absorption and noise in x-ray phosphors*, J. Appl. Phys. **44**, 4199–4203 (1973), [doi:10.1063/1.1662918](https://doi.org/10.1063/1.1662918)

## License

Code: MIT – see [`LICENSE`](LICENSE). Geant4 itself is distributed under the [Geant4 Software License](https://geant4.web.cern.ch/download/license).

PV Sensors – <https://pvsensors.com>
