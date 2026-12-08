"""Input tables for analysis/engine.py and analysis/ct_sim.py (run once; needs: pip install spekpy xraylib).
   data/spectrum_80kVp.csv : X-ray tube spectrum (SpekPy), photons per keV bin, normalised to 1
   data/mu_tables.csv      : mass attenuation (cm2/g, total with coherent) for the phantom materials,
                             and the mass energy-absorption coefficient of air (for air kerma)"""
import os, numpy as np, spekpy, xraylib as xl
here = os.path.join(os.path.dirname(__file__), "..", "data"); os.makedirs(here, exist_ok=True)
E = np.arange(10, 81, 1.0)                      # keV, bin centres

KVP, ANODE, AL_MM = 80, 12, 2.5
s = spekpy.Spek(kvp=KVP, th=ANODE); s.filter("Al", AL_MM)
k, phi = s.get_spectrum(edges=False)            # 0.5 keV default steps
fl = np.interp(E, k, phi, left=0, right=0)
fl[E > KVP] = 0; fl /= fl.sum()
np.savetxt(os.path.join(here, "spectrum_80kVp.csv"), np.c_[E, fl], delimiter=",",
           header=f"keV,fraction  # SpekPy {KVP} kVp, W anode {ANODE} deg, {AL_MM} mm Al; mean {np.sum(E*fl):.1f} keV", comments="")

def cs(formula):
    return np.array([xl.CS_Total_CP(formula, e) for e in E])
cols = {"water": cs("H2O"), "iodine": cs("I"), "hydroxyapatite": cs("Ca10P6O26H2"),
        "tungsten": cs("W"), "pmma": cs("C5H8O2")}
air = xl.GetCompoundDataNISTByName("Air, Dry (near sea level)")
cols["air_muen"] = np.array([sum(w * xl.CS_Energy(z, e) for z, w in zip(air["Elements"], air["massFractions"])) for e in E])
np.savetxt(os.path.join(here, "mu_tables.csv"), np.c_[E, *cols.values()], delimiter=",",
           header="keV," + ",".join(cols), comments="", fmt="%.6g")
print("mean energy", np.sum(E * fl), "keV; iodine mu/rho at 30/34 keV", np.interp([30, 34], E, cols["iodine"]))

# 120 kVp spectrum of Bhattarai et al. (Med Phys 2025): W anode 8 deg, 4 mm Al -> data/spectrum_120kVp.csv
E2 = np.arange(10, 121, 1.0)
s2 = spekpy.Spek(kvp=120, th=8); s2.filter("Al", 4.0)
k2, phi2 = s2.get_spectrum(edges=False)
f2 = np.interp(E2, k2, phi2, left=0, right=0); f2[E2 > 120] = 0; f2 /= f2.sum()
np.savetxt(os.path.join(here, "spectrum_120kVp.csv"), np.c_[E2, f2], delimiter=",",
           header=f"keV,fraction  # SpekPy 120 kVp, W anode 8 deg, 4 mm Al (Bhattarai et al. 2025); mean {np.sum(E2*f2):.1f} keV",
           comments="")
