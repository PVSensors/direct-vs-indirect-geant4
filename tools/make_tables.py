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
