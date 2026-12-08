#!/bin/bash
# Interaction sites in CdZnTe / CdTe for the charge-sharing model analysis/charge_model.py
# (the approach of Bhattarai et al., Med Phys 2025: Geant4 for the X-ray and electron transport,
#  an analytical charge cloud for diffusion and Coulomb repulsion).
# One file per detector, thickness and energy: results/dep/<det>_<t>mm_<E>keV_sites.f32
#   GEANT4_INSTALL=/path/to/geant4-install ./scripts/run_dep.sh
# Optional: THREADS=8  N=40000  ENERGIES="15 20 ... 120"  SETS="czt:1.0 czt:1.6 cdte:1.6"
set -e
cd "$(dirname "$0")/.."
G4="${GEANT4_INSTALL:-$HOME/geant4/geant4-install}"
[ -d /Applications/CMake.app/Contents/bin ] && export PATH="/Applications/CMake.app/Contents/bin:$PATH"
if [ -f "$G4/bin/geant4.sh" ]; then
  pushd "$G4/bin" >/dev/null; source ./geant4.sh; popd >/dev/null
else
  echo "geant4.sh not found in $G4/bin – set GEANT4_INSTALL"; exit 1
fi
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$G4" >/dev/null
cmake --build build -j "${THREADS:-8}"
T=${THREADS:-8}; N=${N:-40000}
ENERGIES=${ENERGIES:-"15 20 25 30 35 40 45 50 55 60 65 70 75 80 85 90 95 100 105 110 115 120"}
SETS=${SETS:-"czt:1.0 czt:1.6 cdte:1.6"}
mkdir -p results/dep
for set in $SETS; do
  d=${set%%:*}; t=${set##*:}
  for E in $ENERGIES; do
    echo "== dep $d ${t} mm $E keV ($N X-rays) $(date +%H:%M:%S)"
    DVI_SEMI_MM=$t ./build/dvi_sim $d dep $N results/dep/${d}_${t}mm_${E}keV $T $((2000 + E)) $E > /dev/null
  done
done
echo "== dep all done $(date +%H:%M:%S)"
