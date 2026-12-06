#!/bin/bash
# Geant4 detector-response library for analysis/engine.py (images at any dose, DQE, CT).
# Every X-ray hits the central pixel at a random position; its raw response in the 7 x 7 pixels
# around it is stored. One file per detector and energy: results/lib/<det>_<E>keV_lib.f32
#   GEANT4_INSTALL=/path/to/geant4-install ./scripts/run_lib.sh
# Optional: THREADS=8  N_CSI=20000  N_CZT=40000  YIELD_SCALE=0.25  ENERGIES="15 20 ... 80"  DETS="czt csi_septa"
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
T=${THREADS:-8}; NCSI=${N_CSI:-20000}; NCZT=${N_CZT:-40000}; YS=${YIELD_SCALE:-0.25}
ENERGIES=${ENERGIES:-"15 20 25 30 35 40 45 50 55 60 65 70 75 80"}
DETS=${DETS:-"czt csi_septa"}
mkdir -p results/lib
for d in $DETS; do
  for E in $ENERGIES; do
    if [ "$d" = czt ]; then N=$NCZT; else N=$NCSI; fi
    echo "== lib $d $E keV ($N X-rays) $(date +%H:%M:%S)"
    ./build/dvi_sim $d lib $N results/lib/${d}_${E}keV $T $((1000 + E)) $E $YS > /dev/null
  done
done
echo "== lib all done $(date +%H:%M:%S)"
