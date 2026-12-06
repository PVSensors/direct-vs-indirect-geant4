#!/bin/bash
# Build dvi_sim and run every simulation behind the figures (macOS / Linux).
#   GEANT4_INSTALL=/path/to/geant4-install ./scripts/run_all.sh
# Optional: THREADS=8  N_PSF=40000 (pencil-beam X-rays)  N_BARS=600 (X-rays per pixel)  KEV=60
set -e
cd "$(dirname "$0")/.."
G4="${GEANT4_INSTALL:-$HOME/geant4/geant4-install}"
[ -d /Applications/CMake.app/Contents/bin ] && export PATH="/Applications/CMake.app/Contents/bin:$PATH"
if [ -f "$G4/bin/geant4.sh" ]; then
  # geant4.sh must be sourced from its own folder on macOS
  pushd "$G4/bin" >/dev/null; source ./geant4.sh; popd >/dev/null
else
  echo "geant4.sh not found in $G4/bin – set GEANT4_INSTALL"; exit 1
fi
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$G4"
cmake --build build -j "${THREADS:-8}"
T=${THREADS:-8}; NP=${N_PSF:-40000}; NB=${N_BARS:-600}; KEV=${KEV:-60}
mkdir -p results
for d in czt csi_septa csi_bulk; do
  echo "== $d: pencil beam ($NP X-rays)";        ./build/dvi_sim $d psf  $NP results/${d}_psf  $T 1 $KEV
  echo "== $d: bar pattern ($NB X-rays/pixel)";  ./build/dvi_sim $d bars $NB results/${d}_bars $T 2 $KEV
done
if python3 -c "import numpy, matplotlib" 2>/dev/null; then python3 analysis/make_figures.py
else echo "Simulations done. For the figures: pip install -r requirements.txt && python3 analysis/make_figures.py"; fi
