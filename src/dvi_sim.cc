// direct-vs-indirect-geant4 : indirect (CsI:Tl + photodiodes) vs direct (CdZnTe) pixel detectors
// PV Sensors, Dec 2026 – MIT licence (see LICENSE)
//
// Usage:  dvi_sim <csi_septa|csi_bulk|czt|cdte> <psf|bars|lib|dep> <N> <out_prefix> [threads=8] [seed=1] [keV=60] [yield_scale=0.05]
//   psf  : N pencil-beam X-rays, uniformly spread over the central pixel  -> <out>_lsf.csv, <out>_psf2d.csv
//   bars : N X-rays per pixel, parallel beam through a tungsten bar pattern -> <out>_image.csv
//   lib  : N X-rays, uniformly spread over the central pixel; the raw response of every X-ray is stored
//          -> <out>_lib.f32 (float32 records: beam x, beam y [mm, from the pixel centre], 7 x 7 pixel signals
//          [row-major, dy = -3..3, dx = -3..3], signal outside the 7 x 7 window). Raw = detected optical
//          photons (CsI) or collected charge in keV before noise and threshold (CZT). Used by analysis/engine.py
//   dep  : (czt / cdte only) N X-rays at one point; every energy deposit is kept and grouped into
//          interaction sites (photo-electron or Compton-electron tracks, re-absorbed fluorescence X-rays).
//          -> <out>_sites.f32 (float32 records: event, x, y [mm, from the beam], drift length to the anodes
//          [mm], energy [keV], initial charge-cloud radius r95 [um]). analysis/charge_model.py turns the sites
//          into pixel signals with any pitch, bias, temperature, noise and thresholds (Bhattarai et al. 2025).
//   always: <out>_summary.txt
// Environment: DVI_SEMI_MM = semiconductor thickness in mm (default 1.0)
//
// Detector stack (beam enters at z = 0, along +z), same structure as in the article:
//   csi_septa : Teflon top reflector 50 um | CsI:Tl 0.6 mm, one cell per pixel, 20 um reflective septa |
//               optical coupling 20 um (n = 1.5) | Si photodiode array (detection efficiency 0.8)
//   csi_bulk  : the same without septa (one continuous CsI:Tl layer)
//   czt       : Cd0.9Zn0.1Te 1.0 mm (cdte: CdTe), pixel anodes at the back; electrons drift to the anodes with
//               thermal diffusion (sigma = sqrt(2 kT d / (q E)), E = 1000 V/cm); a pixel counts an X-ray
//               when its charge is above 20 keV (electronic noise 1 keV rms)
// Pixels: 96 x 32, pitch 0.2 mm.  Scintillation photons are tracked one by one (G4OpticalPhysics).

#include "G4Box.hh"
#include "G4EmLivermorePhysics.hh"
#include "G4EmParameters.hh"
#include "G4Event.hh"
#include "G4Gamma.hh"
#include "G4LogicalBorderSurface.hh"
#include "G4LogicalSkinSurface.hh"
#include "G4LogicalVolume.hh"
#include "G4MaterialPropertiesTable.hh"
#include "G4NistManager.hh"
#include "G4OpBoundaryProcess.hh"
#include "G4OpticalParameters.hh"
#include "G4OpticalPhoton.hh"
#include "G4OpticalPhysics.hh"
#include "G4OpticalSurface.hh"
#include "G4PVPlacement.hh"
#include "G4PVReplica.hh"
#include "G4ParticleGun.hh"
#include "G4ProcessManager.hh"
#include "G4RunManagerFactory.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4UserEventAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4AutoLock.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4UserLimits.hh"
#include "Randomize.hh"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace {

// ------------------------------------------------------------------ configuration
enum class Det { CsISepta, CsIBulk, CZT, CdTe };
struct Config {
  Det det = Det::CsISepta;
  std::string mode = "psf", out = "out";
  long n = 1000;
  int threads = 8;
  long seed = 1;
  double keV = 60.0;
  double yieldScale = 0.05;
  double semiMM = 1.0;                   // semiconductor thickness (DVI_SEMI_MM)
} cfg;

constexpr int NX = 96, NY = 32;
const double pitch = 0.2 * mm;
const double septa = 0.020 * mm;
const double tRefl = 0.050 * mm, tCsI = 0.600 * mm, tPD = 0.100 * mm;
// optical coupling (glue) between scintillator and photodiodes: light spreading sideways in this layer is the
// main source of crosstalk in the pixelated (septa) design - try 0.010-0.050 mm
const double tCoup = 0.020 * mm;
#define tCZT (cfg.semiMM * mm)
const double fieldVcm = 1000.0;          // CZT bias field, V/cm
const double kT_q = 0.02585;             // V at 300 K
const double cztThreshold = 20.0;        // keV
const double cztNoise = 1.0;             // keV rms
const double halfX = NX * pitch / 2, halfY = NY * pitch / 2;
const int IX0 = NX / 2, IY0 = NY / 2;    // pencil-beam pixel
const int LSF_COLS = 15;                 // LSF uses columns IX0 +- 15
const double LSF_BIN = 0.005 * mm;
const int LSF_NB = int(2 * (LSF_COLS + 1) * pitch / LSF_BIN);
const int PSF_R = 7;
const int LIB_R = 3;                     // library window: (2*3+1)^2 = 49 pixels
const int LIB_REC = 2 + (2 * LIB_R + 1) * (2 * LIB_R + 1) + 1;

bool IsCsI() { return cfg.det == Det::CsISepta || cfg.det == Det::CsIBulk; }
double PixCenterX(int ix) { return -halfX + (ix + 0.5) * pitch; }
double PixCenterY(int iy) { return -halfY + (iy + 0.5) * pitch; }
int PixX(double x) { return int(std::floor((x + halfX) / pitch)); }
int PixY(double y) { return int(std::floor((y + halfY) / pitch)); }
bool Inside(int ix, int iy) { return ix >= 0 && ix < NX && iy >= 0 && iy < NY; }

// ------------------------------------------------------------------ global accumulators (merged under a mutex)
G4Mutex accMutex = G4MUTEX_INITIALIZER;
std::vector<double> gImage(NX * NY, 0.0);
std::vector<double> gLsfSum, gLsfN;
std::vector<double> gPsf((2 * PSF_R + 1) * (2 * PSF_R + 1), 0.0);
long gEvents = 0, gEventsWithSignal = 0, gMultiPixel = 0;
double gSignalTotal = 0.0, gSignalCentral = 0.0;
std::vector<float> gLib;                 // lib mode: one record of LIB_REC floats per X-ray
std::vector<float> gSites;               // dep mode: 6 floats per interaction site
long gSitesN = 0; double gEdepTotal = 0.0;

// bar pattern: groups of 3 tungsten bars (line pairs per mm, bar width = 1/(2f))
const std::vector<double> kLpmm = {0.625, 1.0, 1.25, 1.667, 2.0, 2.5};
const double barGap = 0.8 * mm, barLength = 4.0 * mm, barThick = 0.1 * mm;

// ------------------------------------------------------------------ geometry
class Detector : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override {
    auto nist = G4NistManager::Instance();
    auto air = nist->FindOrBuildMaterial("G4_AIR");
    auto world = new G4LogicalVolume(new G4Box("World", 30 * mm, 20 * mm, 30 * mm), air, "World");
    auto worldPV = new G4PVPlacement(nullptr, {}, world, "World", nullptr, false, 0, true);

    // tungsten bar pattern 1 mm in front of the detector (only used in "bars" mode)
    if (cfg.mode == "bars") {
      auto W = nist->FindOrBuildMaterial("G4_W");
      double x = -halfX + 1.0 * mm;
      int copy = 0;
      for (double f : kLpmm) {
        double w = 1.0 / (2.0 * f) * mm;
        for (int b = 0; b < 3; ++b) {
          auto bar = new G4LogicalVolume(new G4Box("Bar", w / 2, barLength / 2, barThick / 2), W, "Bar");
          new G4PVPlacement(nullptr, {x + w / 2, 0, -1.0 * mm - barThick / 2}, bar, "Bar", world, false, copy++, true);
          x += 2 * w;
        }
        x += barGap;
      }
    }

    if (!IsCsI()) {
      G4Material* czt;
      if (cfg.det == Det::CdTe) {
        czt = new G4Material("CdTe", 5.85 * g / cm3, 2);
        czt->AddElement(nist->FindOrBuildElement("Cd"), 1);
        czt->AddElement(nist->FindOrBuildElement("Te"), 1);
      } else {
        czt = new G4Material("Cd0.9Zn0.1Te", 5.78 * g / cm3, 3);
        czt->AddElement(nist->FindOrBuildElement("Cd"), 9);
        czt->AddElement(nist->FindOrBuildElement("Zn"), 1);
        czt->AddElement(nist->FindOrBuildElement("Te"), 10);
      }
      auto lv = new G4LogicalVolume(new G4Box("CZT", halfX, halfY, tCZT / 2), czt, "CZT");
      if (cfg.mode == "dep") lv->SetUserLimits(new G4UserLimits(1.0 * um));   // fine sampling of electron tracks
      new G4PVPlacement(nullptr, {0, 0, tCZT / 2}, lv, "CZT", world, false, 0, true);
      return worldPV;
    }

    // --- optical materials (photon energies 2.0 - 3.4 eV)
    std::vector<double> E = {2.00 * eV, 2.10 * eV, 2.20 * eV, 2.25 * eV, 2.30 * eV, 2.45 * eV, 2.70 * eV, 3.00 * eV, 3.40 * eV};
    auto csi = new G4Material("CsI_Tl", 4.51 * g / cm3, 2);
    csi->AddElement(nist->FindOrBuildElement("Cs"), 1);
    csi->AddElement(nist->FindOrBuildElement("I"), 1);
    auto mptC = new G4MaterialPropertiesTable();
    mptC->AddProperty("RINDEX", E, std::vector<double>(E.size(), 1.79));
    mptC->AddProperty("ABSLENGTH", E, std::vector<double>(E.size(), 40 * cm));
    mptC->AddProperty("SCINTILLATIONCOMPONENT1", E, {0.35, 0.65, 0.92, 1.00, 0.95, 0.70, 0.35, 0.12, 0.02});
    mptC->AddConstProperty("SCINTILLATIONYIELD", 54000. / MeV * cfg.yieldScale);
    mptC->AddConstProperty("RESOLUTIONSCALE", 1.0);
    mptC->AddConstProperty("SCINTILLATIONTIMECONSTANT1", 1000. * ns);
    mptC->AddConstProperty("SCINTILLATIONYIELD1", 1.0);
    csi->SetMaterialPropertiesTable(mptC);

    auto grease = new G4Material("OpticalCoupling", 1.05 * g / cm3, 4);
    grease->AddElement(nist->FindOrBuildElement("C"), 2);
    grease->AddElement(nist->FindOrBuildElement("H"), 6);
    grease->AddElement(nist->FindOrBuildElement("O"), 1);
    grease->AddElement(nist->FindOrBuildElement("Si"), 1);
    auto mptG = new G4MaterialPropertiesTable();
    mptG->AddProperty("RINDEX", E, std::vector<double>(E.size(), 1.50));
    mptG->AddProperty("ABSLENGTH", E, std::vector<double>(E.size(), 1 * m));
    grease->SetMaterialPropertiesTable(mptG);

    auto septaMat = new G4Material("TiO2_epoxy", 1.65 * g / cm3, 4);   // white reflective septa
    septaMat->AddElement(nist->FindOrBuildElement("C"), 0.50);
    septaMat->AddElement(nist->FindOrBuildElement("H"), 0.05);
    septaMat->AddElement(nist->FindOrBuildElement("O"), 0.27);
    septaMat->AddElement(nist->FindOrBuildElement("Ti"), 0.18);

    auto teflon = nist->FindOrBuildMaterial("G4_TEFLON");
    auto si = nist->FindOrBuildMaterial("G4_Si");

    // --- layers
    double z = 0;
    auto reflLV = new G4LogicalVolume(new G4Box("Reflector", halfX, halfY, tRefl / 2), teflon, "Reflector");
    auto reflPV = new G4PVPlacement(nullptr, {0, 0, z + tRefl / 2}, reflLV, "Reflector", world, false, 0, true);
    z += tRefl;

    G4VPhysicalVolume* csiPV = nullptr;      // volume that touches reflector / septa
    G4VPhysicalVolume* septaPV = nullptr;
    if (cfg.det == Det::CsIBulk) {
      auto lv = new G4LogicalVolume(new G4Box("CsI", halfX, halfY, tCsI / 2), csi, "CsI");
      csiPV = new G4PVPlacement(nullptr, {0, 0, z + tCsI / 2}, lv, "CsI", world, false, 0, true);
    } else {
      auto slab = new G4LogicalVolume(new G4Box("SeptaSlab", halfX, halfY, tCsI / 2), septaMat, "SeptaSlab");
      new G4PVPlacement(nullptr, {0, 0, z + tCsI / 2}, slab, "SeptaSlab", world, false, 0, true);
      auto row = new G4LogicalVolume(new G4Box("Row", halfX, pitch / 2, tCsI / 2), septaMat, "Row");
      new G4PVReplica("Row", row, slab, kYAxis, NY, pitch);
      auto cell = new G4LogicalVolume(new G4Box("Cell", pitch / 2, pitch / 2, tCsI / 2), septaMat, "Cell");
      septaPV = new G4PVReplica("Cell", cell, row, kXAxis, NX, pitch);
      auto lv = new G4LogicalVolume(new G4Box("CsI", (pitch - septa) / 2, (pitch - septa) / 2, tCsI / 2), csi, "CsI");
      csiPV = new G4PVPlacement(nullptr, {}, lv, "CsI", cell, false, 0, false);
    }
    z += tCsI;
    auto coupLV = new G4LogicalVolume(new G4Box("Coupling", halfX, halfY, tCoup / 2), grease, "Coupling");
    new G4PVPlacement(nullptr, {0, 0, z + tCoup / 2}, coupLV, "Coupling", world, false, 0, true);
    z += tCoup;
    auto pdLV = new G4LogicalVolume(new G4Box("Photodiodes", halfX, halfY, tPD / 2), si, "Photodiodes");
    new G4PVPlacement(nullptr, {0, 0, z + tPD / 2}, pdLV, "Photodiodes", world, false, 0, true);

    // --- optical surfaces
    auto mirror = [&](const char* name, double R, bool rough) {
      auto s = new G4OpticalSurface(name);
      s->SetType(dielectric_metal);
      s->SetModel(unified);
      s->SetFinish(rough ? ground : polished);
      if (rough) s->SetSigmaAlpha(0.2);
      auto m = new G4MaterialPropertiesTable();
      m->AddProperty("REFLECTIVITY", E, std::vector<double>(E.size(), R));
      s->SetMaterialPropertiesTable(m);
      return s;
    };
    new G4LogicalBorderSurface("TopReflector", csiPV, reflPV, mirror("Teflon", 0.95, true));
    if (septaPV) new G4LogicalBorderSurface("Septa", csiPV, septaPV, mirror("TiO2Septa", 0.95, true));
    auto det = new G4OpticalSurface("PhotodiodeSurface");
    det->SetType(dielectric_metal);
    det->SetModel(unified);
    det->SetFinish(polished);
    auto mD = new G4MaterialPropertiesTable();
    mD->AddProperty("REFLECTIVITY", E, std::vector<double>(E.size(), 0.0));
    mD->AddProperty("EFFICIENCY", E, std::vector<double>(E.size(), 0.8));
    det->SetMaterialPropertiesTable(mD);
    new G4LogicalSkinSurface("Photodiodes", pdLV, det);
    return worldPV;
  }
};

// ------------------------------------------------------------------ physics
class Physics : public G4VModularPhysicsList {
 public:
  Physics() {
    RegisterPhysics(new G4EmLivermorePhysics());
    if (IsCsI()) {
      RegisterPhysics(new G4OpticalPhysics());
      auto op = G4OpticalParameters::Instance();
      op->SetProcessActivation("Cerenkov", false);
      op->SetProcessActivation("OpWLS", false);
      op->SetProcessActivation("OpWLS2", false);
      op->SetProcessActivation("OpMieHG", false);
      op->SetScintTrackSecondariesFirst(true);
      op->SetScintTrackInfo(false);
    }
    if (cfg.mode == "dep") RegisterPhysics(new G4StepLimiterPhysics());
    G4EmParameters::Instance()->SetFluo(true);      // K-fluorescence (escape and re-absorption)
    G4EmParameters::Instance()->SetAuger(false);
    SetDefaultCutValue(5 * um);
    SetVerboseLevel(0);
  }
};

// ------------------------------------------------------------------ per-thread event data
struct EventData {
  std::map<int, double> sig;   // pixel -> detected optical photons (CsI) or collected charge in keV (CZT)
  std::vector<G4ThreeVector> depPos; std::vector<double> depE;   // dep mode: every energy deposit
  double beamX = 0, beamY = 0;  // beam position relative to the centre of pixel (IX0, IY0)
};
G4ThreadLocal EventData* tEvent = nullptr;

class Beam : public G4VUserPrimaryGeneratorAction {
 public:
  Beam() : gun_(1) {
    gun_.SetParticleDefinition(G4Gamma::GammaDefinition());
    gun_.SetParticleEnergy(cfg.keV * keV);
    gun_.SetParticleMomentumDirection({0, 0, 1});
  }
  void GeneratePrimaries(G4Event* ev) override {
    double x, y;
    if (cfg.mode == "dep") {
      x = 0; y = 0;
    } else if (cfg.mode == "psf" || cfg.mode == "lib") {
      x = PixCenterX(IX0) + (G4UniformRand() - 0.5) * pitch;
      y = PixCenterY(IY0) + (G4UniformRand() - 0.5) * pitch;
    } else {
      x = (G4UniformRand() - 0.5) * 2 * halfX;
      y = (G4UniformRand() - 0.5) * 2 * halfY;
    }
    tEvent->beamX = x - PixCenterX(IX0);
    tEvent->beamY = y - PixCenterY(IY0);
    gun_.SetParticlePosition({x, y, -10 * mm});
    gun_.GeneratePrimaryVertex(ev);
  }
 private:
  G4ParticleGun gun_;
};

class EventAction : public G4UserEventAction {
 public:
  // group the deposits of one X-ray into interaction sites: deposits closer than LINK are connected
  // (one electron track); a re-absorbed fluorescence or Compton-scattered X-ray starts a new site
  void Sites(int eventID) {
    const double LINK = 10.0 * um;
    auto& P = tEvent->depPos; auto& E = tEvent->depE;
    int n = int(P.size());
    std::vector<int> lab(n, -1);
    int nl = 0;
    for (int i = 0; i < n; ++i) {
      if (lab[i] >= 0) continue;
      std::vector<int> stack = {i}; lab[i] = nl;
      while (!stack.empty()) {
        int a = stack.back(); stack.pop_back();
        for (int b = 0; b < n; ++b)
          if (lab[b] < 0 && (P[a] - P[b]).mag() < LINK) { lab[b] = nl; stack.push_back(b); }
      }
      ++nl;
    }
    std::vector<float> rec;
    double etot = 0;
    for (int c = 0; c < nl; ++c) {
      double e = 0; G4ThreeVector m;
      for (int i = 0; i < n; ++i) if (lab[i] == c) { e += E[i]; m += E[i] * P[i]; }
      if (e <= 0) continue;
      m /= e;
      std::vector<std::pair<double, double>> rd;       // (distance from the centroid, energy)
      for (int i = 0; i < n; ++i) if (lab[i] == c) rd.push_back({(P[i] - m).mag(), E[i]});
      std::sort(rd.begin(), rd.end());
      double acc = 0, r95 = 0;
      for (auto& [r, w] : rd) { acc += w; r95 = r; if (acc >= 0.95 * e) break; }
      float f[6] = {float(eventID), float(m.x() / mm), float(m.y() / mm), float(std::max(0.0, tCZT - m.z()) / mm),
                    float(e / keV), float(r95 / um)};
      rec.insert(rec.end(), f, f + 6);
      etot += e;
    }
    G4AutoLock lock(&accMutex);
    ++gEvents;
    if (etot > 0) ++gEventsWithSignal;
    gEdepTotal += etot / keV;
    gSitesN += long(rec.size() / 6);
    gSites.insert(gSites.end(), rec.begin(), rec.end());
  }

  void BeginOfEventAction(const G4Event*) override { tEvent->sig.clear(); tEvent->depPos.clear(); tEvent->depE.clear(); }
  void EndOfEventAction(const G4Event* ev) override {
    if (cfg.mode == "dep") { Sites(ev->GetEventID()); return; }
    if (cfg.mode == "lib") {             // raw response, no noise / threshold
      std::vector<float> rec(LIB_REC, 0.f);
      rec[0] = float(tEvent->beamX / mm);
      rec[1] = float(tEvent->beamY / mm);
      double total = 0, inside = 0;
      for (auto& [p, s] : tEvent->sig) {
        int dx = p % NX - IX0, dy = p / NX - IY0;
        total += s;
        if (std::abs(dx) <= LIB_R && std::abs(dy) <= LIB_R) {
          rec[2 + (dy + LIB_R) * (2 * LIB_R + 1) + dx + LIB_R] += float(s);
          inside += s;
        }
      }
      rec[LIB_REC - 1] = float(total - inside);
      G4AutoLock lock(&accMutex);
      ++gEvents;
      if (total > 0) ++gEventsWithSignal;
      gSignalTotal += total;
      gLib.insert(gLib.end(), rec.begin(), rec.end());
      return;
    }
    std::map<int, double> out;           // signal that ends up in the image
    if (IsCsI()) {
      out = tEvent->sig;                 // integrating: number of detected optical photons
    } else {
      for (auto& [p, e] : tEvent->sig) { // counting: 1 if the charge is above threshold
        double q = e + G4RandGauss::shoot(0., cztNoise);
        if (q > cztThreshold) out[p] = 1.0;
      }
    }
    G4AutoLock lock(&accMutex);
    ++gEvents;
    if (!out.empty()) ++gEventsWithSignal;
    if (out.size() > 1) ++gMultiPixel;
    if (cfg.mode == "bars") {
      for (auto& [p, s] : out) gImage[p] += s;
      return;
    }
    std::vector<double> col(NX, 0.0);
    for (auto& [p, s] : out) {
      int ix = p % NX, iy = p / NX;
      col[ix] += s;
      gSignalTotal += s;
      if (ix == IX0 && iy == IY0) gSignalCentral += s;
      int dx = ix - IX0, dy = iy - IY0;
      if (std::abs(dx) <= PSF_R && std::abs(dy) <= PSF_R) gPsf[(dy + PSF_R) * (2 * PSF_R + 1) + dx + PSF_R] += s;
    }
    for (int dx = -LSF_COLS; dx <= LSF_COLS; ++dx) {     // presampled LSF: column centre - beam position
      double u = dx * pitch - tEvent->beamX;
      int b = int(std::floor((u + (LSF_COLS + 1) * pitch) / LSF_BIN));
      if (b >= 0 && b < LSF_NB) { gLsfSum[b] += col[IX0 + dx]; gLsfN[b] += 1; }
    }
  }
};

class Stepping : public G4UserSteppingAction {
 public:
  void UserSteppingAction(const G4Step* step) override {
    auto track = step->GetTrack();
    if (IsCsI()) {
      if (track->GetDefinition() != G4OpticalPhoton::Definition()) return;
      auto post = step->GetPostStepPoint();
      if (post->GetStepStatus() != fGeomBoundary) return;
      if (!boundary_) {
        auto pl = G4OpticalPhoton::Definition()->GetProcessManager()->GetProcessList();
        for (size_t i = 0; i < pl->size(); ++i)
          if ((*pl)[i]->GetProcessName() == "OpBoundary") boundary_ = static_cast<G4OpBoundaryProcess*>((*pl)[i]);
      }
      if (boundary_ && boundary_->GetStatus() == Detection) {
        int ix = PixX(post->GetPosition().x()), iy = PixY(post->GetPosition().y());
        if (Inside(ix, iy)) tEvent->sig[iy * NX + ix] += 1.0;
      }
      return;
    }
    double edep = step->GetTotalEnergyDeposit();
    if (edep <= 0) return;
    if (step->GetPreStepPoint()->GetTouchable()->GetVolume()->GetName() != "CZT") return;
    // electrons lose energy along the step (use its middle); a photon deposits its local (binding) energy
    // where it interacts - the end of the step
    G4ThreeVector p = track->GetDefinition()->GetPDGCharge() != 0
        ? 0.5 * (step->GetPreStepPoint()->GetPosition() + step->GetPostStepPoint()->GetPosition())
        : step->GetPostStepPoint()->GetPosition();
    if (cfg.mode == "dep") { tEvent->depPos.push_back(p); tEvent->depE.push_back(edep); return; }
    double d_cm = std::max(0.0, (tCZT - p.z()) / cm);                 // electron drift length to the anodes
    double sigma = std::sqrt(2.0 * kT_q * d_cm / fieldVcm) * cm;      // thermal diffusion
    sigma = std::max(sigma, 0.5 * um);
    int ix = PixX(p.x()), iy = PixY(p.y());
    for (int jx = ix - 1; jx <= ix + 1; ++jx)
      for (int jy = iy - 1; jy <= iy + 1; ++jy) {
        if (!Inside(jx, jy)) continue;
        double x0 = -halfX + jx * pitch, y0 = -halfY + jy * pitch;
        double fx = 0.5 * (std::erf((x0 + pitch - p.x()) / (std::sqrt(2.0) * sigma)) - std::erf((x0 - p.x()) / (std::sqrt(2.0) * sigma)));
        double fy = 0.5 * (std::erf((y0 + pitch - p.y()) / (std::sqrt(2.0) * sigma)) - std::erf((y0 - p.y()) / (std::sqrt(2.0) * sigma)));
        double f = fx * fy;
        if (f > 1e-6) tEvent->sig[jy * NX + jx] += f * edep / keV;
      }
  }
 private:
  G4OpBoundaryProcess* boundary_ = nullptr;
};

class Actions : public G4VUserActionInitialization {
 public:
  void Build() const override {
    if (!tEvent) tEvent = new EventData();
    SetUserAction(new Beam());
    SetUserAction(new EventAction());
    SetUserAction(new Stepping());
  }
  void BuildForMaster() const override {}
};

void WriteOutputs() {
  std::ofstream s(cfg.out + "_summary.txt");
  const char* names[] = {"csi_septa", "csi_bulk", "czt", "cdte"};
  s << "detector " << names[int(cfg.det)] << "\nmode " << cfg.mode << "\nenergy_keV " << cfg.keV
    << "\nyield_scale " << cfg.yieldScale << "\nevents " << gEvents << "\nevents_with_signal " << gEventsWithSignal
    << "\nevents_multi_pixel " << gMultiPixel << "\npitch_mm " << pitch / mm << "\n";
  if (cfg.mode == "dep") {
    s << "thickness_mm " << cfg.semiMM << "\nsites " << gSitesN << "\nmean_edep_keV_per_xray "
      << gEdepTotal / std::max(1L, gEvents) << "\nsite_record_floats 6 (event, x_mm, y_mm, drift_mm, keV, r95_um)\n";
    std::ofstream f(cfg.out + "_sites.f32", std::ios::binary);
    f.write(reinterpret_cast<const char*>(gSites.data()), std::streamsize(gSites.size() * sizeof(float)));
  } else if (cfg.mode == "lib") {
    s << "mean_raw_signal_per_xray " << gSignalTotal / std::max(1L, gEvents) << "\nlib_record_floats " << LIB_REC
      << "\nlib_window " << 2 * LIB_R + 1 << "\nsignal_unit " << (IsCsI() ? "optical_photons" : "keV") << "\n";
    std::ofstream f(cfg.out + "_lib.f32", std::ios::binary);
    f.write(reinterpret_cast<const char*>(gLib.data()), std::streamsize(gLib.size() * sizeof(float)));
  } else if (cfg.mode == "psf") {
    s << "mean_signal_per_xray " << gSignalTotal / std::max(1L, gEvents)
      << "\nfraction_in_hit_pixel " << gSignalCentral / std::max(1e-9, gSignalTotal) << "\n";
    std::ofstream l(cfg.out + "_lsf.csv");
    l << "u_mm,mean_signal,n\n";
    for (int b = 0; b < LSF_NB; ++b)
      if (gLsfN[b] > 0) l << (b + 0.5) * LSF_BIN / mm - (LSF_COLS + 1) * pitch / mm << ',' << gLsfSum[b] / gLsfN[b] << ',' << gLsfN[b] << '\n';
    std::ofstream q(cfg.out + "_psf2d.csv");
    q << "dx,dy,signal\n";
    for (int dy = -PSF_R; dy <= PSF_R; ++dy)
      for (int dx = -PSF_R; dx <= PSF_R; ++dx)
        q << dx << ',' << dy << ',' << gPsf[(dy + PSF_R) * (2 * PSF_R + 1) + dx + PSF_R] << '\n';
  } else {
    std::ofstream im(cfg.out + "_image.csv");
    im << "ix,iy,signal\n";
    for (int i = 0; i < NX * NY; ++i) im << i % NX << ',' << i / NX << ',' << gImage[i] << '\n';
    s << "xrays_per_pixel " << cfg.n << "\n";
  }
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 5) {
    std::cerr << "Usage: dvi_sim <csi_septa|csi_bulk|czt|cdte> <psf|bars|lib|dep> <N> <out_prefix> [threads=8] [seed=1] [keV=60] [yield_scale=0.05]\n";
    return 1;
  }
  std::string d = argv[1];
  cfg.det = d == "czt" ? Det::CZT : d == "cdte" ? Det::CdTe : d == "csi_bulk" ? Det::CsIBulk : Det::CsISepta;
  if (const char* t = std::getenv("DVI_SEMI_MM")) cfg.semiMM = std::stod(t);
  cfg.mode = argv[2];
  if (cfg.mode == "dep" && IsCsI()) { std::cerr << "dep mode is for czt / cdte only\n"; return 1; }
  cfg.n = std::stol(argv[3]);
  cfg.out = argv[4];
  if (argc > 5) cfg.threads = std::stoi(argv[5]);
  if (argc > 6) cfg.seed = std::stol(argv[6]);
  if (argc > 7) cfg.keV = std::stod(argv[7]);
  if (argc > 8) cfg.yieldScale = std::stod(argv[8]);
  gLsfSum.assign(LSF_NB, 0.0);
  gLsfN.assign(LSF_NB, 0.0);

  G4Random::setTheSeed(cfg.seed);
  auto rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Default);
  rm->SetNumberOfThreads(cfg.threads);
  rm->SetUserInitialization(new Detector());
  rm->SetUserInitialization(new Physics());
  rm->SetUserInitialization(new Actions());
  rm->Initialize();
  long events = cfg.mode == "bars" ? cfg.n * NX * NY : cfg.n;
  std::cout << "dvi_sim: " << d << " " << cfg.mode << " " << events << " X-rays at " << cfg.keV << " keV\n";
  rm->BeamOn(int(events));
  WriteOutputs();
  std::cout << "dvi_sim: wrote " << cfg.out << "_*\n";
  delete rm;
  return 0;
}
