/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

// OW11 (OW200127_11) -- G4CMP-TFR (BogoliubovQP physics) version
//
// Port of G4CMP/examples/RISQTutorial/src/RISQTutorialDetectorConstruction_OW11.cc
// with the same adaptation that QuasiparticleDetectorConstruction.cc (the
// lQPD_Nb version) went through.  Build it with
//   cmake -DQUASIPARTICLE_GEOMETRY=OW11 ...
// (all QuasiparticleDetectorConstruction*.cc files implement the same class,
// so only one of them is ever compiled).
//
// ============================== WHAT CHANGED ================================
// The geometry (the three STL parts of the OW200127 device and their position
// on the chip) is the same as in the G4CMP version. What changed is the
// PHYSICS MODEL of the metal films: instead of absorbing Kaplan "electrodes"
// (G4CMPPhononElectrode, AttachPhononSensor_Al/_Nb, AlSurfProp/NbSurfProp
// applied Si->metal only) every metal volume is a real superconducting film:
//   * every film volume has its own G4LatticePhysical (gap, Teff, Dn, QP
//     trapping time, polycrystalline scattering length) from
//     QuasiparticleDetectorParameters.hh and CrystalMaps/{Al,Nb};
//   * phonons are TRANSMITTED into the film by the TFR boundary process (or
//     absorbed/reflected according to the surface pAbsProb/pReflProb), break
//     Cooper pairs and the BogoliubovQPs diffuse in the film;
//   * there is one G4CMPSurfaceProperty per interface AND per direction
//     (Si->Al and Al->Si, Al->vacuum, Al->Nb ...), because
//     G4CMPLogicalBorderSurface is directional; touching films get border
//     surfaces in both directions.
//
// Metals: the sensor ("sensorphysicalshunt", where the hits are registered)
// is Al; the KID feedline and the other KIDs are Nb. /g4cmp/Al does not apply
// to this device (the G4CMP version ignored it too).
//
// Macro variables (QuasiparticleConfigManager, set with /g4cmp/... BEFORE
// /run/initialize):
//   numsensors              chip half-width = 1.1 cm / sqrt(numsensors)
//   pAbsProbSideWallSi      phonon absorption prob. on the Si side walls
//   pAbsProbPolishedWallSi  phonon absorption prob. on the polished Si faces
// /g4cmp/filmThicknessAl|Nb do NOT change this geometry: the film thickness is
// the one of the STL files (30 nm).
//
// The STL files are read from  <stlDir>/OW200127_11/OW200127_*.STL  where
// stlDir is $G4CMP_STL_DIR if set, else "../.." (the examples folder when the
// program runs from examples/quasiparticle/G4Macros).

#include "QuasiparticleDetectorConstruction.hh"
#include "QuasiparticleDetectorParameters.hh"
#include "QuasiparticleConfigManager.hh"
#include "QuasiparticleSensitivity.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4GeometryManager.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticeManager.hh"
#include "G4LatticePhysical.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4RunManager.hh"
#include "G4SDManager.hh"
#include "G4ScaledSolid.hh"
#include "G4SolidStore.hh"
#include "G4SystemOfUnits.hh"
#include "G4UserLimits.hh"
#include "G4VisAttributes.hh"
#include "CADMesh.hh"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

using namespace QuasiparticleDetectorParameters;


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

// Same member list/ordering as the resonator geometry (QuasiparticleDetector
// Construction_og.cc) because all the files implement the same class.
QuasiparticleDetectorConstruction::QuasiparticleDetectorConstruction()
  : fLiquidHelium(0), fSilicon(0), fAluminum(0), fTungsten(0), fCopper(0),
    fNiobium(0), fGermanium(0), fWorldPhys(0), topSurfProp(0), topSurfProp2(0),
    vacSurfProp(0), wallSurfProp(0), copTopSurfProp(0), copTopSurfProp2(0),
    alNbSurfProp(0), fConstructed(false), fVacVacInterface(0),
    fAlVacInterface(0), fAlAlInterface(0), fSiAlInterface(0), fSiCuInterface(0),
    fSiVacInterface(0), fCuVacInterface(0),
    fAir(0), fVacuum(0), fSiNbInterface(0), fNbVacInterface(0), fNbNbInterface(0),
    fAlNbInterface(0), fSiSideWallInterface(0), fSiPolishedWallInterface(0),
    fAlSiInterface(0), fNbSiInterface(0), fVacAlInterface(0),
    fVacNbInterface(0), fNbAlInterface(0), fSideWallSiInterface(0),
    fWorldSiInterface(0), fSuperconductorSensitivity(0) {;}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

// Only the surface properties that SetupGeometry() creates are deleted here
// (the sensitive detector is owned by the G4SDManager)
QuasiparticleDetectorConstruction::~QuasiparticleDetectorConstruction() {
  delete fSiAlInterface;
  delete fSiNbInterface;
  delete fAlVacInterface;
  delete fNbVacInterface;
  delete fAlAlInterface;
  delete fNbNbInterface;
  delete fAlNbInterface;
  delete fSiSideWallInterface;
  delete fSiPolishedWallInterface;
  delete fAlSiInterface;
  delete fNbSiInterface;
  delete fVacAlInterface;
  delete fVacNbInterface;
  delete fNbAlInterface;
  delete fSideWallSiInterface;
  delete fWorldSiInterface;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

G4VPhysicalVolume* QuasiparticleDetectorConstruction::Construct()
{
  if (fConstructed) {
    if (!G4RunManager::IfGeometryHasBeenDestroyed()) {
      // Run manager hasn't cleaned volume stores. This code shouldn't execute
      G4GeometryManager::GetInstance()->OpenGeometry();
      G4PhysicalVolumeStore::GetInstance()->Clean();
      G4LogicalVolumeStore::GetInstance()->Clean();
      G4SolidStore::GetInstance()->Clean();
    }
    // Have to completely remove all lattices to avoid warning on reconstruction
    G4LatticeManager::GetLatticeManager()->Reset();
    // Clear all LogicalSurfaces
    // NOTE: No need to redefine the G4CMPSurfaceProperties
    G4CMPLogicalBorderSurface::CleanSurfaceTable();
  }

  DefineMaterials();
  SetupGeometry();
  fConstructed = true;

  return fWorldPhys;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void QuasiparticleDetectorConstruction::DefineMaterials()
{
  G4NistManager* nistManager = G4NistManager::Instance();

  fAir = nistManager->FindOrBuildMaterial("G4_AIR");

  // TFR: look the vacuum up first so that re-constructing the geometry does
  // not try to create a second material called "VACUUM"
  fVacuum = G4Material::GetMaterial("VACUUM", false);
  if (!fVacuum) {
    fVacuum = new G4Material("VACUUM",
          1.,
		1.008*CLHEP::g/CLHEP::mole,
		1.0e-25*CLHEP::g/CLHEP::cm3,
		kStateGas,
		0.01*CLHEP::kelvin,
	    3.0e-18*pascal);
  }
  fSilicon = nistManager->FindOrBuildMaterial("G4_Si");
  fAluminum = nistManager->FindOrBuildMaterial("G4_Al");
  fTungsten = nistManager->FindOrBuildMaterial("G4_W");
  fNiobium = nistManager->FindOrBuildMaterial("G4_Nb");
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void QuasiparticleDetectorConstruction::SetupGeometry()
{
  //
  // TFR: read the macro variables (QuasiparticleConfigManager) ----------------
  //

  // numsensors: the G4CMP version divided by sqrt(0) when the macro did not
  // set it (default -1 was mapped to 0). Fall back to 1 sensor instead.
  G4double numsensors = QuasiparticleConfigManager::Getnumsensors();
  if (numsensors <= 0.) {
    G4cout << "QuasiparticleDetectorConstruction (OW11): /g4cmp/numsensors "
           << "not set (or <= 0); using numsensors = 1" << G4endl;
    numsensors = 1.;
  }

  // Wall losses (the G4CMP version took -1 = unset as 0)
  G4double pAbsProbSideWallSi = 0;//.01
  if (QuasiparticleConfigManager::GetpAbsProbSideWallSi() != -1.0) pAbsProbSideWallSi = QuasiparticleConfigManager::GetpAbsProbSideWallSi();
  G4double pAbsProbPolishedWallSi = 0; //.0025
  if (QuasiparticleConfigManager::GetpAbsProbPolishedWallSi() != -1.0) pAbsProbPolishedWallSi = QuasiparticleConfigManager::GetpAbsProbPolishedWallSi();

  G4cout << "SR--OW11 (TFR): sensor = Al, KID feedline/other KIDs = Nb"
         << " (thickness from the STL files)"
         << ", numsensors = " << numsensors
         << ", pAbsProbSideWallSi = " << pAbsProbSideWallSi
         << ", pAbsProbPolishedWallSi = " << pAbsProbPolishedWallSi << G4endl;
  if (QuasiparticleConfigManager::GetfilmThicknessAl() > 0. ||
      QuasiparticleConfigManager::GetfilmThicknessNb() > 0.) {
    G4cout << "SR--OW11 (TFR): /g4cmp/filmThicknessAl|Nb are ignored by this "
           << "geometry (the film thickness is set by the STL files)" << G4endl;
  }

  //
  // TFR: surface properties for every interface ------------------------------
  // (created once; NOTE: like in the G4CMP version the wall-loss values are
  // therefore latched the first time the geometry is built)
  //
  // Each G4CMPSurfaceProperty is (name, qAbs, qRefl, eMinK, hMinK,
  //   pAbs, pRefl, pSpec, pMinK, qpAbs, qpRefl)
  // A phonon that is neither absorbed (pAbs) nor reflected (pRefl) at the
  // boundary is TRANSMITTED; likewise for BogoliubovQPs with qpAbs/qpRefl
  // (a QP below the gap of the next superconductor is always reflected).
  //
  if (!fConstructed) {
    const G4double GHz = 1e9 * hertz;

    // Reflection coefficients used by the TFR resonator example for all of its
    // interfaces ...
    const std::vector<G4double> anhCoeffs = {0, 0, 0, 0, 0, 1.51e-14};
    const std::vector<G4double> diffCoeffs = {};
    const std::vector<G4double> specCoeffs = {};
    // ... and the (all-diffuse) coefficients that the G4CMP OW11 version used
    // for the bare silicon walls
    const std::vector<G4double> wallAnhCoeffs = {0, 0, 0, 0, 0, 0};
    const std::vector<G4double> wallDiffCoeffs = {1, 0, 0, 0, 0, 0};
    const std::vector<G4double> wallSpecCoeffs = {0, 0, 0, 0, 0, 0};

    const G4double anhCutoff = 520., reflCutoff = 350.;   // Units external

    // Helper so that each interface below is a single, readable line
    auto makeInterface = [&](const G4String& name, G4double pAbs, G4double pRefl,
                             G4double qpAbs, G4double qpRefl, G4bool siWall) {
      auto* surf = new G4CMPSurfaceProperty(name, 0.0, 1.0, 0.0, 0.0,
                                            pAbs, pRefl, 0.0, 0.0,
                                            qpAbs, qpRefl);
      surf->AddScatteringProperties(anhCutoff, reflCutoff,
                                    siWall ? wallAnhCoeffs : anhCoeffs,
                                    siWall ? wallDiffCoeffs : diffCoeffs,
                                    siWall ? wallSpecCoeffs : specCoeffs,
                                    GHz, GHz, GHz);
      return surf;
    };

    // Every interface below exists once per DIRECTION: fXYInterface is applied
    // to a track going from X into Y (G4CMPLogicalBorderSurface is directional).
    //
    // Silicon <-> film: replaces AlSurfProp/NbSurfProp (+ Kaplan electrode).
    // Phonon transmission is (1 - pAbs)(1 - pRefl) (see
    // QuasiparticleDetectorParameters.hh). QPs live only in the film, so a QP
    // always reflects off the silicon (qpRefl = 1 on film -> Si).
    fSiAlInterface = makeInterface("SiAlSurf", dp_lQPD_pAbsProbSiToFilm,
                                   dp_lQPD_pReflProbSiToFilm, 0.0, 1.0, false);
    fSiNbInterface = makeInterface("SiNbSurf", dp_lQPD_pAbsProbSiToFilm,
                                   dp_lQPD_pReflProbSiToFilm, 0.0, 1.0, false);
    fAlSiInterface = makeInterface("AlSiSurf", dp_lQPD_pAbsProbFilmToSi,
                                   dp_lQPD_pReflProbFilmToSi, 0.0, 1.0, false);
    fNbSiInterface = makeInterface("NbSiSurf", dp_lQPD_pAbsProbFilmToSi,
                                   dp_lQPD_pReflProbFilmToSi, 0.0, 1.0, false);

    // Film <-> vacuum (top surface and side walls of the film): all reflection.
    fAlVacInterface = makeInterface("AlVacSurf", 0.0, 1.0, 0.0, 1.0, false);
    fNbVacInterface = makeInterface("NbVacSurf", 0.0, 1.0, 0.0, 1.0, false);
    fVacAlInterface = makeInterface("VacAlSurf", 0.0, 1.0, 0.0, 1.0, false);
    fVacNbInterface = makeInterface("VacNbSurf", 0.0, 1.0, 0.0, 1.0, false);

    // Film <-> film (touching volumes): everything transmits (a QP is only
    // blocked from Al -> Nb below the Nb gap, which the QP process handles).
    // Al/Al and Nb/Nb have the same material on both sides, so they have one
    // surface each; Al -> Nb and Nb -> Al are separate.
    fAlAlInterface = makeInterface("AlAlSurf", 0.0, 0.0, 0.0, 0.0, false);
    fNbNbInterface = makeInterface("NbNbSurf", 0.0, 0.0, 0.0, 0.0, false);
    fAlNbInterface = makeInterface("AlNbSurf", 0.0, 0.0, 0.0, 0.0, false);
    fNbAlInterface = makeInterface("NbAlSurf", 0.0, 0.0, 0.0, 0.0, false);

    // Bare silicon: replaces sidewallSurfProp/polishedwallSurfProp.
    // Si -> wall: the absorption probabilities come from the macro; everything
    // that is not absorbed is reflected (diffusely, like in the G4CMP version).
    // wall -> Si is never used (no particle propagates in the air/vacuum), so
    // it simply reflects.
    fSiSideWallInterface = makeInterface("SideWallSurf", pAbsProbSideWallSi,
                                         1.0, 0.0, 1.0, true);
    fSiPolishedWallInterface = makeInterface("polishedWallSurf",
                                             pAbsProbPolishedWallSi, 1.0,
                                             0.0, 1.0, true);
    fSideWallSiInterface = makeInterface("SideWallSiSurf", 0.0, 1.0, 0.0, 1.0,
                                         true);
    fWorldSiInterface = makeInterface("WorldSiSurf", 0.0, 1.0, 0.0, 1.0, true);
  }

  //
  // World
  //
  G4VSolid* worldSolid = new G4Box("World",8.*cm,8.*cm,8.*cm); // half (-16,16)
  G4LogicalVolume* worldLogical =
    new G4LogicalVolume(worldSolid,fVacuum,"World");
  worldLogical->SetUserLimits(new G4UserLimits(10*mm, DBL_MAX, DBL_MAX, 0, 0));
  fWorldPhys = new G4PVPlacement(0,G4ThreeVector(),worldLogical,"World",0,
                                 false,0); // physical placement

  //
  // Silicon crystal - this is the volume in which we will propagate phonons
  //
  const G4double siHalfX = 1.1*cm / std::sqrt(numsensors);
  const G4double siHalfY = 1.1*cm / std::sqrt(numsensors);
  const G4double siHalfZ = 0.05*mm;
  G4VSolid* fSiliconSolid = new G4Box("fSiliconSolid", siHalfX, siHalfY, siHalfZ);
  G4LogicalVolume* fSiliconLogical = new G4LogicalVolume(fSiliconSolid,fSilicon,"fSiliconLogical");
  G4VPhysicalVolume* SiPhys = new G4PVPlacement(0,G4ThreeVector(),fSiliconLogical,"fSiliconPhysical", worldLogical,false,0);
  // placing physical volume at center of world logical

  //
  //Silicon lattice information
  //

  // G4LatticeManager gives physics processes access to lattices by volume
  G4LatticeManager* LM = G4LatticeManager::GetLatticeManager();
  G4LatticeLogical* SiLogical = LM->LoadLattice(fSilicon, "Si");

  // G4LatticePhysical assigns G4LatticeLogical a physical orientation
  G4LatticePhysical* SiPhysical = new G4LatticePhysical(SiLogical);
  SiPhysical->SetMillerOrientation(1,0,0); // how crystal is oriented, also 4 coord orient. (online calculator)
  LM->RegisterLattice(SiPhys, SiPhysical); // connects physical lattice to volume

  // NOTE:  Above registration can also be done in single step:
  // G4LatticlePhysical* SiPhysical = LM->LoadLattice(SiPhys, "Si");

  //
  // TFR: logical lattices of the two superconductors. The "Al" and "Nb"
  // directories of CrystalMaps hold the sc_tau0_qp / sc_tau0_ph values (the
  // numbers that were the Kaplan "phononLifetime" in the G4CMP version).
  //
  G4LatticeLogical* AlLogical = LM->LoadLattice(fAluminum, "Al");
  G4LatticeLogical* NbLogical = LM->LoadLattice(fNiobium, "Nb");

  //
  // Air boxes touching the 4 side faces of the Si crystal (+X, -X, +Y, -Y)
  //
  const G4double airSideThickness = 0.5*cm; // Distance the air extends away from the chip

  // X boxes cover the +X and -X faces of the Si crystal
  G4VSolid* airSideSolidX = new G4Box("airSideSolidX", airSideThickness/2, siHalfY, siHalfZ);
  G4LogicalVolume* airSideLogicalX = new G4LogicalVolume(airSideSolidX, fAir, "airSideLogicalX");
  G4VPhysicalVolume* airSideRightXPhys = new G4PVPlacement(0, G4ThreeVector(siHalfX + airSideThickness/2, 0, 0), airSideLogicalX, "airSideRightX", worldLogical, false, 0);
  G4VPhysicalVolume* airSideLeftXPhys = new G4PVPlacement(0, G4ThreeVector(-siHalfX - airSideThickness/2, 0, 0), airSideLogicalX, "airSideLeftX", worldLogical, false, 0);

  // Y boxes cover the +Y and -Y faces of the Si crystal
  G4VSolid* airSideSolidY = new G4Box("airSideSolidY", siHalfX, airSideThickness/2, siHalfZ);
  G4LogicalVolume* airSideLogicalY = new G4LogicalVolume(airSideSolidY, fAir, "airSideLogicalY");
  G4VPhysicalVolume* airSideRightYPhys = new G4PVPlacement(0, G4ThreeVector(0, siHalfY + airSideThickness/2, 0), airSideLogicalY, "airSideRightY", worldLogical, false, 0);
  G4VPhysicalVolume* airSideLeftYPhys = new G4PVPlacement(0, G4ThreeVector(0, -siHalfY - airSideThickness/2, 0), airSideLogicalY, "airSideLeftY", worldLogical, false, 0);

  //
  // TFR: bookkeeping for the superconducting films ----------------------------
  //
  // Every film volume is registered with RegisterFilm() right after it is
  // placed. RegisterFilm()
  //   1. gives the volume its own G4LatticePhysical with the superconducting
  //      parameters of its metal,
  //   2. creates the two-way Si <-> film and film <-> world border surfaces,
  //   3. remembers the XY bounding box, which is used after all volumes have
  //      been placed to create the film <-> film border surfaces between
  //      volumes that touch.
  //
  struct FilmVolume {
    G4VPhysicalVolume* phys;
    G4bool isAl;			// true: aluminum, false: niobium
    G4double xmin, xmax, ymin, ymax;	// Bounding box in the world XY plane
  };
  std::vector<FilmVolume> films;

  auto RegisterFilm = [&](G4VPhysicalVolume* phys, G4bool isAl,
                          G4double xmin, G4double xmax,
                          G4double ymin, G4double ymax) {
    // 1. Superconducting lattice (one physical lattice per volume).
    //    Arguments: logical lattice, polycrystalline scattering length, Delta0,
    //    Teff, normal-state diffusion constant, QP local trapping time
    G4LatticePhysical* filmLattice = isAl ?
      new G4LatticePhysical(AlLogical, dp_polycryElScatMFP_Al, dp_scDelta0_Al,
                            dp_scTeff_Al, dp_scDn_Al, dp_scTauQPTrap_Al) :
      new G4LatticePhysical(NbLogical, dp_polycryElScatMFP_Nb, dp_scDelta0_Nb,
                            dp_scTeff_Nb, dp_scDn_Nb, dp_scTauQPTrap_Nb);
    filmLattice->SetMillerOrientation(1,0,0);
    LM->RegisterLattice(phys, filmLattice);

    // 2. Border surfaces with the silicon below and the world above/around,
    //    one per direction
    G4CMPSurfaceProperty* siToFilm = isAl ? fSiAlInterface : fSiNbInterface;
    G4CMPSurfaceProperty* filmToSi = isAl ? fAlSiInterface : fNbSiInterface;
    G4CMPSurfaceProperty* filmToVac = isAl ? fAlVacInterface : fNbVacInterface;
    G4CMPSurfaceProperty* vacToFilm = isAl ? fVacAlInterface : fVacNbInterface;
    const G4String& n = phys->GetName();
    new G4CMPLogicalBorderSurface("border_Si_" + n, SiPhys, phys, siToFilm);
    new G4CMPLogicalBorderSurface("border_" + n + "_Si", phys, SiPhys, filmToSi);
    new G4CMPLogicalBorderSurface("border_world_" + n, fWorldPhys, phys, vacToFilm);
    new G4CMPLogicalBorderSurface("border_" + n + "_world", phys, fWorldPhys, filmToVac);

    // 3. Remember the bounding box for the film <-> film surfaces
    films.push_back({phys, isAl, xmin, xmax, ymin, ymax});
  };

  // Convenience for the STL (tessellated) films: the XY bounding box comes
  // from the solid, shifted by the placement offset
  auto RegisterSolidFilm = [&](G4VPhysicalVolume* phys, G4VSolid* solid,
                               G4bool isAl, const G4ThreeVector& offset) {
    G4ThreeVector pMin, pMax;
    solid->BoundingLimits(pMin, pMax);
    RegisterFilm(phys, isAl, pMin.x() + offset.x(), pMax.x() + offset.x(),
                 pMin.y() + offset.y(), pMax.y() + offset.y());
  };

  // OW200127 - Load all STL parts first
  const char* stlEnv = std::getenv("G4CMP_STL_DIR");
  const G4String stlDir = stlEnv ? G4String(stlEnv) : G4String("../..");

  auto sensor = CADMesh::TessellatedMesh::FromSTL(stlDir + "/OW200127_11/OW200127_1.STL");
  sensor->SetScale(1e-3);
  G4VSolid* sensor_solid = sensor->GetSolid();

  auto kidFeedline = CADMesh::TessellatedMesh::FromSTL(stlDir + "/OW200127_11/OW200127_2.STL");
  kidFeedline->SetScale(1e-3 / 25.4); // corrects accidental um-to-inches (not mm) export of x and y
  // The same scale also shrinks z (0.03 -> 1.2 nm); the z of this file is the
  // film thickness in um like in the other two parts, so undo it for z: 30 nm
  G4VSolid* kidFeedline_solid = new G4ScaledSolid("kidFeedline_scaled", kidFeedline->GetSolid(), G4Scale3D(1., 1., 25.4));

  auto otherKIDs = CADMesh::TessellatedMesh::FromSTL(stlDir + "/OW200127_11/OW200127_3.STL");
  otherKIDs->SetScale(1e-3);
  G4VSolid* otherKIDs_solid = otherKIDs->GetSolid();

  // Compute overall max and min of all OW200127 parts to find the center
  std::vector<G4VSolid*> ow200127Solids = {sensor_solid, kidFeedline_solid, otherKIDs_solid};
  G4ThreeVector overallMin(DBL_MAX, DBL_MAX, DBL_MAX);
  G4ThreeVector overallMax(-DBL_MAX, -DBL_MAX, -DBL_MAX);
  for (auto* solid : ow200127Solids) {
    G4ThreeVector pMin, pMax;
    solid->BoundingLimits(pMin, pMax);
    overallMin.setX(std::min(overallMin.x(), pMin.x()));
    overallMin.setY(std::min(overallMin.y(), pMin.y()));
    overallMin.setZ(std::min(overallMin.z(), pMin.z()));
    overallMax.setX(std::max(overallMax.x(), pMax.x()));
    overallMax.setY(std::max(overallMax.y(), pMax.y()));
    overallMax.setZ(std::max(overallMax.z(), pMax.z()));
  }
  G4ThreeVector stlCenter = 0.5 * (overallMin + overallMax);

  // Compute offset to place OW200127 center at desired position
  // Target Z: bottom of OW200127 sits on top of Si surface (at z = siHalfZ)
  const G4double targetCenterX = 0.0*um;    // Desired X position of OW200127 center
  const G4double targetCenterY = 0.0*um;    // Desired Y position of OW200127 center
  const G4double targetCenterZ = siHalfZ + (overallMax.z() - overallMin.z()) / 2.0; // Bottom of OW200127 at Si surface

  G4ThreeVector targetCenter(targetCenterX, targetCenterY, targetCenterZ);
  const G4ThreeVector ow200127Offset = targetCenter - stlCenter; // Films sit exactly on the Si surface (the G4CMP version forced a 0.1 nm overlap with the Si, which makes the volume navigation ambiguous at the film bottom)

  // Create logical volumes and place physical volumes. The sensor is
  // aluminum, the KID feedline and the other KIDs are niobium; the "shunt" in
  // the sensor name is what QuasiparticleSensitivity looks for.
  G4LogicalVolume* sensorlogical = new G4LogicalVolume(sensor_solid,fAluminum,"sensorlogical");
  G4VPhysicalVolume* sensorphysical = new G4PVPlacement(0, ow200127Offset, sensorlogical, "sensorphysicalshunt", worldLogical, false, 0);
  RegisterSolidFilm(sensorphysical, sensor_solid, true, ow200127Offset);

  G4LogicalVolume* kidFeedlinelogical = new G4LogicalVolume(kidFeedline_solid,fNiobium,"kidFeedlinelogical");
  G4VPhysicalVolume* kidFeedlinephysical = new G4PVPlacement(0, ow200127Offset, kidFeedlinelogical, "kidFeedlinephysical", worldLogical, false, 0);
  RegisterSolidFilm(kidFeedlinephysical, kidFeedline_solid, false, ow200127Offset);

  G4LogicalVolume* otherKIDslogical = new G4LogicalVolume(otherKIDs_solid,fNiobium,"otherKIDslogical");
  G4VPhysicalVolume* otherKIDsphysical = new G4PVPlacement(0, ow200127Offset, otherKIDslogical, "otherKIDsphysical", worldLogical, false, 0);
  RegisterSolidFilm(otherKIDsphysical, otherKIDs_solid, false, ow200127Offset);

  // ---- End of Geometry definition ----

  //
  // detector -- Note : "sensitive detector" is attached to Silicon crystal
  // want a phonon sensitive detector, attached to Si crystal
  // TFR: QuasiparticleSensitivity writes the primary + hit files and defines
  // a hit as a phonon entering (or being absorbed on) a "shunt" volume.
  // The detector is created once (it owns the output files) and re-attached
  // to the new silicon volume if the geometry is rebuilt.
  G4SDManager* SDman = G4SDManager::GetSDMpointer();
  if (!fSuperconductorSensitivity) {
    fSuperconductorSensitivity = new QuasiparticleSensitivity("PhononElectrode");
    SDman->AddNewDetector(fSuperconductorSensitivity);
  }
  fSiliconLogical->SetSensitiveDetector(fSuperconductorSensitivity);

  //
  // TFR: film <-> film border surfaces --------------------------------------
  //
  // Phonons and QPs can cross from one film volume into the next one, but only
  // if a border surface exists in BOTH directions. The G4CMP version had no
  // such surfaces (the films were independent absorbers). Create a pair of
  // surfaces for every two films whose XY bounding boxes touch or overlap
  // (within 1 nm). Bounding boxes of the STL parts are larger than the shapes,
  // so some pairs that never really touch also get a surface; that is
  // harmless because a border surface is only used when a track actually
  // crosses between the two volumes.
  //
  const G4double touchTolerance = 1.*nm;
  size_t nFilmPairs = 0;
  for (size_t i = 0; i < films.size(); ++i) {
    for (size_t j = i+1; j < films.size(); ++j) {
      const FilmVolume& a = films[i];
      const FilmVolume& b = films[j];
      const G4bool touching =
        a.xmin <= b.xmax + touchTolerance && b.xmin <= a.xmax + touchTolerance &&
        a.ymin <= b.ymax + touchTolerance && b.ymin <= a.ymax + touchTolerance;
      if (!touching) continue;

      // Direction-specific surface for a track going from -> to
      auto filmFilmSurface = [&](const FilmVolume& from, const FilmVolume& to) {
        if (from.isAl && to.isAl) return fAlAlInterface;
        if (!from.isAl && !to.isAl) return fNbNbInterface;
        return from.isAl ? fAlNbInterface : fNbAlInterface;
      };

      const G4String& na = a.phys->GetName();
      const G4String& nb = b.phys->GetName();
      new G4CMPLogicalBorderSurface("border_" + na + "_" + nb, a.phys, b.phys, filmFilmSurface(a, b));
      new G4CMPLogicalBorderSurface("border_" + nb + "_" + na, b.phys, a.phys, filmFilmSurface(b, a));
      ++nFilmPairs;
    }
  }
  G4cout << "SR--OW11 (TFR): " << films.size() << " top-side film volumes, "
         << nFilmPairs << " touching film/film pairs" << G4endl;

  // walls
  // TFR: same volume pairs as the G4CMP version, but with the new Si wall
  // surfaces (absorption from the macro, everything else reflected), plus the
  // reverse (wall -> Si) direction
  new G4CMPLogicalBorderSurface("SiToWorld", SiPhys, fWorldPhys, fSiPolishedWallInterface);
  new G4CMPLogicalBorderSurface("WorldToSi", fWorldPhys, SiPhys, fWorldSiInterface);
  new G4CMPLogicalBorderSurface("SiToSideWall", SiPhys, airSideRightXPhys, fSiSideWallInterface);
  new G4CMPLogicalBorderSurface("SiToSideWall", SiPhys, airSideLeftXPhys, fSiSideWallInterface);
  new G4CMPLogicalBorderSurface("SiToSideWall", SiPhys, airSideRightYPhys, fSiSideWallInterface);
  new G4CMPLogicalBorderSurface("SiToSideWall", SiPhys, airSideLeftYPhys, fSiSideWallInterface);
  new G4CMPLogicalBorderSurface("SideWallToSi", airSideRightXPhys, SiPhys, fSideWallSiInterface);
  new G4CMPLogicalBorderSurface("SideWallToSi", airSideLeftXPhys, SiPhys, fSideWallSiInterface);
  new G4CMPLogicalBorderSurface("SideWallToSi", airSideRightYPhys, SiPhys, fSideWallSiInterface);
  new G4CMPLogicalBorderSurface("SideWallToSi", airSideLeftYPhys, SiPhys, fSideWallSiInterface);

  //
  // Visualization attributes
  //
  // World remains invisible
  G4VisAttributes* wrldVis = new G4VisAttributes(G4Colour(0.0, 0.0, 0.1, 0.1));
  wrldVis->SetVisibility(false);
  worldLogical->SetVisAttributes(wrldVis);

  // Silicon crystal: light gray, solid
  G4VisAttributes* siVis = new G4VisAttributes(G4Colour(0.85, 0.85, 0.85, 0.4));
  siVis->SetVisibility(true);
  fSiliconLogical->SetVisAttributes(siVis);

  // Air boxes: light blue, semi-transparent
  G4VisAttributes* airVis = new G4VisAttributes(G4Colour(0.0, 0.5, 1.0, 0.1));
  airVis->SetVisibility(true);
  airSideLogicalX->SetVisAttributes(airVis);
  airSideLogicalY->SetVisAttributes(airVis);

  // Aluminum sensor: red (as in the G4CMP version); niobium: cyan (the color
  // the resonator example uses for its niobium ground plane)
  G4VisAttributes* alVis = new G4VisAttributes(G4Colour(1.0, 0.0, 0.0, 0.5));
  alVis->SetVisibility(true);
  G4VisAttributes* nbVis = new G4VisAttributes(G4Colour(0.0, 1.0, 1.0, 0.5));
  nbVis->SetVisibility(true);
  sensorlogical->SetVisAttributes(alVis);
  kidFeedlinelogical->SetVisAttributes(nbVis);
  otherKIDslogical->SetVisAttributes(nbVis);
}
