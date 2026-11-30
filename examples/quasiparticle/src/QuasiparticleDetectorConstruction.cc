/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

// SQUATprim -- SQUAT built from analytic solids (no STL), G4CMP-TFR version
//
// Same SQUAT as QuasiparticleDetectorConstruction_SQUAT.cc, but the five STL
// parts (single_squat_BE1..5.STL) are replaced by G4Box / G4ExtrudedSolid
// volumes whose outlines were read from the STL files, the way
// QuasiparticleDetectorConstruction.cc (lQPD) builds its pattern. Films are
// placed exactly on the Si surface and exactly touch each other (no
// overlapping sibling volumes). Build it with
//   cmake -DQUASIPARTICLE_GEOMETRY=SQUATprim ...
// (all QuasiparticleDetectorConstruction*.cc files implement the same class,
// so only one of them is ever compiled).
//
// Pattern (STL file -> volume here; thickness from the STL files), lengths in
// um in a frame centred on the pattern:
//   BE1 -> leftabs   200 nm  circular-segment absorber (R = 109.05 um, centre
//                            at x = -11.75) with a V-shaped inner edge,
//                            cut flat at x = -10.04
//   BE3 -> rightabs  200 nm  mirror image of leftabs
//   BE2 -> lefttrap   20 nm  2 um wide strip, x = -10.04 ... -1.0
//   BE4 -> junction   20 nm  bridge of the 0.22 um gap, x = -1.0 ... -0.78
//   BE5 -> neck       20 nm  0.12 um wide, x = -0.78 ... -0.28
//          righttrap  20 nm  taper (0.12 -> 2 um wide) + 2 um wide strip,
//                            x = -0.28 ... 10.04
// Differences with the STL files:
//   * the 6 square 5x5 um holes of each absorber (0.9% of its area) are not
//     modelled;
//   * the 4 um diameter disks at the tips of the traps lie inside the
//     absorbers in the STL files (overlapping volumes). Here the absorber
//     tips are cut flat at the disk centre and the trap strip starts there;
//   * the 0.2 um wide BE4 frame around the junction (overlapping the traps in
//     the STL) is replaced by a 0.22 um x 0.52 um bridge.
//
// ============================== WHAT CHANGED ================================
// The geometry (feedline + ground planes boxes, the SQUAT pattern and its
// position on the chip) is the same as in the G4CMP version.
// What changed is the PHYSICS MODEL of the metal films: instead of absorbing
// Kaplan "electrodes" (G4CMPPhononElectrode, AttachPhononSensor_Al/_Nb,
// AlSurfProp/NbSurfProp applied Si->metal only) every metal volume is a real
// superconducting film:
//   * every film volume has its own G4LatticePhysical (gap, Teff, Dn, QP
//     trapping time, polycrystalline scattering length) from
//     QuasiparticleDetectorParameters.hh and CrystalMaps/{Al,Nb};
//   * phonons are TRANSMITTED into the film by the TFR boundary process (or
//     absorbed/reflected according to the surface pAbsProb/pReflProb), break
//     Cooper pairs and the BogoliubovQPs diffuse in the film;
//   * there is one G4CMPSurfaceProperty per interface AND per direction
//     (Si->Al and Al->Si, Al->vacuum, Al->Al, Al->Nb ...), because
//     G4CMPLogicalBorderSurface is directional; touching films get border
//     surfaces in both directions.
//
// Macro variables (QuasiparticleConfigManager, set with /g4cmp/... BEFORE
// /run/initialize):
//   numsensors              chip half-width = 0.5 cm / sqrt(numsensors)
//   Al                      true: feedline/ground planes are Al; false: Nb.
//                           The SQUAT parts ("...shunt" volumes, where the
//                           hits are registered) are always Al
//   filmThicknessAl/Nb      thickness in nm of the Al / Nb feedline and ground
//                           planes (<= 0: 400 nm, the thickness of the G4CMP
//                           version). It does NOT change the SQUAT parts:
//                           their thickness is the one of the STL files
//                           (200 nm absorbers, 20 nm junction/traps)
//   pAbsProbSideWallSi      phonon absorption prob. on the Si side walls
//   pAbsProbPolishedWallSi  phonon absorption prob. on the polished Si faces

#include "QuasiparticleDetectorConstruction.hh"
#include "QuasiparticleDetectorParameters.hh"
#include "QuasiparticleConfigManager.hh"
#include "QuasiparticleSensitivity.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4ExtrudedSolid.hh"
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
#include "G4SolidStore.hh"
#include "G4SystemOfUnits.hh"
#include "G4TwoVector.hh"
#include "G4UserLimits.hh"
#include "G4VisAttributes.hh"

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
  const G4bool useAl = QuasiparticleConfigManager::GetAl();

  // numsensors: the G4CMP version divided by sqrt(0) when the macro did not
  // set it (default -1 was mapped to 0). Fall back to 1 sensor instead.
  G4double numsensors = QuasiparticleConfigManager::Getnumsensors();
  if (numsensors <= 0.) {
    G4cout << "QuasiparticleDetectorConstruction (SQUATprim): /g4cmp/numsensors "
           << "not set (or <= 0); using numsensors = 1" << G4endl;
    numsensors = 1.;
  }

  // Film thickness of the feedline and ground planes (macro values are in nm,
  // <= 0 means "not set"). The G4CMP version used the constant half-thickness
  // 0.2*um for them; "thickness" below is a HALF length, as G4Box expects.
  // All top-side films sit directly on the silicon (bottom face at z = siHalfZ).
  const G4double squatDefaultFilmThickness = 400.*nm;
  const G4double filmThicknessAl_nm = QuasiparticleConfigManager::GetfilmThicknessAl();
  const G4double filmThicknessNb_nm = QuasiparticleConfigManager::GetfilmThicknessNb();
  const G4double filmThicknessAl = (filmThicknessAl_nm > 0.) ? filmThicknessAl_nm*nm
                                                             : squatDefaultFilmThickness;
  const G4double filmThicknessNb = (filmThicknessNb_nm > 0.) ? filmThicknessNb_nm*nm
                                                             : squatDefaultFilmThickness;
  const G4double filmThicknessPattern = useAl ? filmThicknessAl : filmThicknessNb;
  const G4double fl_thickness = 0.5*filmThicknessPattern;

  // Wall losses (the G4CMP version took -1 = unset as 0)
  G4double pAbsProbSideWallSi = 0;//.01
  if (QuasiparticleConfigManager::GetpAbsProbSideWallSi() != -1.0) pAbsProbSideWallSi = QuasiparticleConfigManager::GetpAbsProbSideWallSi();
  G4double pAbsProbPolishedWallSi = 0; //.0025
  if (QuasiparticleConfigManager::GetpAbsProbPolishedWallSi() != -1.0) pAbsProbPolishedWallSi = QuasiparticleConfigManager::GetpAbsProbPolishedWallSi();

  G4cout << "SR--SQUATprim (TFR): feedline/ground planes = " << (useAl ? "Al" : "Nb")
         << " (" << filmThicknessPattern/nm << " nm)"
         << ", SQUAT parts = Al (200 nm absorbers, 20 nm traps/junction)"
         << ", numsensors = " << numsensors
         << ", pAbsProbSideWallSi = " << pAbsProbSideWallSi
         << ", pAbsProbPolishedWallSi = " << pAbsProbPolishedWallSi << G4endl;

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
    // ... and the (all-diffuse) coefficients that the G4CMP SQUAT version used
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
  const G4double siHalfX = 0.5*cm / std::sqrt(numsensors);
  const G4double siHalfY = 0.5*cm / std::sqrt(numsensors);
  const G4double siHalfZ = 2.0*mm;	// 4 mm thick chip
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

  // Convenience for the G4Box films: centre and half lengths in XY
  auto RegisterBoxFilm = [&](G4VPhysicalVolume* phys, G4bool isAl,
                             G4double cx, G4double cy, G4double hx, G4double hy) {
    RegisterFilm(phys, isAl, cx - hx, cx + hx, cy - hy, cy + hy);
  };

  // Material of the feedline and ground planes is selected by /g4cmp/Al. The
  // SQUAT parts (names ending in "shunt") are always aluminum.
  G4Material* patternMaterial = useAl ? fAluminum : fNiobium;

  //
  // Metal films on the +Z face of the chip. This is where phonon hits are
  // registered in the G4CMP version.
  //

  // Feedline and ground planes
  const G4double alFeedlineHalfX = siHalfX;
  const G4double alFeedlineHalfY = 4.5*um;

  const G4double alUPGhalfy = 50.0*um;
  const G4double alLPGhalfy = 2.0*um;
  const G4double feedlineGap = 2.0*um;

  G4Box* feedline = new G4Box("feedlineCenter", alFeedlineHalfX, alFeedlineHalfY, fl_thickness);
  G4Box* uppergroundplane  = new G4Box("uppergroundplane",  alFeedlineHalfX, alUPGhalfy, fl_thickness);
  G4Box* lowergroundplane  = new G4Box("lowergroundplane",  alFeedlineHalfX, alLPGhalfy, fl_thickness);

  G4LogicalVolume* alFLlogical = new G4LogicalVolume(feedline,patternMaterial,"alFLlogical");
  G4LogicalVolume* alUGPlogical = new G4LogicalVolume(uppergroundplane,patternMaterial,"alUGPlogical");
  G4LogicalVolume* alLGPlogical = new G4LogicalVolume(lowergroundplane,patternMaterial,"alLGPlogical");

  G4VPhysicalVolume* alFLphysical = new G4PVPlacement(
    0, G4ThreeVector(0.,0., siHalfZ + fl_thickness), alFLlogical, "alFLphysical",
    worldLogical, false, 0);
  RegisterBoxFilm(alFLphysical, useAl, 0., 0., alFeedlineHalfX, alFeedlineHalfY);

  G4double yUGPoffset = alFeedlineHalfY + feedlineGap + alUPGhalfy;
  G4double yLGPoffset = alFeedlineHalfY + feedlineGap + alLPGhalfy;

  G4VPhysicalVolume* alUGPphysical = new G4PVPlacement(
    0, G4ThreeVector(0., yUGPoffset, siHalfZ + fl_thickness), alUGPlogical, "alUGPphysical",
    worldLogical, false, 0);
  RegisterBoxFilm(alUGPphysical, useAl, 0., yUGPoffset, alFeedlineHalfX, alUPGhalfy);

  G4VPhysicalVolume* alLGPphysical = new G4PVPlacement(
    0, G4ThreeVector(0., -yLGPoffset, siHalfZ + fl_thickness), alLGPlogical, "alLGPphysical",
    worldLogical, false, 0);
  RegisterBoxFilm(alLGPphysical, useAl, 0., -yLGPoffset, alFeedlineHalfX, alLPGhalfy);

  // SQUAT pattern from analytic solids. Local frame (x, y): origin at the
  // centre of the pattern, placed on the chip at (sqX0, sqY0) (200 um below
  // the feedline). Every film sits directly on the Si surface.
  const G4double sqX0 = 0.0*um;
  const G4double sqY0 = -200.0*um;
  const G4double absThickness  = 200.*nm;
  const G4double trapThickness = 20.*nm;

  // Absorber outline: circle of radius absR centred at x = -absCx (left
  // absorber) from tipAngle to 360 deg - tipAngle, closed by two straight
  // edges that point at the apex (-absApex, 0) and cut flat at x = -trapX0,
  // where the trap starts
  const G4double absR = 109.05*um;
  const G4double absCx = 11.75*um;
  const G4double absApex = 8.04*um;
  const G4double trapX0 = 10.04*um;
  const G4double tipAngle = 99.95*deg;
  const G4int nArc = 64;

  std::vector<G4LogicalVolume*> squatLogicals;

  // Prism of the given polygon (local XY, um scale) and thickness
  auto PlacePolygonFilm = [&](const G4String& name,
                              const std::vector<G4TwoVector>& local,
                              G4double thickness) {
    std::vector<G4TwoVector> poly;
    G4double xmin = DBL_MAX, xmax = -DBL_MAX, ymin = DBL_MAX, ymax = -DBL_MAX;
    for (const G4TwoVector& v : local) {
      poly.push_back(G4TwoVector(v.x() + sqX0, v.y() + sqY0));
      xmin = std::min(xmin, poly.back().x());
      xmax = std::max(xmax, poly.back().x());
      ymin = std::min(ymin, poly.back().y());
      ymax = std::max(ymax, poly.back().y());
    }
    G4ExtrudedSolid* solid = new G4ExtrudedSolid(name + "Solid", poly, 0.5*thickness,
                                                 G4TwoVector(0., 0.), 1.,
                                                 G4TwoVector(0., 0.), 1.);
    G4LogicalVolume* logical = new G4LogicalVolume(solid, fAluminum, name + "logical");
    // The "shunt" in the names is what QuasiparticleSensitivity looks for
    G4VPhysicalVolume* phys = new G4PVPlacement(
      0, G4ThreeVector(0., 0., siHalfZ + 0.5*thickness), logical,
      name + "physicalshunt", worldLogical, false, 0);
    RegisterFilm(phys, true, xmin, xmax, ymin, ymax);
    squatLogicals.push_back(logical);
  };

  // Box x0 < x < x1, y0 < y < y1 (local, um scale)
  auto PlaceBoxFilm = [&](const G4String& name, G4double x0, G4double x1,
                          G4double y0, G4double y1, G4double thickness) {
    const G4double cx = 0.5*(x0 + x1) + sqX0;
    const G4double cy = 0.5*(y0 + y1) + sqY0;
    G4Box* solid = new G4Box(name + "Solid", 0.5*(x1 - x0), 0.5*(y1 - y0), 0.5*thickness);
    G4LogicalVolume* logical = new G4LogicalVolume(solid, fAluminum, name + "logical");
    G4VPhysicalVolume* phys = new G4PVPlacement(
      0, G4ThreeVector(cx, cy, siHalfZ + 0.5*thickness), logical,
      name + "physicalshunt", worldLogical, false, 0);
    RegisterBoxFilm(phys, true, cx, cy, 0.5*(x1 - x0), 0.5*(y1 - y0));
    squatLogicals.push_back(logical);
  };

  // Absorbers (BE1 and BE3): side = -1 left, +1 right (mirror image)
  auto PlaceAbsorber = [&](const G4String& name, G4double side) {
    const G4double xTip = -absCx + absR*std::cos(tipAngle);
    const G4double yTip = absR*std::sin(tipAngle);
    const G4double yCut = yTip*(absApex - trapX0)/(xTip + absApex);
    std::vector<G4TwoVector> local;
    local.push_back(G4TwoVector(side*-trapX0, -yCut));
    local.push_back(G4TwoVector(side*-trapX0, yCut));
    for (G4int i = 0; i <= nArc; ++i) {
      const G4double phi = tipAngle + i*(360.*deg - 2.*tipAngle)/nArc;
      local.push_back(G4TwoVector(side*(-absCx + absR*std::cos(phi)), absR*std::sin(phi)));
    }
    PlacePolygonFilm(name, local, absThickness);
  };
  PlaceAbsorber("leftabs", +1.);
  PlaceAbsorber("rightabs", -1.);

  // Traps and junction (BE2, BE4, BE5), left to right
  PlaceBoxFilm("lefttrap", -trapX0, -1.0*um, -1.0*um, 1.0*um, trapThickness);
  PlaceBoxFilm("junction", -1.0*um, -0.78*um, -0.26*um, 0.26*um, trapThickness);
  PlaceBoxFilm("neck", -0.78*um, -0.28*um, -0.06*um, 0.06*um, trapThickness);
  PlacePolygonFilm("righttrap", {
    G4TwoVector(-0.28*um, -0.06*um), G4TwoVector(1.72*um, -1.0*um),
    G4TwoVector(trapX0, -1.0*um),    G4TwoVector(trapX0, 1.0*um),
    G4TwoVector(1.72*um, 1.0*um),    G4TwoVector(-0.28*um, 0.06*um)},
    trapThickness);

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
  G4cout << "SR--SQUATprim (TFR): " << films.size() << " top-side film volumes, "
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

  // Feedline/ground planes: red if aluminum (as in the G4CMP version), cyan if
  // niobium (the color the resonator example uses for its niobium ground plane)
  G4VisAttributes* alVis = new G4VisAttributes(G4Colour(1.0, 0.0, 0.0, 0.5));
  alVis->SetVisibility(true);
  G4VisAttributes* patternVis = useAl ? alVis
                                      : new G4VisAttributes(G4Colour(0.0, 1.0, 1.0, 0.5));
  patternVis->SetVisibility(true);
  alFLlogical->SetVisAttributes(patternVis);
  alUGPlogical->SetVisAttributes(patternVis);
  alLGPlogical->SetVisAttributes(patternVis);

  // SQUAT: always aluminum, so always red
  for (G4LogicalVolume* logical : squatLogicals) logical->SetVisAttributes(alVis);
}
