/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file exoticphysics/quasiparticle/include/QuasiparticleDetectorConstruction.hh
/// \brief Definition of the QuasiparticleDetectorConstruction class
//
// $Id: 4c06153e9ea08f2a90b22c53e5c39bde4b847c07 $
//
// 20260109  M. Kelsey -- G4CMP-569:  Remove unused electrodeSensitivity.

#ifndef QuasiparticleDetectorConstruction_h
#define QuasiparticleDetectorConstruction_h 1

#include "G4VUserDetectorConstruction.hh"
#include "G4LatticeLogical.hh"
#include "G4CMPSurfaceProperty.hh"

class G4Material;
class G4VPhysicalVolume;
class G4CMPSurfaceProperty;
class QuasiparticleSensitivity;	// Used only by the lQPD_Nb geometry

class QuasiparticleDetectorConstruction : public G4VUserDetectorConstruction {
public:
  QuasiparticleDetectorConstruction();
  virtual ~QuasiparticleDetectorConstruction();
  
public:
  virtual G4VPhysicalVolume* Construct();
  
private:
  void DefineMaterials();
  void SetupGeometry();
  void AttachPhononSensor(G4CMPSurfaceProperty* surfProp);

private:
  G4Material* fLiquidHelium;
  G4Material* fSilicon;
  G4Material* fAluminum;
  G4Material* fTungsten;
  G4Material* fCopper;
  G4Material* fNiobium;
  G4Material* fGermanium;	// Only used by the sQPD geometry (Ge crystal)
  G4VPhysicalVolume* fWorldPhys;

  //Interfaces for Examples 1-6
  G4CMPSurfaceProperty* topSurfProp; //Al/Si
  G4CMPSurfaceProperty* topSurfProp2; //Nb/Si
  G4CMPSurfaceProperty* vacSurfProp;
  G4CMPSurfaceProperty* wallSurfProp;
  G4CMPSurfaceProperty* copTopSurfProp; //Al/Cu
  G4CMPSurfaceProperty* copTopSurfProp2; //Nb/Cu
  G4CMPSurfaceProperty* alNbSurfProp; //Al/Nb

  G4bool fConstructed;		// Flag to not re-recreate surface properties

  //Interfaces for more complicated Example 7
  std::map<std::string,G4CMPSurfaceProperty*> fBorderContainer;
  std::map<std::string,G4LatticeLogical*> fLogicalLatticeContainer;
  G4CMPSurfaceProperty* fVacVacInterface;
  G4CMPSurfaceProperty* fAlVacInterface;
  G4CMPSurfaceProperty* fAlAlInterface;
  G4CMPSurfaceProperty* fSiAlInterface;
  G4CMPSurfaceProperty* fSiCuInterface;
  G4CMPSurfaceProperty* fSiVacInterface;
  G4CMPSurfaceProperty* fCuVacInterface;

  //--------------------------------------------------------------------------
  // Members added for the TFR ports of the RISQTutorial chip geometries
  // (lQPD_Nb in QuasiparticleDetectorConstruction.cc, and the alternatives
  // QuasiparticleDetectorConstruction_<name>.cc selected with the CMake option
  // -DQUASIPARTICLE_GEOMETRY=<name>: lQPD, sQPD, SQUAT, OW11, 2CM5G, 140KID,
  // 80KID). They are unused (and stay null) by the resonator geometry in
  // QuasiparticleDetectorConstruction_og.cc.
  //--------------------------------------------------------------------------
  G4Material* fAir;		// Air boxes next to the Si side walls
  G4Material* fVacuum;		// World material (true vacuum)

  // Extra interfaces needed once the patterned film can be Nb as well as Al
  // (the G4CMP/Kaplan version had NbSurfProp/AlSurfProp for the same purpose)
  G4CMPSurfaceProperty* fSiNbInterface;	// Si <-> Nb (patterned film or backplane)
  G4CMPSurfaceProperty* fNbVacInterface;	// Nb <-> vacuum
  G4CMPSurfaceProperty* fNbNbInterface;	// Nb <-> Nb (touching Nb volumes)
  G4CMPSurfaceProperty* fAlNbInterface;	// Al <-> Nb (touching Al and Nb volumes)

  // Bare-silicon surfaces; absorption set by /g4cmp/pAbsProbSideWallSi and
  // /g4cmp/pAbsProbPolishedWallSi (ported from RISQTutorial)
  G4CMPSurfaceProperty* fSiSideWallInterface;
  G4CMPSurfaceProperty* fSiPolishedWallInterface;

  // lQPD_Nb surfaces are direction-specific: fXYInterface applies to a track
  // going from X into Y. The names above are the X -> Y direction; these are
  // the reverse (Y -> X) ones. Al <-> Al and Nb <-> Nb stay single because
  // the two sides are the same material.
  G4CMPSurfaceProperty* fAlSiInterface;		// Al -> Si
  G4CMPSurfaceProperty* fNbSiInterface;		// Nb -> Si
  G4CMPSurfaceProperty* fVacAlInterface;	// vacuum -> Al
  G4CMPSurfaceProperty* fVacNbInterface;	// vacuum -> Nb
  G4CMPSurfaceProperty* fNbAlInterface;		// Nb -> Al
  G4CMPSurfaceProperty* fSideWallSiInterface;	// side-wall air -> Si
  G4CMPSurfaceProperty* fWorldSiInterface;	// world -> Si

  // Sensitive detector that writes the primary and hit text files
  QuasiparticleSensitivity* fSuperconductorSensitivity;
};

#endif

