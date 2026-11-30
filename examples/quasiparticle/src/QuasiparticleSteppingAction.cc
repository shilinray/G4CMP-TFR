/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

// 20260109  M. Kelsey -- G4CMP-569: Removed unused local variables


// Basic User Stepping action for Quasiparticle

#include "QuasiparticleSteppingAction.hh"
#include <iostream>
#include <iomanip>
#include "globals.hh"
#include "G4Run.hh"
#include "G4Track.hh"
#include "G4Step.hh"
#include "G4Threading.hh"

#include "G4RunManager.hh"
#include "G4StepPoint.hh"
#include "G4CMPBogoliubovQP.hh"
#include "G4CMPProcessSubType.hh"
#include "G4VProcess.hh"
#include "G4Event.hh"
#include "G4CMPVTrackInfo.hh"
#include "G4LatticeManager.hh"
#include "G4LatticePhysical.hh"
#include "G4VPhysicalVolume.hh"
#include "G4CMPTrackUtils.hh"
#include "QuasiparticleConfigManager.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
//Default constructor
QuasiparticleSteppingAction::QuasiparticleSteppingAction()
  : fQPCountedRun(-1), fQPCountedEvent(-1), fLineageRun(-1), fLineageEvent(-1) {
  // The step file is no longer opened here: this constructor runs in main()
  // (G4VUserActionInitialization::Build) BEFORE any macro is read, so the
  // user could not yet have issued /g4cmp/stepOutput false. The file is
  // opened on the first step instead (see UserSteppingAction).
}

QuasiparticleSteppingAction::~QuasiparticleSteppingAction() {
  if (fOutputFile.is_open()) fOutputFile.close();
  if (fQPNearGapFile.is_open()) fQPNearGapFile.close();
}

//Alternative constructor
void QuasiparticleSteppingAction::UserSteppingAction(const G4Step* step) {

  // PCE bookkeeping (independent of /g4cmp/stepOutput)
  if (step->GetTrack()->GetCurrentStepNumber() == 1) RegisterLineage(step->GetTrack());
  RecordQPNearGap(step);

  // /g4cmp/stepOutput false  ->  skip the (very large) QP step file. This is
  // intended for the lQPD_Nb statistics scans (10^4 events/job).
  if (!QuasiparticleConfigManager::GetStepOutput()) return;

  //Upon first use, create a txt file with step information
  if (!fOutputFile.is_open()) {
    fOutputFile.open("QuasiparticleStepInformationFile.txt",std::ios::trunc);
  }

  //First up: do generic exporting of step information (no cuts made here)
  ExportStepInformation(step);
  return;
}

// New event: forget the tracks counted and the lineage flags (track IDs are
// reused in every event)
void QuasiparticleSteppingAction::ResetIfNewEvent() {
  G4RunManager* runMan = G4RunManager::GetRunManager();
  const G4int runNo = runMan->GetCurrentRun()->GetRunID();
  const G4int eventNo = runMan->GetCurrentEvent()->GetEventID();
  if (runNo != fQPCountedRun || eventNo != fQPCountedEvent) {
    fQPCounted.clear();
    fQPCountedRun = runNo;
    fQPCountedEvent = eventNo;
  }
  if (runNo != fLineageRun || eventNo != fLineageEvent) {
    fRecombLineage.clear();
    fLineageRun = runNo;
    fLineageEvent = eventNo;
  }
}

// A track is "from recombination" if it was created by the qpRecombination
// process, or if its parent is. A parent always has its first step before its
// secondaries, so the parent's flag is known when a track starts.
void QuasiparticleSteppingAction::RegisterLineage(const G4Track* track) {
  ResetIfNewEvent();

  G4bool fromRecombination = false;
  const G4VProcess* creator = track->GetCreatorProcess();
  if (creator && creator->GetProcessSubType() == fQPRecombinationProcess) {
    fromRecombination = true;
  } else {
    const auto parent = fRecombLineage.find(track->GetParentID());
    if (parent != fRecombLineage.end()) fromRecombination = parent->second;
  }
  fRecombLineage[track->GetTrackID()] = fromRecombination;
}

// A QP counts towards the PCE the first time (per track and event) that its
// energy is within 1% of the gap of the superconductor while it is in a
// "shunt" volume. The QP energy of G4CMP is measured from zero (a QP at the
// gap has energy = gap), so the condition is  E <= (1 + 0.01) * gap.
// The energy written is the QP energy, in the column "Energy Deposited" of the
// hits-file format, to the file "QP" + <name of the hits file>
// (Hits_X.txt -> QPHits_X.txt). The last column says whether the QP descends
// from a recombination phonon (1) or not (0), see RegisterLineage.
void QuasiparticleSteppingAction::RecordQPNearGap(const G4Step* step) {
  const G4double nearGapFraction = 0.01;

  const G4Track* track = step->GetTrack();
  if (track->GetDefinition() != G4CMPBogoliubovQP::Definition()) return;

  // The step happens in the pre-step volume (the post-step volume is the next
  // one when the step ends on a boundary)
  const G4StepPoint* preSP = step->GetPreStepPoint();
  const G4StepPoint* postSP = step->GetPostStepPoint();
  const G4VPhysicalVolume* pv = preSP->GetPhysicalVolume();
  if (!pv || pv->GetName().find("shunt") == std::string::npos) return;

  const G4LatticePhysical* lattice =
    G4LatticeManager::GetLatticeManager()->GetLattice(pv);
  if (!lattice) return;
  const G4double limit = (1. + nearGapFraction) * lattice->GetSCDelta0();

  // Energy before the step (covers a QP born, or killed, near the gap), else
  // after the step (covers a QP that radiated down to the gap)
  G4double energy = preSP->GetKineticEnergy();
  if (energy > limit) energy = postSP->GetKineticEnergy();
  if (energy <= 0. || energy > limit) return;

  ResetIfNewEvent();
  if (!fQPCounted.insert(track->GetTrackID()).second) return;

  G4RunManager* runMan = G4RunManager::GetRunManager();
  const G4int runNo = runMan->GetCurrentRun()->GetRunID();
  const G4int eventNo = runMan->GetCurrentEvent()->GetEventID();
  const auto lineage = fRecombLineage.find(track->GetTrackID());
  const G4int fromRecombination =
    (lineage != fRecombLineage.end() && lineage->second) ? 1 : 0;

  if (!fQPNearGapFile.is_open()) {
    G4String name = QuasiparticleConfigManager::GetHitOutput();
    const size_t slash = name.rfind('/');
    name.insert(slash == std::string::npos ? 0 : slash + 1, "QP");
    fQPNearGapFile.open(name, std::ios::trunc);
    fQPNearGapFile << "Run ID,Event ID,Track ID,Particle Name,Start Energy [eV],"
                   << "Start X [mm],Start Y [mm],Start Z [mm],Start Time [ns],"
                   << "Energy Deposited [eV],Track Weight,End X [mm],End Y [mm],"
                   << "End Z [mm],Final Time [ns],From Recombination\n";
  }

  const G4ThreeVector& a = preSP->GetPosition();
  const G4ThreeVector& b = postSP->GetPosition();
  fQPNearGapFile << runNo << ' ' << eventNo << ' ' << track->GetTrackID() << ' '
                 << track->GetParticleDefinition()->GetParticleName() << ' '
                 << preSP->GetKineticEnergy()/CLHEP::eV << ' '
                 << a.x()/CLHEP::mm << ' ' << a.y()/CLHEP::mm << ' '
                 << a.z()/CLHEP::mm << ' ' << preSP->GetGlobalTime()/CLHEP::ns << ' '
                 << energy/CLHEP::eV << ' ' << track->GetWeight() << ' '
                 << b.x()/CLHEP::mm << ' ' << b.y()/CLHEP::mm << ' '
                 << b.z()/CLHEP::mm << ' ' << postSP->GetGlobalTime()/CLHEP::ns
                 << ' ' << fromRecombination << '\n';
}

// Do a set of queries of information to test for anharmonic decay
void QuasiparticleSteppingAction::ExportStepInformation(const G4Step* step) {
  //Test
  G4StepPoint* preSP = step->GetPreStepPoint();
  G4StepPoint* postSP = step->GetPostStepPoint();

  int thisStepNumber = step->GetTrack()->GetCurrentStepNumber();  
  int runNo = G4RunManager::GetRunManager()->GetCurrentRun()->GetRunID();
  int eventNo = G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID();
  
  if (eventNo > 1000000) { return; }
  int trackNo = step->GetTrack()->GetTrackID();
  std::string particleName =
    step->GetTrack()->GetParticleDefinition()->GetParticleName();
  double preStepX_mm = preSP->GetPosition().x() / CLHEP::mm;
  double preStepY_mm = preSP->GetPosition().y() / CLHEP::mm;
  double preStepZ_mm = preSP->GetPosition().z() / CLHEP::mm;
  double preStepT_ns = preSP->GetGlobalTime() / CLHEP::ns;
  double preStepEnergy_eV = preSP->GetTotalEnergy() / CLHEP::eV;
  double preStepKinEnergy_eV = preSP->GetKineticEnergy() / CLHEP::eV;

  double postStepX_mm = postSP->GetPosition().x() / CLHEP::mm;
  double postStepY_mm = postSP->GetPosition().y() / CLHEP::mm;
  double postStepZ_mm = postSP->GetPosition().z() / CLHEP::mm;
  double postStepT_ns = postSP->GetGlobalTime() / CLHEP::ns;
  double postStepEnergy_eV = postSP->GetTotalEnergy() / CLHEP::eV;
  double postStepKinEnergy_eV = postSP->GetKineticEnergy() / CLHEP::eV;

  double deltaX = (postStepX_mm-preStepX_mm);
  double deltaY = (postStepY_mm-preStepY_mm);
  double deltaXY_mm = pow(deltaX*deltaX+deltaY*deltaY,0.5);    
  
  //Get reflection count
  size_t nReflections =
    G4CMP::GetTrackInfo<G4CMPVTrackInfo>(step->GetTrack())->ReflectionCount();
  
  std::string stepProcess = postSP->GetProcessDefinedStep()->GetProcessName();
  std::string preStepVolume = preSP->GetPhysicalVolume()->GetName();
  std::string postStepVolume = postSP->GetPhysicalVolume()->GetName();  

  //Only fill stepping output with QP information
  if( particleName.find("BogoliubovQP") != std::string::npos ){

    //Fill the output file with the step info  
    fOutputFile << runNo << " " << eventNo << " " << trackNo << " "
                << particleName << " " << std::setprecision(14) << preStepX_mm
                << " " << preStepY_mm << " " << preStepZ_mm << " "
                << preStepT_ns << " " << preStepEnergy_eV << " "
                << preStepKinEnergy_eV << " " << postStepX_mm << " "
                << postStepY_mm << " " << postStepZ_mm << " " << postStepT_ns
                << " " << postStepEnergy_eV << " " << postStepKinEnergy_eV
                << " " << nReflections << " " << stepProcess << " "
                << preStepVolume << " " << postStepVolume << std::endl;
    
  }
}
