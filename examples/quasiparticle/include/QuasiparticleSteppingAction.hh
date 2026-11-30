/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

#ifndef QuasiparticleSteppingAction_hh
#define QuasiparticleSteppingAction_hh 1

#include "G4UserSteppingAction.hh"

#include "globals.hh"

#include <fstream>
#include <set>
#include <unordered_map>

class G4Step;
class G4Track;

class QuasiparticleSteppingAction : public G4UserSteppingAction
{
public:

  QuasiparticleSteppingAction();
  virtual ~QuasiparticleSteppingAction();
  virtual void UserSteppingAction(const G4Step* step);
  void ExportStepInformation( const G4Step * step );

  // PCE bookkeeping: writes one line (hits-file format) the first time a
  // BogoliubovQP inside a "shunt" volume has an energy within 1% of the gap
  void RecordQPNearGap( const G4Step * step );

  // Called on the first step of every track: remembers whether the track has
  // a qpRecombination in its ancestry (a recombination phonon, or anything
  // descended from one)
  void RegisterLineage( const G4Track * track );

private:

  // QP-near-gap output file ("QP" + the name of the hits file)
  std::ofstream fQPNearGapFile;
  std::set<G4int> fQPCounted;		// track IDs already written, this event
  G4int fQPCountedRun;
  G4int fQPCountedEvent;

  // track ID -> descended from a recombination phonon? (this event only)
  std::unordered_map<G4int,G4bool> fRecombLineage;
  G4int fLineageRun;
  G4int fLineageEvent;

  // Forget the per-event bookkeeping when a new event has started
  void ResetIfNewEvent();

  //Step info output file
  std::ofstream fOutputFile;
  
  
  
  
};

#endif

