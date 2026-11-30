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

class G4Step;

class QuasiparticleSteppingAction : public G4UserSteppingAction
{
public:

  QuasiparticleSteppingAction();
  virtual ~QuasiparticleSteppingAction();
  virtual void UserSteppingAction(const G4Step* step);
  void ExportStepInformation( const G4Step * step );

  // PCE bookkeeping: writes one line (hits-file format) the first time a
  // BogoliubovQP inside a "shunt" volume has an energy within 10% of the gap
  void RecordQPNearGap( const G4Step * step );

private:

  // QP-near-gap output file ("QP" + the name of the hits file)
  std::ofstream fQPNearGapFile;
  std::set<G4int> fQPCounted;		// track IDs already written, this event
  G4int fQPCountedRun;
  G4int fQPCountedEvent;

  //Step info output file
  std::ofstream fOutputFile;
  
  
  
  
};

#endif

