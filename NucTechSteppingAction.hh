#ifndef AnnihilationPhotonsSteppingAction_hh
#define AnnihilationPhotonsSteppingAction_hh

#include "NucTechVSteppingAction.hh"
#include "G4VProcess.hh"
#include "G4Track.hh"
#include "G4ParticleDefinition.hh"
#include "G4ThreeVector.hh" //used to store the position of each hit

#include <numeric>
#include <vector>

class NucTechSteppingAction: public NucTechVSteppingAction
{
public: //public interface section
  NucTechSteppingAction();
  virtual void BeginOfEventAction();
  virtual void UserSteppingAction(const G4Step*);
  virtual void EndOfEventAction(); //processes and records the data at the end of each event

private:
  // These are used to remember quantities from call to call of
  // UserSteppingAction
  std::vector<G4double> fV_hitEdep; //each time a step happens inside the phantom, the energy deposited is stored here
  std::vector<G4ThreeVector> fV_hitPos; //stores the position of each hit inside the phantom
  // Per-hit times (in ns)
  std::vector<G4double> fV_hitTime; //stores the time of each hit
  std::vector<G4String> fV_hitProcess;
  std::vector<G4String> fV_hitParticle;
};

#endif
