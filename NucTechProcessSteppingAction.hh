#ifndef NucTechProcessSteppingAction_hh
#define NucTechProcessSteppingAction_hh

#include "NucTechVSteppingAction.hh"
#include "G4ThreeVector.hh"
#include <numeric>
#include <vector>
#include <map>
#include <string>

class NucTechProcessSteppingAction: public NucTechVSteppingAction
{
public:
  NucTechProcessSteppingAction();
  virtual void BeginOfEventAction();
  virtual void UserSteppingAction(const G4Step*);
  virtual void EndOfEventAction();
  virtual void EndOfRunAction(); // Print statistics at end of run

private:
  // Energy deposition tracking (original functionality)
  std::vector<G4double> fV_hitEdep;
  std::vector<G4ThreeVector> fV_hitPos; 
  std::vector<G4double> fV_hitTime;
  
  // Process interaction tracking
  std::map<std::string, int> fProcessCounts;        // Total interactions per process
  std::map<std::string, int> fProcessCountsWater;   // Interactions in water detector
  std::map<std::string, int> fProcessCountsGold;    // Interactions in gold sphere
  std::map<std::string, int> fProcessCountsMixture; // Interactions in water-gold mixture
  std::map<std::string, G4double> fProcessEnergyDep; // Energy deposited per process
  
  // Event counters
  int fTotalEvents;
  int fEventsWithInteractions;
  
  // Primary photon tracking
  int fPrimaryPhotonsProcessed;
  int fPrimaryPhotonsInteracted;
};

#endif