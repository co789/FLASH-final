#include "NucTechProcessSteppingAction.hh"
#include "G4AnalysisManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4VProcess.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4Track.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4ParticleDefinition.hh"
#include "G4Gamma.hh"
#include <iostream>
#include <iomanip>

NucTechProcessSteppingAction::NucTechProcessSteppingAction()
  : fV_hitEdep(), fV_hitPos(), fV_hitTime(),
    fTotalEvents(0), fEventsWithInteractions(0),
    fPrimaryPhotonsProcessed(0), fPrimaryPhotonsInteracted(0)
{}

void NucTechProcessSteppingAction::BeginOfEventAction() {
  fV_hitEdep.clear();
  fV_hitPos.clear();
  fV_hitTime.clear();
  fTotalEvents++;
}

void NucTechProcessSteppingAction::EndOfEventAction() {
  // Check if any hits happened during the event
  if (!fV_hitEdep.empty()) {
    fEventsWithInteractions++;
  }
  
  // Check at least one phantom hit happened during the event
  if (fV_hitEdep.empty())
    return;

  G4AnalysisManager *mgr = G4AnalysisManager::Instance();

  // Store the energy deposited inside the phantom during the event
  const G4double Edep_event =
      std::accumulate(fV_hitEdep.begin(), fV_hitEdep.end(), 0.);

  mgr->FillNtupleDColumn(1, 0, Edep_event / MeV);
  mgr->AddNtupleRow(1); //fills the ntuple with ID 1 (event total Edep)

  // Record the individual hit energy and coordinates of this event (only for hits in voxels)
  for (std::size_t i = 0; i < fV_hitEdep.size(); i++) {
    auto energy = fV_hitEdep[i] / MeV; //converts energy to MeV
    auto position = fV_hitPos[i];
    auto time = fV_hitTime[i]; //gets the time of the hit in ns
    double x = position.x() / cm;
    double y = position.y() / cm;
    double z = position.z() / cm;

    // Helper lambda for range check
    auto inRange = [](double val, double center) {
      return (val >= center - 0.5) && (val < center + 0.5);
    };

    int voxelIdx = -1;
    // y=-2,-1,0,1,2 for x=0 and z=29
    if (inRange(x, 0) && inRange(z, 29)) {
      if (inRange(y, -2)) voxelIdx = 0;
      else if (inRange(y, -1)) voxelIdx = 1;
      else if (inRange(y, 0)) voxelIdx = 2;
      else if (inRange(y, 1)) voxelIdx = 3;
      else if (inRange(y, 2)) voxelIdx = 4;
    }
    // y=-2,-1,0,1,2 for x=0 and z=15
    else if (inRange(x, 0) && inRange(z, 15)) {
      if (inRange(y, -2)) voxelIdx = 5;
      else if (inRange(y, -1)) voxelIdx = 6;
      else if (inRange(y, 0)) voxelIdx = 7;
      else if (inRange(y, 1)) voxelIdx = 8;
      else if (inRange(y, 2)) voxelIdx = 9;
    }
    // y=0, x=0 and z=3,9,15,21,29
    else if (inRange(x, 0) && inRange(y, 0)) {
      if (inRange(z, 3)) voxelIdx = 10;
      else if (inRange(z, 9)) voxelIdx = 11;
      else if (inRange(z, 15)) voxelIdx = 12;
      else if (inRange(z, 21)) voxelIdx = 13;
      else if (inRange(z, 29)) voxelIdx = 14;
    }

    if (voxelIdx >= 0) {
      mgr->FillNtupleDColumn(2, 0, energy);
      mgr->FillNtupleDColumn(2, 1, position.x() / cm);
      mgr->FillNtupleDColumn(2, 2, position.y() / cm);
      mgr->FillNtupleDColumn(2, 3, position.z() / cm);
      mgr->FillNtupleDColumn(2, 4, time);
      mgr->AddNtupleRow(2); //fills ntuple
    }
  }

  // Fill histograms for each voxel
  for (std::size_t i = 0; i < fV_hitEdep.size(); i++) {
    auto energy = fV_hitEdep[i] / MeV;
    auto position = fV_hitPos[i];
    auto time = fV_hitTime[i];
    double x = position.x() / cm;
    double y = position.y() / cm;
    double z = position.z() / cm;

    // Helper lambda for range check
    auto inRange = [](double val, double center) {
      return (val >= center - 0.5) && (val < center + 0.5);
    };

    int voxelIdx = -1;
    // y=-2,-1,0,1,2 for x=0 and z=29
    if (inRange(x, 0) && inRange(z, 29)) {
      if (inRange(y, -2)) voxelIdx = 0;
      else if (inRange(y, -1)) voxelIdx = 1;
      else if (inRange(y, 0)) voxelIdx = 2;
      else if (inRange(y, 1)) voxelIdx = 3;
      else if (inRange(y, 2)) voxelIdx = 4;
    }
    // y=-2,-1,0,1,2 for x=0 and z=15
    else if (inRange(x, 0) && inRange(z, 15)) {
      if (inRange(y, -2)) voxelIdx = 5;
      else if (inRange(y, -1)) voxelIdx = 6;
      else if (inRange(y, 0)) voxelIdx = 7;
      else if (inRange(y, 1)) voxelIdx = 8;
      else if (inRange(y, 2)) voxelIdx = 9;
    }
    // y=0, x=0 and z=3,9,15,21,29
    else if (inRange(x, 0) && inRange(y, 0)) {
      if (inRange(z, 3)) voxelIdx = 10;
      else if (inRange(z, 9)) voxelIdx = 11;
      else if (inRange(z, 15)) voxelIdx = 12;
      else if (inRange(z, 21)) voxelIdx = 13;
      else if (inRange(z, 29)) voxelIdx = 14;
    }

    if (voxelIdx >= 0) {
      mgr->FillH2(voxelIdx + 1, time, energy); // histogram IDs start at 1
    }
  }
}

void NucTechProcessSteppingAction::UserSteppingAction(const G4Step *step) {
  G4StepPoint *preStepPoint = step->GetPreStepPoint();
  G4StepPoint *postStepPoint = step->GetPostStepPoint();
  G4Track *track = step->GetTrack();
  
  // Track primary photon interactions
  if (track->GetParentID() == 0 && track->GetDefinition() == G4Gamma::Gamma()) {
    if (track->GetCurrentStepNumber() == 1) {
      fPrimaryPhotonsProcessed++;
    }
    
    // Check if this step involves an electromagnetic interaction
    const G4VProcess* process = postStepPoint->GetProcessDefinedStep();
    if (process && process->GetProcessName() != "Transportation") {
      fPrimaryPhotonsInteracted++;
    }
  }

  // To only record the interactions inside the phantom
  if (postStepPoint->GetPhysicalVolume() == nullptr)
    return;
  if (postStepPoint->GetPhysicalVolume()->GetName() != "Detector1" &&
      postStepPoint->GetPhysicalVolume()->GetName() != "GoldWaterSphere")
    return;

  // Voxel selection logic
  const G4ThreeVector hitPos = postStepPoint->GetPosition();
  double x = hitPos.x() / cm;
  double y = hitPos.y() / cm;
  double z = hitPos.z() / cm;
  bool record = false;

  // Helper lambda for range check
  auto inRange = [](double val, double center) {
    return (val >= center - 0.5) && (val < center + 0.5);
  };

  // y=-2,-1,0,1,2 for x=0 and z=29
  if (inRange(x, 0) && inRange(z, 29) && (inRange(y, -2) || inRange(y, -1) || inRange(y, 0) || inRange(y, 1) || inRange(y, 2))) record = true;
  // y=-2,-1,0,1,2 for x=0 and z=15
  if (inRange(x, 0) && inRange(z, 15) && (inRange(y, -2) || inRange(y, -1) || inRange(y, 0) || inRange(y, 1) || inRange(y, 2))) record = true;
  // y=0, x=0 and z=3,9,15,21,29
  if (inRange(x, 0) && inRange(y, 0) && (inRange(z, 3) || inRange(z, 9) || inRange(z, 15) || inRange(z, 21) || inRange(z, 29))) record = true;

  // Only record hits in specified voxels (1 cm cubed centered at those values)
  if (!record) return;

  // Store the energy deposited in the phantom (original functionality)
  const G4double Edep = step->GetTotalEnergyDeposit();
  if (Edep <= 0.) {
    return;
  }

  fV_hitEdep.push_back(Edep);
  fV_hitPos.push_back(hitPos);
  const G4double hitTime = postStepPoint->GetGlobalTime();
  fV_hitTime.push_back(hitTime / ns);
}

void NucTechProcessSteppingAction::EndOfRunAction() {
  std::cout << "\n" << std::string(80, '=') << std::endl;
  std::cout << "ELECTROMAGNETIC PROCESS STATISTICS" << std::endl;
  std::cout << std::string(80, '=') << std::endl;
  
  std::cout << "Run Summary:" << std::endl;
  std::cout << "  Total events: " << fTotalEvents << std::endl;
  std::cout << "  Events with detector interactions: " << fEventsWithInteractions 
            << " (" << std::fixed << std::setprecision(1) 
            << (100.0 * fEventsWithInteractions / fTotalEvents) << "%)" << std::endl;
  std::cout << "  Primary photons processed: " << fPrimaryPhotonsProcessed << std::endl;
  std::cout << "  Primary photons that interacted: " << fPrimaryPhotonsInteracted 
            << " (" << std::fixed << std::setprecision(1)
            << (100.0 * fPrimaryPhotonsInteracted / fPrimaryPhotonsProcessed) << "%)" << std::endl;
  
  // Total interactions by process
  std::cout << "\nTotal Electromagnetic Interactions in Detector:" << std::endl;
  int totalInteractions = 0;
  for (const auto& pair : fProcessCounts) {
    totalInteractions += pair.second;
  }
  
  for (const auto& pair : fProcessCounts) {
    std::string processName = pair.first;
    int count = pair.second;
    double percentage = (100.0 * count) / totalInteractions;
    
    // Convert Geant4 process names to readable names
    std::string readableName = processName;
    if (processName == "phot") readableName = "Photoelectric Effect";
    else if (processName == "compt") readableName = "Compton Scattering";
    else if (processName == "conv") readableName = "Pair Production";
    else if (processName == "Rayl") readableName = "Rayleigh Scattering";
    
    std::cout << "  " << std::setw(25) << std::left << readableName 
              << ": " << std::setw(8) << count 
              << " (" << std::fixed << std::setprecision(1) << percentage << "%)" << std::endl;
  }
  
  // Interactions by material region
  std::cout << "\nInteractions by Material Region:" << std::endl;
  
  std::cout << "  Water Region (outer detector):" << std::endl;
  int waterTotal = 0;
  for (const auto& pair : fProcessCountsWater) waterTotal += pair.second;
  for (const auto& pair : fProcessCountsWater) {
    std::string readableName = pair.first;
    if (pair.first == "phot") readableName = "Photoelectric";
    else if (pair.first == "compt") readableName = "Compton";
    else if (pair.first == "conv") readableName = "Pair Production";
    else if (pair.first == "Rayl") readableName = "Rayleigh";
    
    std::cout << "    " << std::setw(20) << std::left << readableName 
              << ": " << pair.second << std::endl;
  }
  
  std::cout << "  Water-Gold Mixture (central sphere):" << std::endl;
  int mixtureTotal = 0;
  for (const auto& pair : fProcessCountsMixture) mixtureTotal += pair.second;
  for (const auto& pair : fProcessCountsMixture) {
    std::string readableName = pair.first;
    if (pair.first == "phot") readableName = "Photoelectric";
    else if (pair.first == "compt") readableName = "Compton";
    else if (pair.first == "conv") readableName = "Pair Production";
    else if (pair.first == "Rayl") readableName = "Rayleigh";
    
    std::cout << "    " << std::setw(20) << std::left << readableName 
              << ": " << pair.second << std::endl;
  }
  
  // Energy deposition by process
  std::cout << "\nEnergy Deposition by Process:" << std::endl;
  G4double totalEnergyDep = 0;
  for (const auto& pair : fProcessEnergyDep) {
    totalEnergyDep += pair.second;
  }
  
  for (const auto& pair : fProcessEnergyDep) {
    std::string processName = pair.first;
    G4double energy = pair.second / MeV;
    double percentage = (100.0 * pair.second) / totalEnergyDep;
    
    std::string readableName = processName;
    if (processName == "phot") readableName = "Photoelectric Effect";
    else if (processName == "compt") readableName = "Compton Scattering";
    else if (processName == "conv") readableName = "Pair Production";
    else if (processName == "Rayl") readableName = "Rayleigh Scattering";
    
    std::cout << "  " << std::setw(25) << std::left << readableName 
              << ": " << std::fixed << std::setprecision(3) << energy << " MeV"
              << " (" << std::setprecision(1) << percentage << "%)" << std::endl;
  }
  
  std::cout << "  " << std::setw(25) << std::left << "TOTAL" 
            << ": " << std::fixed << std::setprecision(3) << totalEnergyDep/MeV << " MeV" << std::endl;
  
  std::cout << std::string(80, '=') << std::endl;
}