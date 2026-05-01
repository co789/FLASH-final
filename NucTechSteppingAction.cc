#include "NucTechSteppingAction.hh"

#include "NucTechRunAction.hh"
#include "G4AnalysisManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4VProcess.hh"
#include "G4Track.hh"
#include "G4ParticleDefinition.hh"

#include "G4Run.hh"
#include "G4RunManager.hh"

// Gold voxel ID — 29x29x29 cm phantom, gold cube at world z=14.5 cm
// voxelID = 841*14 + 29*14 + 14 = 12194
static const int kGoldVoxelID = 12194;

NucTechSteppingAction::NucTechSteppingAction()
  : fV_hitEdep(), fV_hitPos(), fV_hitTime(),
    fV_hitProcess(), fV_hitParticle()
{}

void NucTechSteppingAction::BeginOfEventAction() {
  fV_hitEdep.clear();
  fV_hitPos.clear();
  fV_hitTime.clear();
  fV_hitProcess.clear();
  fV_hitParticle.clear();
}

void NucTechSteppingAction::EndOfEventAction() {
  G4AnalysisManager *mgr = G4AnalysisManager::Instance();

  for (std::size_t i = 0; i < fV_hitEdep.size(); i++) {
    auto energy   = fV_hitEdep[i] / MeV;
    auto time     = fV_hitTime[i];
    auto position = fV_hitPos[i];
    double x = position.x() / cm;
    double y = position.y() / cm;
    double z = position.z() / cm;

    int voxelIdx = -1;
    int voxel_x = static_cast<int>((x + 14.5) / 1.0);
    int voxel_y = static_cast<int>((y + 14.5) / 1.0);
    int voxel_z = static_cast<int>((z) / 1.0);

    if (voxel_x > 28) voxel_x = 28;
    if (voxel_y > 28) voxel_y = 28;
    if (voxel_z > 28) voxel_z = 28;

    if (voxel_x >= 0 && voxel_x <= 28 &&
        voxel_y >= 0 && voxel_y <= 28 &&
        voxel_z >= 0 && voxel_z <= 28) {
      voxelIdx = voxel_x * 841 + voxel_y * 29 + voxel_z;
    }

    if (voxelIdx < 0) continue;

    if (voxelIdx == kGoldVoxelID) {

      const G4String& particle = fV_hitParticle[i];
      const G4String& process  = fV_hitProcess[i];

      // H2 ID 0 — master voxel map (gold voxel only)
      mgr->FillH2(0, time, voxelIdx);

      // H2 ID 1 — time vs energy, all hits
      mgr->FillH2(1, time, energy);

      // H2 ID 2 — time vs energy, gamma only
      if (particle == "gamma")
        mgr->FillH2(2, time, energy);

      // H2 ID 3 — time vs energy, electron only
      else if (particle == "e-")
        mgr->FillH2(3, time, energy);

      // H2 ID 4 — time vs energy, proton only
      else if (particle == "proton")
        mgr->FillH2(4, time, energy);

      // H2 ID 5 — time vs energy, msc only
      if (process == "msc")
        mgr->FillH2(5, time, energy);

      // H2 ID 6 — time vs energy, StepLimiter only
      else if (process == "StepLimiter")
        mgr->FillH2(6, time, energy);

      // H2 ID 7 — time vs energy, hIoni only
      else if (process == "hIoni")
        mgr->FillH2(7, time, energy);
    }
  }

  if (fV_hitEdep.empty())
    return;

  const G4double Edep_event =
      std::accumulate(fV_hitEdep.begin(), fV_hitEdep.end(), 0.);

  G4RunManager* runManager = G4RunManager::GetRunManager();
  NucTechRunAction* runAction = const_cast<NucTechRunAction*>(
    static_cast<const NucTechRunAction*>(runManager->GetUserRunAction()));
  if (runAction)
    runAction->AddEnergyDeposited(Edep_event / MeV);
}

void NucTechSteppingAction::UserSteppingAction(const G4Step *step) {
  G4StepPoint *postStepPoint = step->GetPostStepPoint();

  if (postStepPoint->GetPhysicalVolume() == nullptr)
    return;
  if (postStepPoint->GetPhysicalVolume()->GetName() != "Detector1" &&
      postStepPoint->GetPhysicalVolume()->GetName() != "GoldWaterCube")
    return;

  const G4double Edep = step->GetTotalEnergyDeposit();
  if (Edep <= 0.)
    return;

  fV_hitEdep.push_back(Edep);
  const G4ThreeVector hitPos = postStepPoint->GetPosition();
  fV_hitPos.push_back(hitPos);
  const G4double hitTime = postStepPoint->GetGlobalTime();
  fV_hitTime.push_back(hitTime / ns);
  const G4VProcess* process = postStepPoint->GetProcessDefinedStep();
  fV_hitProcess.push_back(process ? process->GetProcessName() : "unknown");
  fV_hitParticle.push_back(
    step->GetTrack()->GetDefinition()->GetParticleName());
}