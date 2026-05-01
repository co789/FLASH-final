#ifdef G4MULTITHREADED
#include "G4Threading.hh"
#endif
#include "NucTechRunAction.hh"
#include "G4AnalysisManager.hh"
#include "G4Run.hh"

NucTechRunAction::NucTechRunAction(const G4String& outFileName)
: fOutputFileName(outFileName)
{}

NucTechRunAction::~NucTechRunAction() = default;

void NucTechRunAction::BeginOfRunAction(const G4Run* /*run*/)
{
  G4AnalysisManager* mgr = G4AnalysisManager::Instance();
  mgr->SetVerboseLevel(0);
  mgr->SetNtupleMerging(true);

  const G4bool fileOpen = mgr->OpenFile(fOutputFileName);
  if (fileOpen) {
    if (IsMaster())
      G4cout << "Opening: " << mgr->GetFileName() << G4endl;
  } else {
    std::string errorMessage = "Could not open the output file: " + mgr->GetFileName();
    G4Exception("NucTechRunAction::BeginOfRunAction", "FileOpenError",
                FatalException, errorMessage.c_str());
  }

  // H2 ID 0 — master voxel map (gold voxel only)
  mgr->CreateH2("hVoxelID_vs_Time",
                "VoxelID vs Time;Time (ns);VoxelID",
                2000, 4., 10., 24389, -0.5, 24388.5);

  // H2 ID 1 — all hits in gold voxel
  mgr->CreateH2("hTimeVsEnergy_total",
                "Gold voxel: all;Time (ns);Energy (MeV)",
                2000, 4., 10., 1000, 0., 10.);

  // H2 ID 2 — gamma hits
  mgr->CreateH2("hTimeVsEnergy_gamma",
                "Gold voxel: gamma;Time (ns);Energy (MeV)",
                2000, 4., 10., 1000, 0., 10.);

  // H2 ID 3 — electron hits
  mgr->CreateH2("hTimeVsEnergy_electron",
                "Gold voxel: e-;Time (ns);Energy (MeV)",
                2000, 4., 10., 1000, 0., 10.);

  // H2 ID 4 — proton hits
  mgr->CreateH2("hTimeVsEnergy_proton",
                "Gold voxel: proton;Time (ns);Energy (MeV)",
                2000, 4., 10., 1000, 0., 10.);

  // H2 ID 5 — msc process
  mgr->CreateH2("hTimeVsEnergy_msc",
                "Gold voxel: msc;Time (ns);Energy (MeV)",
                2000, 4., 10., 1000, 0., 10.);

  // H2 ID 6 — StepLimiter process
  mgr->CreateH2("hTimeVsEnergy_StepLimiter",
                "Gold voxel: StepLimiter;Time (ns);Energy (MeV)",
                2000, 4., 10., 1000, 0., 10.);

  // H2 ID 7 — hIoni process
  mgr->CreateH2("hTimeVsEnergy_hIoni",
                "Gold voxel: hIoni;Time (ns);Energy (MeV)",
                2000, 4., 10., 1000, 0., 10.);

  if (IsMaster())
    fTimer.Start();
}

void NucTechRunAction::EndOfRunAction(const G4Run* /*run*/)
{
  if (IsMaster()) {
    fTimer.Stop();
    G4cout << "\nReal simulation time = "
           << fTimer.GetRealElapsed() << "s \n" << G4endl;
  }

  G4AnalysisManager* mgr = G4AnalysisManager::Instance();

  G4cout << "\n=== Energy Summary ===" << G4endl;
  G4cout << "Total energy deposited in phantom: "
         << fTotalEnergyDeposited << " MeV" << G4endl;
  G4cout << "=====================\n" << G4endl;

  mgr->Write();
  mgr->CloseFile();
  mgr->Clear();
}