#ifdef G4MULTITHREADED
#include "G4Threading.hh"
#endif
#include "NucTechRunAction.hh"

#include "G4AnalysisManager.hh" //this creates and fills histograms and ntuples
#include "G4Run.hh"

NucTechRunAction::NucTechRunAction(const G4String& outFileName) 
: fOutputFileName(outFileName)
{}

NucTechRunAction::~NucTechRunAction() = default;

void NucTechRunAction::BeginOfRunAction(const G4Run* /*run*/)
{
  G4AnalysisManager* mgr = G4AnalysisManager::Instance(); //tells manager to create histograms and ntuples

  mgr->SetVerboseLevel(0);
  mgr->SetNtupleMerging(true); //merges ntuples when running in parallel


  // Open the output file before creating histograms/ntuples (important for multithreading)
  const G4bool fileOpen = mgr->OpenFile(fOutputFileName);
  if (fileOpen)
  {
    if (IsMaster())
    {
      G4cout << "Opening: " << mgr->GetFileName() << G4endl;
    }
  }
  else
  {
    std::string errorMessage = "Could not open the output file: " + mgr->GetFileName();
    G4Exception(
        "NucTechRunAction::BeginOfRunAction",
        "FileOpenError",
        FatalException,
        errorMessage.c_str());
  }

  // Now create histograms and ntuples
  // VoxelID vs Time histogram - filled with energy values (weighted histogram)
  mgr->CreateH2("hVoxelID_vs_Time", "VoxelID vs Time (filled with Energy);Time (ns);VoxelID", 2000, 3., 9., 3375, -0.5, 3374.5);

  // Create 3D histogram: X vs Y vs Z, filled with time values (commented out - Geant4 multithreading limitation)
  // 3D histograms don't work properly with worker threads in multithreaded mode
  // int h3_id = mgr->CreateH3("hXYZ_Time", "X vs Y vs Z (filled with Time);X (cm);Y (cm);Z (cm)", 
  //               10, -3., 3., 10, -3., 3., 15, 0., 30.);
  // if (IsMaster())
  // {
  //   G4cout << "Created H3 histogram with ID: " << h3_id << G4endl;
  // }

  // Create 3D histogram: X vs Y vs Z, filled with energy values (commented out - Geant4 multithreading limitation)
  // int h3_id_energy = mgr->CreateH3("hXYZ_Energy", "X vs Y vs Z (filled with Energy);X (cm);Y (cm);Z (cm)", 
  //               10, -3., 3., 10, -3., 3., 15, 0., 30.);


  // mgr->SetFirstNtupleId(1); //1 is the ntuple ID
  // mgr->CreateNtuple("EnergySpectrum", "NucTech"); //creates the ntuple with the name "EnergySpectrum" and title "NucTech"
  // mgr->CreateNtupleDColumn("EventEdep"); //creates a column in the ntuple with the name "EventEdep"
  // mgr->FinishNtuple(); //after this the next ntuple has ID 2


  // Create ntuple for per-hit info (Edep, X, Y, Z, Time) (commented out)
  // mgr->CreateNtuple("IndividualHits", "Per-hit energy and position/time data");
  // mgr->CreateNtupleDColumn("HitEdep"); //column index 0 (MeV)
  // mgr->CreateNtupleDColumn("HitX");    //column index 1 (cm)
  // mgr->CreateNtupleDColumn("HitY");    //column index 2 (cm)
  // mgr->CreateNtupleDColumn("HitZ");    //column index 3 (cm)
  // mgr->CreateNtupleDColumn("HitTime"); //column index 4 (ns)
  // mgr->CreateNtupleIColumn("VoxelID"); // column index 0 (int)
  // mgr->FinishNtuple();










  // Create separate 2D histograms for each voxel (time vs energy)
  /*
  const char* voxelNames[15] = {
    "Y_-2_Z29", "Y_-1_Z29", "Y_0_Z29", "Y_1_Z29", "Y_2_Z29",
    "Y_-2_Z15", "Y_-1_Z15", "Y_0_Z15", "Y_1_Z15", "Y_2_Z15",
    "Y_0_Z3", "Y_0_Z9", "Y_0_Z15", "Y_0_Z21", "Y_0_Z29"
  };
  for (int i = 0; i < 15; ++i) {
    char hname[64];
    char htitle[128];
    snprintf(hname, sizeof(hname), "hTimeVsEnergy_%s", voxelNames[i]);
    snprintf(htitle, sizeof(htitle), "Time vs. Energy for Voxel %s;Time (ns);Energy (MeV)", voxelNames[i]);
    int histID = mgr->CreateH2(hname, htitle, 2000, 0., 6., 2000, 0., 50.); // 6 ns, 50 MeV cap
    G4cout << "[DEBUG] Created histogram: ID=" << histID << ", name=" << hname << G4endl;
  }
  */

  if (IsMaster())
  {
    fTimer.Start();
  } 
}

void NucTechRunAction::EndOfRunAction(const G4Run* /*run*/)
{
  if (IsMaster())
  {
    fTimer.Stop();
    G4cout << "\nReal simulation time = "
           << fTimer.GetRealElapsed() << "s \n" << G4endl;
  }

  G4AnalysisManager* mgr = G4AnalysisManager::Instance();
  
  // Print total energy deposited
  G4cout << "\n=== Energy Summary ===" << G4endl;
  G4cout << "Total energy deposited in phantom: " << fTotalEnergyDeposited << " MeV" << G4endl;
  G4cout << "=====================\n" << G4endl;
  
  mgr->Write();
  mgr->CloseFile();
  mgr->Clear();
}
