#include "NucTechDetectorConstruction.hh"

#include "G4Box.hh"
#include "G4Element.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4Sphere.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4UserLimits.hh"
#include "G4VisAttributes.hh"

NucTechDetectorConstruction::NucTechDetectorConstruction()
    : fStepLimit(nullptr) {}

NucTechDetectorConstruction::~NucTechDetectorConstruction() {
  delete fStepLimit;
}

G4VPhysicalVolume *NucTechDetectorConstruction::Construct() {
  G4bool checkOverlaps = true;

  // Materials
  G4NistManager *nist = G4NistManager::Instance();
  G4Material *world_mat = nist->FindOrBuildMaterial("G4_AIR");
  G4Material *water = nist->FindOrBuildMaterial("G4_WATER");
  G4Material *gold = nist->FindOrBuildMaterial("G4_Au");

  // Compute the mixture density as the mass-weighted sum:
  //   ρ_mix = f_w·ρ_w + f_Au·ρ_Au
  const G4double f_w = 0.99;  // water mass fraction
  const G4double f_Au = 0.01; // gold mass fraction
  G4double density = f_w * water->GetDensity() + f_Au * gold->GetDensity();
  // → density ≃ 0.99*1.0 + 0.01*19.3 ≃ 1.183 g/cm3

  // Create the new material as a two-component mixture
  G4Material *waterGoldMix = new G4Material("WaterGoldMixture", // name
                                            density, // density [g/cm3]
                                            2);      // number of components

  // Add components by mass fraction
  waterGoldMix->AddMaterial(water, f_w);
  waterGoldMix->AddMaterial(gold, f_Au);

  // Definition of the volumes - experimental hall and phantom

  /***** Experimental hall *****/

  G4double worldHalfLength = 2. * m;//half length of 2m means 4m wide

  G4VSolid *world =
      new G4Box("World", worldHalfLength, worldHalfLength, worldHalfLength);

  G4LogicalVolume *world_logical =
      new G4LogicalVolume(world, world_mat, "World");

  G4VPhysicalVolume *world_physical =
      new G4PVPlacement(G4Transform3D(), world_logical, "World", 0, false, 0);

  /***** Detector *****/

  G4double det_halfX = 15. * cm;
  G4double det_halfY = 15. * cm;
  G4double det_halfDepth = 15. * cm;// box detector 30 x 30 x30 cm

  G4VSolid *det_solid =
      new G4Box("Detector1", det_halfX, det_halfY, det_halfDepth);

  G4LogicalVolume *det_logical =
      new G4LogicalVolume(det_solid, water, "Detector1");//made of water

  G4double &det_PosZ = det_halfDepth;

  new G4PVPlacement(nullptr,                         // No rotation
                    G4ThreeVector(0., 0., det_PosZ), // Translation
                    det_logical,                     // Logical volume
                    "Detector1",                     // Name
                    world_logical,                   // Mother volume
                    false,          // Not a parameterized volume
                    0,              // Copy number
                    checkOverlaps); // Overlap checking

  // --- Mid‐detector waterGoldMix sphere ---
  G4double sphereRadius = 5.0 * cm; // full thickness of the mix layer

  // Define the solid as a full sphere
  G4VSolid *goldWaterSphereSolid =
      new G4Sphere("GoldWaterSphere",0.0, sphereRadius, 0.0*deg, 360.*deg, 0.0*deg, 180.*deg);

  // Logical volume using the water‐gold mixture material
  G4LogicalVolume *goldWaterSphere_logical =
      new G4LogicalVolume(goldWaterSphereSolid, waterGoldMix, "GoldWaterSphere");

  // Place it at z = 0 in detector‐coordinates (i.e. dead‐center)
  new G4PVPlacement(nullptr,                   // no rotation
                    G4ThreeVector(0., 0., 0.), // at detector center
                    goldWaterSphere_logical,              // its logical volume
                    "GoldWaterSphere",               // name
                    det_logical,               // mother is your detector volume
                    false,                     // not parameterized
                    0,                         // copy number
                    checkOverlaps              // overlap checking
  );

  /***** Step limit *****/

    G4double maxStep = 0.001 * mm;  // 0.001 millimeter (1 micrometer) stepping distance
  fStepLimit = new G4UserLimits(maxStep);
  det_logical->SetUserLimits(fStepLimit);           // Apply to main water detector
  goldWaterSphere_logical->SetUserLimits(fStepLimit); // Apply to gold-water sphere

  /***** Visualisation *****/

  world_logical->SetVisAttributes(G4VisAttributes::GetInvisible());

  G4VisAttributes *det_vis =
      new G4VisAttributes(G4Colour(173. / 255., 216. / 255., 230. / 255., .8));
  det_vis->SetDaughtersInvisible(false);
  det_vis->SetForceSolid(true);
  det_logical->SetVisAttributes(det_vis);

  G4VisAttributes *mixVis = new G4VisAttributes(G4Colour(1.0, 0.84, 0.0, 0.8));
  mixVis->SetForceSolid(true);
  goldWaterSphere_logical->SetVisAttributes(mixVis);

  return world_physical;
}
