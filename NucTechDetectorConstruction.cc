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


 G4double worldHalfLength = 2. * m; // half length of 2m means 4m wide


 G4VSolid *world =
     new G4Box("World", worldHalfLength, worldHalfLength, worldHalfLength);


 G4LogicalVolume *world_logical =
     new G4LogicalVolume(world, world_mat, "World");


 G4VPhysicalVolume *world_physical =
     new G4PVPlacement(G4Transform3D(), world_logical, "World", 0, false, 0);


 /***** Detector *****/


 G4double det_halfX     = 14.5 * cm;
 G4double det_halfY     = 14.5 * cm;
 G4double det_halfDepth = 14.5 * cm; // 29 x 29 x 29 cm


 G4VSolid *det_solid =
     new G4Box("Detector1", det_halfX, det_halfY, det_halfDepth);


 G4LogicalVolume *det_logical =
     new G4LogicalVolume(det_solid, water, "Detector1"); // made of water


 G4double det_PosZ = 14.5 * cm; // Centre detector at z=14.5 to span [0, 29]


 new G4PVPlacement(nullptr,                         // No rotation
                   G4ThreeVector(0., 0., det_PosZ), // Translation
                   det_logical,                     // Logical volume
                   "Detector1",                     // Name
                   world_logical,                   // Mother volume
                   false,          // Not a parameterised volume
                   0,              // Copy number
                   checkOverlaps); // Overlap checking


 // --- Mid-detector waterGoldMix cube ---
 G4double cubeHalfLength = 0.5 * cm; // 1 cm cube (0.5 cm half-length)


 // Define the solid as a cube
 G4VSolid *goldWaterSphereSolid =
     new G4Box("GoldWaterCube", cubeHalfLength, cubeHalfLength, cubeHalfLength);


 // Logical volume using the water-gold mixture material
 G4LogicalVolume *goldWaterSphere_logical =
     new G4LogicalVolume(goldWaterSphereSolid, waterGoldMix, "GoldWaterCube");


 // Place it at detector centre: X,Y,Z = 0 (local coords of Detector1)
 auto goldPlacement = new G4PVPlacement(nullptr,
              G4ThreeVector(0., 0., 0.0 * cm),
              goldWaterSphere_logical,
              "GoldWaterCube",
              det_logical,        // mother is the water detector
              false,
              0,
              checkOverlaps);


 // Print the world position of the gold voxel
 G4ThreeVector goldLocal = goldPlacement->GetObjectTranslation();
 G4ThreeVector detLocal  = G4ThreeVector(0., 0., 14.5 * cm);
 G4ThreeVector goldWorld = goldLocal + detLocal;
 G4cout << "GoldWaterCube center in world coordinates: ("
     << goldWorld.x() / cm << ", "
     << goldWorld.y() / cm << ", "
     << goldWorld.z() / cm << ") cm" << G4endl;


 /***** Step limit *****/


 G4double maxStep = 0.001 * mm;
 fStepLimit = new G4UserLimits(maxStep);
 det_logical->SetUserLimits(fStepLimit);             // Apply to main water detector
 goldWaterSphere_logical->SetUserLimits(fStepLimit); // Apply to gold-water cube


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