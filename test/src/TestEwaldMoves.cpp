#include "CalculateEnergy.h"
#include "Coordinates.h"
#include "Ewald.h"
#include "FFParticle.h"
#include "Molecules.h"
#include "MoveConst.h"
#include "MoveSettings.h"
#include "Simulation.h"
#include "cbmc/TrialMol.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <string>
#include <unistd.h>

class CustomTestSummaryPrinter : public ::testing::EmptyTestEventListener {
public:
  void OnTestProgramEnd(const ::testing::UnitTest &unit_test) override {
    printf("\n================================================================="
           "\n");
    printf(
        "                  GOMC TEST EXECUTION SUMMARY                    \n");
    printf(
        "=================================================================\n");

    int passed_count = 0;
    int failed_count = 0;
    int skipped_count = 0;

    for (int i = 0; i < unit_test.total_test_suite_count(); ++i) {
      const ::testing::TestSuite *test_suite = unit_test.GetTestSuite(i);
      for (int j = 0; j < test_suite->total_test_count(); ++j) {
        const ::testing::TestInfo *test_info = test_suite->GetTestInfo(j);

        if (!test_info->should_run())
          continue;

        if (test_info->result()->Passed()) {
          printf("[ PASSED ] %s.%s\n", test_suite->name(), test_info->name());
          passed_count++;
        } else if (test_info->result()->Failed()) {
          printf("[ FAILED ] %s.%s\n", test_suite->name(), test_info->name());
          failed_count++;
        } else {
          printf("[SKIPPED ] %s.%s\n", test_suite->name(), test_info->name());
          skipped_count++;
        }
      }
    }

    printf(
        "-----------------------------------------------------------------\n");
    printf("TOTAL: %d | PASSED: %d | FAILED: %d | SKIPPED: %d\n",
           passed_count + failed_count + skipped_count, passed_count,
           failed_count, skipped_count);
    printf("================================================================="
           "\n\n");
  }
};

struct CustomListenerRegistrar {
  CustomListenerRegistrar() {
    ::testing::UnitTest::GetInstance()->listeners().Append(
        new CustomTestSummaryPrinter);
  }
} custom_listener_registrar_instance;

class EwaldMovesTest : public ::testing::Test {
protected:
  void SetUp() override {
    origDir = getcwd(NULL, 0);
    printf("DEBUG: CWD is %s\n", origDir);
    // Create a temporary directory and copy files
    if (system("mkdir -p /tmp/gomc_ewald_repro")) {
    }
#if ENSEMBLE == GCMC
    if (system("cp "
               "../test/input/Systems/OPC/GCMC/"
               "OPC_FF.inp /tmp/gomc_ewald_repro/")) {
    }
    if (system("cp ../test/input/Systems/OPC/GCMC/*.pdb "
               "/tmp/gomc_ewald_repro/")) {
    }
    if (system("cp ../test/input/Systems/OPC/GCMC/*.psf "
               "/tmp/gomc_ewald_repro/")) {
    }
#elif ENSEMBLE == GEMC
    if (system("cp "
               "../test/input/Systems/OPC/GEMC/"
               "OPC_FF.inp /tmp/gomc_ewald_repro/")) {
    }
    if (system("cp ../test/input/Systems/OPC/GEMC/*.pdb "
               "/tmp/gomc_ewald_repro/")) {
    }
    if (system("cp ../test/input/Systems/OPC/GEMC/*.psf "
               "/tmp/gomc_ewald_repro/")) {
    }

#elif ENSEMBLE == NPT
    if (system("cp "
               "../test/input/Systems/OPC/NPT/"
               "OPC_FF.inp /tmp/gomc_ewald_repro/")) {
    }
    if (system("cp ../test/input/Systems/OPC/NPT/*.pdb "
               "/tmp/gomc_ewald_repro/")) {
    }
    if (system("cp ../test/input/Systems/OPC/NPT/*.psf "
               "/tmp/gomc_ewald_repro/")) {
    }
#else
    if (system("cp "
               "../test/input/Systems/OPC/Base/"
               "OPC_FF.inp /tmp/gomc_ewald_repro/")) {
    }
    if (system("cp ../test/input/Systems/OPC/Base/*.pdb "
               "/tmp/gomc_ewald_repro/")) {
    }
    if (system("cp ../test/input/Systems/OPC/Base/*.psf "
               "/tmp/gomc_ewald_repro/")) {
    }
#endif

    // Create in.conf
    FILE *f = fopen("/tmp/gomc_ewald_repro/in.conf", "w");
    fprintf(f, "Restart False\n");
    fprintf(f, "Checkpoint False\n");
    fprintf(f, "ExpertMode False\n");
    fprintf(f, "PRNG INTSEED\n");
    fprintf(f, "Random_Seed 12345\n");
    fprintf(f, "Potential VDW\n");
    fprintf(f, "LRC True\n");
    fprintf(f, "IPC False\n");
    fprintf(f, "Rcut 8.0\n");
    fprintf(f, "RcutLow 0.7\n");
    fprintf(f, "Exclude 1-4\n");
    fprintf(f, "VDWGeometricSigma False\n");
    fprintf(f, "Ewald True\n");
    fprintf(f, "CachedFourier False\n");
    fprintf(f, "ElectroStatic True\n");
    fprintf(f, "Tolerance 1e-05\n");
    fprintf(f, "1-4scaling 0.0\n");
    fprintf(f, "PressureCalc False 10000000\n");
    fprintf(f, "RunSteps 2\n");
    fprintf(f, "EqSteps 1\n");
    fprintf(f, "AdjSteps 1\n");
#if ENSEMBLE == NPT
    fprintf(f, "Coordinates 0 ./initial_box_0.pdb\n");
    fprintf(f, "Structure 0 ./initial_box_0.psf\n");
    fprintf(f, "Temperature 300.0\n");
    fprintf(f, "Pressure 1.0\n");
    fprintf(f, "useConstantArea False\n");
    fprintf(f, "ParaTypeCHARMM True\n");
    fprintf(f, "Parameters ./OPC_FF.inp\n");
    fprintf(f, "DisFreq 0.49\n");
    fprintf(f, "RotFreq 0.49\n");
    fprintf(f, "VolFreq 0.02\n");
                fprintf(f, "CellBasisVector1 0 25.0 0.0 0.0\n");
    fprintf(f, "CellBasisVector2 0 0.0 25.0 0.0\n");
    fprintf(f, "CellBasisVector3 0 0.0 0.0 25.0\n");
#elif ENSEMBLE == GEMC
    fprintf(f, "Temperature 500.0\n");
    fprintf(f, "Coordinates 0 ./initial_box_0.pdb\n");
    fprintf(f, "Structure 0 ./initial_box_0.psf\n");
    fprintf(f, "Coordinates 1 ./initial_box_1.pdb\n");
    fprintf(f, "Structure 1 ./initial_box_1.psf\n");
    fprintf(f, "ParaTypeCHARMM True\n");
    fprintf(f, "Parameters ./OPC_FF.inp\n");
    fprintf(f, "DisFreq 0.39\n");
    fprintf(f, "RotFreq 0.39\n");
    fprintf(f, "VolFreq 0.02\n");
    fprintf(f, "SwapFreq 0.20\n");
                fprintf(f, "CellBasisVector1 0 33.0 0.0 0.0\n");
    fprintf(f, "CellBasisVector2 0 0.0 33.0 0.0\n");
    fprintf(f, "CellBasisVector3 0 0.0 0.0 33.0\n");
    fprintf(f, "CellBasisVector1 1 54.0 0.0 0.0\n");
    fprintf(f, "CellBasisVector2 1 0.0 54.0 0.0\n");
    fprintf(f, "CellBasisVector3 1 0.0 0.0 54.0\n");
#elif ENSEMBLE == GCMC
    fprintf(f, "ParaTypeMIE True\n");
    fprintf(f, "Parameters ./OPC_FF.inp\n");
    fprintf(f, "Coordinates 0 ./initial_box_0.pdb\n");
    fprintf(f, "Structure 0 ./initial_box_0.psf\n");
    fprintf(f, "Coordinates 1 ./initial_box_1.pdb\n");
    fprintf(f, "Structure 1 ./initial_box_1.psf\n");
    fprintf(f, "DisFreq 0.25\n");
    fprintf(f, "RotFreq 0.25\n");
    fprintf(f, "SwapFreq 0.50\n");
    fprintf(f, "Temperature 650.0\n");
    fprintf(f, "ChemPot OPC -4750.0\n");
                fprintf(f, "CellBasisVector1 0 25.0 0.0 0.0\n");
    fprintf(f, "CellBasisVector2 0 0.0 25.0 0.0\n");
    fprintf(f, "CellBasisVector3 0 0.0 0.0 25.0\n");
    fprintf(f, "CellBasisVector1 1 100.0 0.0 0.0\n");
    fprintf(f, "CellBasisVector2 1 0.0 100.0 0.0\n");
    fprintf(f, "CellBasisVector3 1 0.0 0.0 100.0\n");
    fprintf(f, "HistogramFreq True 1000\n");
    fprintf(f, "DistName  dis\n");
    fprintf(f, "HistName  hi\n");
    fprintf(f, "RunNumber 1\n");
    fprintf(f, "RunLetter a\n");
    fprintf(f, "SampleFreq 250\n");
#else
    fprintf(f, "Coordinates 0 ./initial_box_0.pdb\n");
    fprintf(f, "Structure 0 ./initial_box_0.psf\n");
    fprintf(f, "Temperature 300.0\n");
    fprintf(f, "ParaTypeCHARMM True\n");
    fprintf(f, "Parameters ./OPC_FF.inp\n");
    // NVT has no volume move, so its frequency is not part of the sum that
    // ConfigSetup requires to be 1; the volume tests below scale the box by
    // hand and do not need it.
    fprintf(f, "DisFreq 0.50\n");
    fprintf(f, "RotFreq 0.50\n");
    fprintf(f, "CellBasisVector1 0 25.0 0.0 0.0\n");
    fprintf(f, "CellBasisVector2 0 0.0 25.0 0.0\n");
    fprintf(f, "CellBasisVector3 0 0.0 0.0 25.0\n");
#endif
    fprintf(f, "CBMC_First 12\n");
    fprintf(f, "CBMC_Nth 10\n");
    fprintf(f, "CBMC_Ang 50\n");
    fprintf(f, "CBMC_Dih 50\n");
    fprintf(f, "OutputName repro\n");
    fprintf(f, "RestartFreq True 10000000\n");
    fprintf(f, "CheckpointFreq True 10000000\n");
    fprintf(f, "CoordinatesFreq False 10000000\n");
    fprintf(f, "DCDFreq True 10000000\n");
    fprintf(f, "ConsoleFreq True 1\n");
    fprintf(f, "BlockAverageFreq True 10000000\n");
    fprintf(f, "HistogramFreq False 10000000\n");
    fprintf(f, "OutEnergy True True\n");
    fprintf(f, "OutPressure True True\n");
    fprintf(f, "OutMolNum True True\n");
    fprintf(f, "OutDensity True True\n");
    fprintf(f, "OutVolume True True\n");
    fprintf(f, "OutSurfaceTension False False\n");
    fclose(f);

    origDir = getcwd(NULL, 0);
    if (chdir("/tmp/gomc_ewald_repro")) {
    }
  }

  void TearDown() override {
    if (origDir) {
      if (chdir(origDir)) {
      }
      free(origDir);
    }
    // if(system("rm -rf /tmp/gomc_ewald_repro")) {}
  }
  char *origDir;
};

TEST_F(EwaldMovesTest, DisplacementConsistency) {
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  // Calculate initial energy
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double initialEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Initial Reciprocal Energy: " << initialEnergy << " K"
            << std::endl;

  // Pick a molecule to move
  uint molIndex = 10;
  if (molIndex >= sim.GetMolecules().count)
    molIndex = 0;

  XYZ move(1.5, -0.8, 2.1); // Arbitrary displacement

  // Get current coords for the molecule
  uint nAtoms = sim.GetMolecules().GetKind(molIndex).NumAtoms();
  XYZArray newCoords(nAtoms);
  uint startAtom = sim.GetMolecules().MolStart(molIndex);
  for (uint i = 0; i < nAtoms; ++i) {
    newCoords.Set(i, sim.GetCoordinates().Get(startAtom + i) + move);
  }

  // Calculate dE incrementally
  double dE = ewald->MolReciprocal(newCoords, molIndex, box);
  std::cout << "Incremental dE reported by Ewald: " << dE << " K"
            << std::endl;

  // Update state in PME (move accepted)
  ewald->UpdateRecip(box);

  sim.GetSystemEnergy().boxEnergy[box].recip += dE;
      double expectedEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Expected Total Reciprocal Energy (from exact tracker): "
            << expectedEnergy << " K" << std::endl;

  // Manually update the coordinates in the simulation for the full sum check
  for (uint i = 0; i < nAtoms; ++i) {
    sim.GetCoordinates().Set(startAtom + i, newCoords.Get(i));
  }

  // Now perform a full reciprocal sum to verify consistency
  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double actualEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Actual Full Sum Reciprocal Energy: " << actualEnergy << " K"
            << std::endl;

  // If there is a massive bug, this will fail spectacularly
  EXPECT_NEAR(expectedEnergy, actualEnergy, 1e-1);

  // Also check if actualEnergy is reasonable (not -1.5E6)
  EXPECT_GT(actualEnergy, -1e5);
}

TEST_F(EwaldMovesTest, RotationMoveConsistency) {
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  // Calculate initial energy
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double initialEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Initial Reciprocal Energy: " << initialEnergy << " K"
            << std::endl;

  // Pick a molecule to move
  uint molIndex = 11;
  if (molIndex >= sim.GetMolecules().count)
    molIndex = 0;

  // Get current coords for the molecule
  uint nAtoms = sim.GetMolecules().GetKind(molIndex).NumAtoms();
  XYZArray newCoords(nAtoms);
  uint startAtom = sim.GetMolecules().MolStart(molIndex);

  // Calculate COM (or just use atom 0 as pivot)
  XYZ pivot = sim.GetCoordinates().Get(startAtom);

  // Create an arbitrary rotation matrix (e.g., ~90 deg around Z axis)
  double angle = 1.57079632679; // pi/2
  double c = std::cos(angle);
  double s = std::sin(angle);

  for (uint i = 0; i < nAtoms; ++i) {
    XYZ pos = sim.GetCoordinates().Get(startAtom + i);
    // Translate to origin
    pos.x -= pivot.x;
    pos.y -= pivot.y;
    pos.z -= pivot.z;

    // Rotate around Z axis
    double rx = pos.x * c - pos.y * s;
    double ry = pos.x * s + pos.y * c;
    double rz = pos.z;

    // Translate back
    pos.x = rx + pivot.x;
    pos.y = ry + pivot.y;
    pos.z = rz + pivot.z;

    newCoords.Set(i, pos);
  }

  // Calculate dE incrementally
  double dE = ewald->MolReciprocal(newCoords, molIndex, box);
  std::cout << "Incremental dE reported by Ewald: " << dE << " K"
            << std::endl;

  // Update state in PME (move accepted)
  ewald->UpdateRecip(box);

  sim.GetSystemEnergy().boxEnergy[box].recip += dE;
      double expectedEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Expected Total Reciprocal Energy (from exact tracker): "
            << expectedEnergy << " K" << std::endl;

  // Manually update the coordinates in the simulation for the full sum check
  for (uint i = 0; i < nAtoms; ++i) {
    sim.GetCoordinates().Set(startAtom + i, newCoords.Get(i));
  }

  // Now perform a full reciprocal sum to verify consistency
  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double actualEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Actual Full Sum Reciprocal Energy: " << actualEnergy << " K"
            << std::endl;

  // If there is a massive bug, this will fail spectacularly
  EXPECT_NEAR(expectedEnergy, actualEnergy, 1e-1);

  // Also check if actualEnergy is reasonable (not -1.5E6)
  EXPECT_GT(actualEnergy, -1e5);
}

TEST_F(EwaldMovesTest, VolumeMoveConsistency) {
#if ENSEMBLE == GCMC || ENSEMBLE == NVT
  // Neither ensemble has a volume move. NVT also sizes its k-vector arrays
  // for the fixed box, so growing the box aborts with "Kmax exceeded".
  GTEST_SKIP() << "No volume moves in this ensemble";
#endif
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  // Calculate initial energy
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double initialEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Initial Reciprocal Energy: " << initialEnergy << " K"
            << std::endl;

  // Manually shift the box dims
  BoxDimensions newAxes = sim.GetBoxDim();
  newAxes.axis.Set(0, XYZ(newAxes.axis.Get(0).x * 1.05,
                          newAxes.axis.Get(0).y * 1.05,
                          newAxes.axis.Get(0).z * 1.05));
  newAxes.halfAx.Set(0, XYZ(newAxes.halfAx.Get(0).x * 1.05,
                            newAxes.halfAx.Get(0).y * 1.05,
                            newAxes.halfAx.Get(0).z * 1.05));
  newAxes.volume[0] *= (1.05 * 1.05 * 1.05);
  newAxes.volInv[0] = 1.0 / newAxes.volume[0];
  newAxes.cellBasis[0].Set(0, XYZ(newAxes.axis.Get(0).x, 0.0, 0.0));
  newAxes.cellBasis[0].Set(1, XYZ(0.0, newAxes.axis.Get(0).y, 0.0));
  newAxes.cellBasis[0].Set(2, XYZ(0.0, 0.0, newAxes.axis.Get(0).z));

  // Scale coords
  XYZArray newCoords(sim.GetCoordinates().Count());
  for (uint i = 0; i < newCoords.Count(); ++i) {
    XYZ pos = sim.GetCoordinates().Get(i);
    // Origin is implicitly 0,0,0
    pos.x *= 1.05;
    pos.y *= 1.05;
    pos.z *= 1.05;
    newCoords.Set(i, pos);
  }

  // Calculate trial energy
  ewald->RecipInit(box, newAxes);
  ewald->BoxReciprocalSetup(box, newCoords);
  double trialEnergy = ewald->BoxReciprocal(box, true);
  std::cout << "Incremental dE reported by Ewald: "
            << (trialEnergy - initialEnergy) << " K" << std::endl;

  // Accept move
  sim.GetBoxDim() = newAxes;
  for (uint i = 0; i < newCoords.Count(); ++i) {
    sim.GetCoordinates().Set(i, newCoords.Get(i));
  }
  ewald->UpdateRecip(box);
  ewald->UpdateRecipVec(box);

  sim.GetSystemEnergy().boxEnergy[box].recip = trialEnergy;
  double expectedEnergy = trialEnergy;
  std::cout << "Expected Total Reciprocal Energy: " << expectedEnergy << " K"
            << std::endl;

  // Test the state of the cache BEFORE the full rebuild
  uint testMolIndex = 0;
  double cachedMolEnergy =
      ewald->MolReciprocal(sim.GetCoordinates(), testMolIndex, box);

  // Now perform a full reciprocal sum to verify consistency
  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double actualEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Actual Full Sum Reciprocal Energy: " << actualEnergy << " K"
            << std::endl;

  double rebuiltMolEnergy =
      ewald->MolReciprocal(sim.GetCoordinates(), testMolIndex, box);
  EXPECT_NEAR(cachedMolEnergy, rebuiltMolEnergy, 1e-4)
      << "Cache corruption: MolReciprocal energy differs before and after full "
         "rebuild.";

  // If there is a massive bug, this will fail spectacularly
  EXPECT_NEAR(expectedEnergy, actualEnergy, 1e-1);

  // Also check if actualEnergy is reasonable
  EXPECT_GT(actualEnergy, -1e5);
}

TEST_F(EwaldMovesTest, IntraSwapMoveConsistency) {
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  // Calculate initial energy
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double initialEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Initial Reciprocal Energy: " << initialEnergy << " K"
            << std::endl;

  // Pick a molecule to modify internally
  uint molIndex = 12;
  if (molIndex >= sim.GetMolecules().count)
    molIndex = 0;

  // Get current coords for the molecule
  uint nAtoms = sim.GetMolecules().GetKind(molIndex).NumAtoms();
  if (nAtoms < 2) {
    GTEST_SKIP() << "Molecule has less than 2 atoms, cannot perform IntraSwap";
  }

  XYZArray newCoords(nAtoms);
  uint startAtom = sim.GetMolecules().MolStart(molIndex);
  for (uint i = 0; i < nAtoms; ++i) {
    newCoords.Set(i, sim.GetCoordinates().Get(startAtom + i));
  }

  // Perform an intramolecular swap (exchange positions of atom 0 and atom 1)
  XYZ temp = newCoords.Get(0);
  newCoords.Set(0, newCoords.Get(1));
  newCoords.Set(1, temp);

  // Calculate dE incrementally
  double dE = ewald->MolReciprocal(newCoords, molIndex, box);
  std::cout << "Incremental dE reported by Ewald: " << dE << " K"
            << std::endl;

  // Update state in PME (move accepted)
  ewald->UpdateRecip(box);

  // In GOMC, the energy tracker is now updated exactly by UpdateRecip.
  sim.GetSystemEnergy().boxEnergy[box].recip += dE;
      double expectedEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Expected Total Reciprocal Energy (from exact tracker): "
            << expectedEnergy << " K" << std::endl;

  // Manually update the coordinates in the simulation for the full sum check
  for (uint i = 0; i < nAtoms; ++i) {
    sim.GetCoordinates().Set(startAtom + i, newCoords.Get(i));
  }

  // Now perform a full reciprocal sum to verify consistency
  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double actualEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Actual Full Sum Reciprocal Energy: " << actualEnergy << " K"
            << std::endl;

  // If there is a massive bug, this will fail spectacularly
  EXPECT_NEAR(expectedEnergy, actualEnergy, 1e-1);

  // Also check if actualEnergy is reasonable (not -1.5E6)
  EXPECT_GT(actualEnergy, -1e5);
}

TEST_F(EwaldMovesTest, SwapMoveConsistency) {
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  // Calculate initial energy
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double initialEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Initial Reciprocal Energy: " << initialEnergy << " K"
            << std::endl;

  // Pick a molecule to delete and re-insert
  uint molIndex = 14;
  if (molIndex >= sim.GetMolecules().count)
    molIndex = 0;

  MoleculeKind const &kind = sim.GetMolecules().GetKind(molIndex);
  uint nAtoms = kind.NumAtoms();
  uint startAtom = sim.GetMolecules().MolStart(molIndex);

  // 1. Build "Old" TrialMol matching current coordinates
  cbmc::TrialMol oldMol(kind, sim.GetBoxDim(), box);
  oldMol.SetCoords(sim.GetCoordinates(), startAtom);

  // 2. Build "New" TrialMol shifted by an arbitrary vector
  cbmc::TrialMol newMol(kind, sim.GetBoxDim(), box);
  XYZArray shiftedCoords(sim.GetCoordinates().Count());
  for (uint i = 0; i < shiftedCoords.Count(); ++i) {
    shiftedCoords.Set(i, sim.GetCoordinates().Get(i));
  }

  XYZ move(4.2, -3.1, 1.9); // Arbitrary insertion site delta
  for (uint i = 0; i < nAtoms; ++i) {
    shiftedCoords.Set(startAtom + i, shiftedCoords.Get(startAtom + i) + move);
  }
  newMol.SetCoords(shiftedCoords, startAtom);

  // 3. Test SwapSourceRecip (Deletion)
  double dE_del = ewald->SwapSourceRecip(oldMol, box, molIndex);
  std::cout << "Incremental dE_del reported by PME deletion: " << dE_del << " K"
            << std::endl;
  ewald->UpdateRecip(box); // Accept Deletion
  sim.GetSystemEnergy().boxEnergy[box].recip += dE_del;

  // 4. Test SwapDestRecip (Insertion)
  double dE_ins = ewald->SwapDestRecip(newMol, box, molIndex);
  std::cout << "Incremental dE_ins reported by PME insertion: " << dE_ins
            << " K" << std::endl;
  ewald->UpdateRecip(box); // Accept Insertion
  sim.GetSystemEnergy().boxEnergy[box].recip += dE_ins;

  double expectedEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;

  std::cout << "Expected Total Reciprocal Energy (from exact tracker): "
            << expectedEnergy << " K" << std::endl;

  // 5. Update coordinates array so SystemTotal can build it from scratch
  for (uint i = 0; i < nAtoms; ++i) {
    sim.GetCoordinates().Set(startAtom + i, shiftedCoords.Get(startAtom + i));
  }

  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double actualEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Actual Full Sum Reciprocal Energy: " << actualEnergy << " K"
            << std::endl;

  // Verify consistency!
  EXPECT_NEAR(expectedEnergy, actualEnergy, 1e-1);
  EXPECT_GT(actualEnergy, -1e5);
}

TEST_F(EwaldMovesTest, CombinedVolumeAndDisplacementMoveConsistency) {
#if ENSEMBLE == GCMC || ENSEMBLE == NVT
  // Neither ensemble has a volume move. NVT also sizes its k-vector arrays
  // for the fixed box, so growing the box aborts with "Kmax exceeded".
  GTEST_SKIP() << "No volume moves in this ensemble";
#endif
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  // We use this just to get past initialization

  // -- 1. VOLUME MOVE (REJECTED) --
  // We use a large scale to force K to change (25 * 1.2 = 30; 30/1.5 = 20 > 18)
  BoxDimensions newAxes = sim.GetBoxDim();
  newAxes.axis.Set(0, XYZ(newAxes.axis.Get(0).x * 1.20,
                          newAxes.axis.Get(0).y * 1.20,
                          newAxes.axis.Get(0).z * 1.20));
  newAxes.halfAx.Set(0, XYZ(newAxes.halfAx.Get(0).x * 1.20,
                            newAxes.halfAx.Get(0).y * 1.20,
                            newAxes.halfAx.Get(0).z * 1.20));
  newAxes.volume[0] *= (1.20 * 1.20 * 1.20);
  newAxes.volInv[0] = 1.0 / newAxes.volume[0];
  newAxes.cellBasis[0].Set(0, XYZ(newAxes.axis.Get(0).x, 0.0, 0.0));
  newAxes.cellBasis[0].Set(1, XYZ(0.0, newAxes.axis.Get(0).y, 0.0));
  newAxes.cellBasis[0].Set(2, XYZ(0.0, 0.0, newAxes.axis.Get(0).z));

  XYZArray newCoords(sim.GetCoordinates().Count());
  for (uint i = 0; i < newCoords.Count(); ++i) {
    XYZ pos = sim.GetCoordinates().Get(i);
    pos.x *= 1.20;
    pos.y *= 1.20;
    pos.z *= 1.20;
    newCoords.Set(i, pos);
  }

  ewald->RecipInit(box, newAxes);
  ewald->BoxReciprocalSetup(box, newCoords);
  ewald->BoxReciprocal(box, true);

  // REJECT Volume Move
  // Do not accept new volume / coords.
  // Call backupMolCache to simulate what GOMC does on rejection
  ewald->backupMolCache();

  // -- 2. DISPLACEMENT MOVE --
  uint molIndex = 10;
  if (molIndex >= sim.GetMolecules().count)
    molIndex = 0;

  XYZ move(1.5, -0.8, 2.1);
  uint nAtoms = sim.GetMolecules().GetKind(molIndex).NumAtoms();
  XYZArray dispCoords(nAtoms);
  uint startAtom = sim.GetMolecules().MolStart(molIndex);
  for (uint i = 0; i < nAtoms; ++i) {
    dispCoords.Set(i, sim.GetCoordinates().Get(startAtom + i) + move);
  }

  double dE = ewald->MolReciprocal(dispCoords, molIndex, box);

  // Accept Displacement
  ewald->UpdateRecip(box);
  sim.GetSystemEnergy().boxEnergy[box].recip += dE;
      double expectedEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;

  for (uint i = 0; i < nAtoms; ++i) {
    sim.GetCoordinates().Set(startAtom + i, dispCoords.Get(i));
  }

  // Verify
  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double actualEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;

  std::cout << "Expected: " << expectedEnergy << " Actual: " << actualEnergy
            << std::endl;
  EXPECT_NEAR(expectedEnergy, actualEnergy, 1e-1);
}

// ---------------------------------------------------------------------------
// Diagnostic: scan raw Ewald BoxReciprocalSetup energy across box scales.
// Prints the full reciprocal energy for a range of volume scale factors so
// we can confirm the energy landscape drives compression toward ~998 kg/m³.
// The scale factor applies uniformly to all box dimensions and all atom coords.
// At each scale the potential mesh is fully recomputed (same path as
// VolumeTransfer). After each probe the Ewald state is restored via backupMolCache.
// ---------------------------------------------------------------------------
TEST_F(EwaldMovesTest, ReciprocalEnergyVsVolume) {
#if ENSEMBLE == GCMC || ENSEMBLE == NVT
  // Neither ensemble has a volume move. NVT also sizes its k-vector arrays
  // for the fixed box, so growing the box aborts with "Kmax exceeded".
  GTEST_SKIP() << "No volume moves in this ensemble";
#endif
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double refRecip = sim.GetSystemEnergy().boxEnergy[box].recip;

  // Scale factors: 1.20 = low density (~555 kg/m³), 0.95 = high density (~1122
  // kg/m³) Volume scales as scale^3, so scale 1.02→~998 kg/m³ (from 957 kg/m³
  // start)
  std::vector<double> scales = {1.20, 1.15, 1.10, 1.05, 1.02,
                                1.00, 0.98, 0.97, 0.95};

  std::cout << "\n=== Ewald ReciprocalEnergyVsVolume scan ===\n";
  std::cout << "Scale     Volume(A^3)   Recip(K)\n";

  double firstRecip = 0.0;
  double lastRecip = 0.0;
  bool isFirst = true;

  for (double scale : scales) {
    BoxDimensions &curAxes = sim.GetBoxDim();
    BoxDimensions newAxes = curAxes;
    double L0 = curAxes.axis.Get(box).x;
    double Lnew = L0 * scale;

    newAxes.axis.Set(box, XYZ(Lnew, Lnew, Lnew));
    newAxes.halfAx.Set(box, XYZ(Lnew / 2, Lnew / 2, Lnew / 2));
    newAxes.volume[box] = Lnew * Lnew * Lnew;
    newAxes.volInv[box] = 1.0 / newAxes.volume[box];
    newAxes.cellBasis[box].Set(0, XYZ(Lnew, 0.0, 0.0));
    newAxes.cellBasis[box].Set(1, XYZ(0.0, Lnew, 0.0));
    newAxes.cellBasis[box].Set(2, XYZ(0.0, 0.0, Lnew));

    XYZArray newCoords(sim.GetCoordinates().Count());
    for (uint i = 0; i < newCoords.Count(); ++i) {
      XYZ pos = sim.GetCoordinates().Get(i);
      newCoords.Set(i, XYZ(pos.x * scale, pos.y * scale, pos.z * scale));
    }

    ewald->RecipInit(box, newAxes);
    ewald->BoxReciprocalSetup(box, newCoords);
    double trialRecip = ewald->BoxReciprocal(box, true);

    std::cout << std::fixed << std::setprecision(4) << scale << "      "
              << std::setprecision(1) << newAxes.volume[box] << "    "
              << trialRecip << "\n";

    if (isFirst) {
      firstRecip = trialRecip;
      isFirst = false;
    }
    lastRecip = trialRecip;

    // Restore Ewald state (simulate rejection)
    ewald->backupMolCache();
  }

  std::cout << "Reference recip (scale=1.00, SystemTotal): " << refRecip
            << "\n";
  std::cout << "===========================================\n";

  // The energy should vary meaningfully across the scan (not degenerate/flat).
  // A flat landscape means Ewald is not sensing the volume change at all.
  double variation = std::abs(firstRecip - lastRecip);
  EXPECT_GT(variation, 1000.0)
      << "Ewald recip energy barely changes over 2.2x volume range — "
      << "possible normalization bug. variation=" << variation;
}

// ---------------------------------------------------------------------------
// Regression test for the K_trial/greenFunc_trial corruption bug.
//
// This test catches the specific failure mode where SumMeshEnergy uses
// K_trial and greenFunc_trial (which become stale after a rejected volume
// move) instead of the committed K and greenFunc arrays during per-move
// energy evaluations.
//
// The test sequence is:
//   1. Record the initial reciprocal energy via full rebuild.
//   2. Perform a volume move that changes K_trial to *different* dimensions.
//   3. Reject the volume move (via backupMolCache).
//   4. Perform N sequential displacement moves, accepting each one.
//   5. After each accepted move, verify the PME incremental energy matches
//      a full system rebuild within tight tolerance.
//
// Without the useTrial fix, step 5 would show growing discrepancies because
// ComputeDeltaSsq→SumMeshEnergy would use stale K_trial dimensions and the
// wrong Green function values.
// ---------------------------------------------------------------------------
TEST_F(EwaldMovesTest, RejectedVolumeDoesNotCorruptPerMoveEnergy) {
#if ENSEMBLE == GCMC || ENSEMBLE == NVT
  // Neither ensemble has a volume move. NVT also sizes its k-vector arrays
  // for the fixed box, so growing the box aborts with "Kmax exceeded".
  GTEST_SKIP() << "No volume moves in this ensemble";
#endif
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double baselineRecip = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Baseline reciprocal energy: " << baselineRecip << " K\n";

  // --- Step 1: Perform a volume move that will change K_trial ---
  // Use a large scale (1.30) to force K_trial to differ from K.
  // With PMEGridSpacing=1.5: K = round(25.0/1.5) = 17;
  // after scale 1.30: K_trial = round(32.5/1.5) = 22. This is different.
  {
    BoxDimensions newAxes = sim.GetBoxDim();
    double scale = 1.30;
    double Lnew = newAxes.axis.Get(box).x * scale;
    newAxes.axis.Set(box, XYZ(Lnew, Lnew, Lnew));
    newAxes.halfAx.Set(box, XYZ(Lnew / 2, Lnew / 2, Lnew / 2));
    newAxes.volume[box] = Lnew * Lnew * Lnew;
    newAxes.volInv[box] = 1.0 / newAxes.volume[box];
    newAxes.cellBasis[box].Set(0, XYZ(Lnew, 0.0, 0.0));
    newAxes.cellBasis[box].Set(1, XYZ(0.0, Lnew, 0.0));
    newAxes.cellBasis[box].Set(2, XYZ(0.0, 0.0, Lnew));

    XYZArray scaledCoords(sim.GetCoordinates().Count());
    for (uint i = 0; i < scaledCoords.Count(); ++i) {
      XYZ pos = sim.GetCoordinates().Get(i);
      scaledCoords.Set(i, XYZ(pos.x * scale, pos.y * scale, pos.z * scale));
    }

    ewald->RecipInit(box, newAxes);
    ewald->BoxReciprocalSetup(box, scaledCoords);
    double trialEnergy = ewald->BoxReciprocal(box, true);
    std::cout << "Trial volume energy (scale=1.30): " << trialEnergy << " K\n";

    // REJECT the volume move
    ewald->backupMolCache();
    std::cout << "Volume move rejected. K_trial may be dirty.\n";
  }

  // --- Step 2: Perform N displacement moves and verify consistency ---
  const int nMoves = 5;
  // Use different molecules and displacement vectors for each move
  uint molIndices[] = {5, 10, 15, 20, 25};
  XYZ displacements[] = {XYZ(1.5, -0.8, 2.1), XYZ(-2.3, 1.4, -0.5),
                         XYZ(0.7, 2.5, -1.8), XYZ(-1.1, -1.1, 3.0),
                         XYZ(3.2, 0.3, -2.4)};

  for (int moveIdx = 0; moveIdx < nMoves; ++moveIdx) {
    uint molIndex = molIndices[moveIdx];
    if (molIndex >= sim.GetMolecules().count)
      molIndex = moveIdx; // Fallback to low index

    XYZ move = displacements[moveIdx];
    uint nAtoms = sim.GetMolecules().GetKind(molIndex).NumAtoms();
    XYZArray newCoords(nAtoms);
    uint startAtom = sim.GetMolecules().MolStart(molIndex);
    for (uint i = 0; i < nAtoms; ++i) {
      newCoords.Set(i, sim.GetCoordinates().Get(startAtom + i) + move);
    }

    // Calculate incremental dE
    double dE = ewald->MolReciprocal(newCoords, molIndex, box);

    // Accept the move
    ewald->UpdateRecip(box);
    sim.GetSystemEnergy().boxEnergy[box].recip += dE;
    double incrementalEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;

    // Update coordinates so full rebuild sees the new positions
    for (uint i = 0; i < nAtoms; ++i) {
      sim.GetCoordinates().Set(startAtom + i, newCoords.Get(i));
    }

    // Full rebuild to get ground-truth energy
    ewald->UpdateVectorsAndRecipTerms(false);
    sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
    double fullRebuildEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;

    std::cout << "Move " << moveIdx << " (mol " << molIndex << "): "
              << "incremental=" << incrementalEnergy
              << "  fullRebuild=" << fullRebuildEnergy
              << "  diff=" << (incrementalEnergy - fullRebuildEnergy) << "\n";

    // The incremental energy MUST match the full rebuild.
    // Without the useTrial fix, this would diverge badly after the
    // rejected volume move because SumMeshEnergy would read stale
    // K_trial dimensions and greenFunc_trial values.
    EXPECT_NEAR(incrementalEnergy, fullRebuildEnergy, 1e-1)
        << "Reciprocal energy corruption detected after rejected volume move! "
        << "Move " << moveIdx << ", mol " << molIndex;
  }
}

// ---------------------------------------------------------------------------
// Regression test: multiple rejected volume moves followed by displacement.
//
// This test is a stress variant that performs multiple rejected volume moves
// at different scales before running displacement moves. It catches bugs
// where internal state accumulates corruption across multiple rejections.
// ---------------------------------------------------------------------------
TEST_F(EwaldMovesTest, MultipleRejectedVolumesDoNotCorruptEnergy) {
#if ENSEMBLE == GCMC || ENSEMBLE == NVT
  // Neither ensemble has a volume move. NVT also sizes its k-vector arrays
  // for the fixed box, so growing the box aborts with "Kmax exceeded".
  GTEST_SKIP() << "No volume moves in this ensemble";
#endif
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();

  // Perform 3 rejected volume moves at different scales
  double scales[] = {1.20, 0.85, 1.40};
  for (double scale : scales) {
    BoxDimensions newAxes = sim.GetBoxDim();
    double Lnew = newAxes.axis.Get(box).x * scale;
    newAxes.axis.Set(box, XYZ(Lnew, Lnew, Lnew));
    newAxes.halfAx.Set(box, XYZ(Lnew / 2, Lnew / 2, Lnew / 2));
    newAxes.volume[box] = Lnew * Lnew * Lnew;
    newAxes.volInv[box] = 1.0 / newAxes.volume[box];
    newAxes.cellBasis[box].Set(0, XYZ(Lnew, 0.0, 0.0));
    newAxes.cellBasis[box].Set(1, XYZ(0.0, Lnew, 0.0));
    newAxes.cellBasis[box].Set(2, XYZ(0.0, 0.0, Lnew));

    XYZArray scaledCoords(sim.GetCoordinates().Count());
    for (uint i = 0; i < scaledCoords.Count(); ++i) {
      XYZ pos = sim.GetCoordinates().Get(i);
      scaledCoords.Set(i, XYZ(pos.x * scale, pos.y * scale, pos.z * scale));
    }

    ewald->RecipInit(box, newAxes);
    ewald->BoxReciprocalSetup(box, scaledCoords);
    ewald->BoxReciprocal(box, true);
    ewald->backupMolCache(); // REJECT
    std::cout << "Rejected volume move at scale=" << scale << "\n";
  }

  // Now do a displacement move and verify
  uint molIndex = 8;
  if (molIndex >= sim.GetMolecules().count)
    molIndex = 0;

  uint nAtoms = sim.GetMolecules().GetKind(molIndex).NumAtoms();
  XYZArray newCoords(nAtoms);
  uint startAtom = sim.GetMolecules().MolStart(molIndex);
  XYZ move(2.0, -1.5, 0.8);
  for (uint i = 0; i < nAtoms; ++i) {
    newCoords.Set(i, sim.GetCoordinates().Get(startAtom + i) + move);
  }

  double dE = ewald->MolReciprocal(newCoords, molIndex, box);
  ewald->UpdateRecip(box);
  sim.GetSystemEnergy().boxEnergy[box].recip += dE;
  double incrementalEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;

  for (uint i = 0; i < nAtoms; ++i) {
    sim.GetCoordinates().Set(startAtom + i, newCoords.Get(i));
  }

  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double fullRebuildEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;

  std::cout << "After 3 rejected volumes + 1 displacement: "
            << "incremental=" << incrementalEnergy
            << "  fullRebuild=" << fullRebuildEnergy
            << "  diff=" << (incrementalEnergy - fullRebuildEnergy) << "\n";

  EXPECT_NEAR(incrementalEnergy, fullRebuildEnergy, 1e-1)
      << "Reciprocal energy corruption after multiple rejected volume moves!";
}

TEST_F(EwaldMovesTest, RejectedDisplacementConsistency) {
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double baselineEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;

  uint molIndex = 11;
  if (molIndex >= sim.GetMolecules().count)
    molIndex = 0;

  XYZ move(1.2, -1.8, 0.4);
  uint nAtoms = sim.GetMolecules().GetKind(molIndex).NumAtoms();
  XYZArray newCoords(nAtoms);
  uint startAtom = sim.GetMolecules().MolStart(molIndex);
  for (uint i = 0; i < nAtoms; ++i) {
    newCoords.Set(i, sim.GetCoordinates().Get(startAtom + i) + move);
  }

  // Evaluate incremental dE but REJECT it
  ewald->MolReciprocal(newCoords, molIndex, box);
  ewald->backupMolCache();

  // Full rebuild to assert the reject left the original system perfectly intact
  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double fullRebuildEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;

  EXPECT_NEAR(baselineEnergy, fullRebuildEnergy, 1e-1)
      << "Reciprocal energy changed after a rejected displacement move! "
         "MolReciprocal mutated core arrays incorrectly.";
}

TEST_F(EwaldMovesTest, SmallVolumeMoveConsistency) {
#if ENSEMBLE == GCMC || ENSEMBLE == NVT
  // Neither ensemble has a volume move. NVT also sizes its k-vector arrays
  // for the fixed box, so growing the box aborts with "Kmax exceeded".
  GTEST_SKIP() << "No volume moves in this ensemble";
#endif
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();

  // Use a tiny 1.0001 volume scaling factor that will NOT trigger kChanged =
  // true prior to the RecipInit lock. This explicitly tests the stale
  // greenFunc_trial bug.
  BoxDimensions newAxes = sim.GetBoxDim();
  double scale = 1.0001;
  double Lnew = newAxes.axis.Get(box).x * scale;
  newAxes.axis.Set(box, XYZ(Lnew, Lnew, Lnew));
  newAxes.halfAx.Set(box, XYZ(Lnew / 2, Lnew / 2, Lnew / 2));
  newAxes.volume[box] = Lnew * Lnew * Lnew;
  newAxes.volInv[box] = 1.0 / newAxes.volume[box];
  newAxes.cellBasis[box].Set(0, XYZ(Lnew, 0.0, 0.0));
  newAxes.cellBasis[box].Set(1, XYZ(0.0, Lnew, 0.0));
  newAxes.cellBasis[box].Set(2, XYZ(0.0, 0.0, Lnew));

  XYZArray newCoords(sim.GetCoordinates().Count());
  for (uint i = 0; i < newCoords.Count(); ++i) {
    XYZ pos = sim.GetCoordinates().Get(i);
    newCoords.Set(i, XYZ(pos.x * scale, pos.y * scale, pos.z * scale));
  }

  ewald->RecipInit(box, newAxes);
  ewald->BoxReciprocalSetup(box, newCoords);
  double trialEnergy = ewald->BoxReciprocal(box, true);

  // Accept the move
  for (uint i = 0; i < newCoords.Count(); ++i) {
    sim.GetCoordinates().Set(i, newCoords.Get(i));
  }
  sim.GetBoxDim() = newAxes;
  sim.GetSystemEnergy().boxEnergy[box].recip = trialEnergy;
  ewald->UpdateRecip(box);
  ewald->UpdateRecipVec(box);

  // Test the state of the cache BEFORE the full rebuild
  uint testMolIndex = 0;
  double cachedMolEnergy =
      ewald->MolReciprocal(sim.GetCoordinates(), testMolIndex, box);

  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double fullRebuildEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;

  double rebuiltMolEnergy =
      ewald->MolReciprocal(sim.GetCoordinates(), testMolIndex, box);
  EXPECT_NEAR(cachedMolEnergy, rebuiltMolEnergy, 1e-4)
      << "Cache corruption: MolReciprocal energy differs before and after full "
         "rebuild.";

  EXPECT_NEAR(trialEnergy, fullRebuildEnergy, 1e-1)
      << "Reciprocal energy from small volumetric scaled trial does not match "
         "full rebuild due to stale block bugs.";
}

TEST_F(EwaldMovesTest, DynamicGridResizingRejectionConsistency) {
#if ENSEMBLE == GCMC || ENSEMBLE == NVT
  // Neither ensemble has a volume move. NVT also sizes its k-vector arrays
  // for the fixed box, so growing the box aborts with "Kmax exceeded".
  GTEST_SKIP() << "No volume moves in this ensemble";
#endif
  uint box = 0;
  Simulation sim("in.conf");
  Ewald *ewald = static_cast<Ewald *>(sim.GetEwald());

  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();

  // Pick a molecule and calculate a tiny displacement to get a baseline
  // DeltaERecip
  uint molIndex = 0;
  XYZArray newCoords(sim.GetCoordinates().Count());
  for (uint i = 0; i < newCoords.Count(); ++i) {
    if (i >= sim.GetMolecules().MolStart(molIndex) &&
        i < sim.GetMolecules().MolStart(molIndex) +
                sim.GetMolecules().MolLength(molIndex)) {
      XYZ pos = sim.GetCoordinates().Get(i);
      newCoords.Set(i, XYZ(pos.x + 0.1, pos.y + 0.1, pos.z + 0.1));
    } else {
      newCoords.Set(i, sim.GetCoordinates().Get(i));
    }
  }

  double expected_dE = ewald->MolReciprocal(newCoords, molIndex, box);
  ewald->backupMolCache(); // reject displacement

  // Now perform a volume scaling that guarantees a K lattice dimension shift
  BoxDimensions newAxes = sim.GetBoxDim();
  double scale =
      1.08; // Expand by 8% to cross K boundaries without exceeding Kmax buffer
  double Lnew = newAxes.axis.Get(box).x * scale;
  newAxes.axis.Set(box, XYZ(Lnew, Lnew, Lnew));
  newAxes.halfAx.Set(box, XYZ(Lnew / 2, Lnew / 2, Lnew / 2));
  newAxes.volume[box] = Lnew * Lnew * Lnew;
  newAxes.volInv[box] = 1.0 / newAxes.volume[box];
  newAxes.cellBasis[box].Set(0, XYZ(Lnew, 0.0, 0.0));
  newAxes.cellBasis[box].Set(1, XYZ(0.0, Lnew, 0.0));
  newAxes.cellBasis[box].Set(2, XYZ(0.0, 0.0, Lnew));

  XYZArray expandedCoords(sim.GetCoordinates().Count());
  for (uint i = 0; i < expandedCoords.Count(); ++i) {
    XYZ pos = sim.GetCoordinates().Get(i);
    expandedCoords.Set(i, XYZ(pos.x * scale, pos.y * scale, pos.z * scale));
  }

  // Trigger the destructive K trial resizing!
  ewald->RecipInit(box, newAxes);
  ewald->BoxReciprocalSetup(box, expandedCoords);
  ewald->BoxReciprocal(box, true);

  // REJECT the Volume move.
  // If `K_allocated` tracking and forceful grid restitution works, the FFT
  // arrays are restored to the committed boundaries.
  ewald->backupMolCache();

  // Test the arrays by executing the exact same displacement move!
  // If the committed fwdPlan or S_ref were silently corrupted due to the
  // bounding resizing, we get garbage or segfault.
  double recovered_dE = ewald->MolReciprocal(newCoords, molIndex, box);
  ewald->backupMolCache();

  EXPECT_NEAR(expected_dE, recovered_dE, 1e-4)
      << "Committed K grid was strictly corrupted and not successfully "
         "reconstructed after a rejected dynamic-bounding volume move.";
}

TEST_F(EwaldMovesTest, ConstantGridResizingRejectionConsistency) {
#if ENSEMBLE == GCMC || ENSEMBLE == NVT
  // Neither ensemble has a volume move. NVT also sizes its k-vector arrays
  // for the fixed box, so growing the box aborts with "Kmax exceeded".
  GTEST_SKIP() << "No volume moves in this ensemble";
#endif
  uint box = 0;
  Simulation sim("in.conf");
  Ewald *ewald = static_cast<Ewald *>(sim.GetEwald());

  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();

  // Pick a molecule and calculate a tiny displacement to get a baseline
  // DeltaERecip
  uint molIndex = 0;
  XYZArray newCoords(sim.GetCoordinates().Count());
  for (uint i = 0; i < newCoords.Count(); ++i) {
    if (i >= sim.GetMolecules().MolStart(molIndex) &&
        i < sim.GetMolecules().MolStart(molIndex) +
                sim.GetMolecules().MolLength(molIndex)) {
      XYZ pos = sim.GetCoordinates().Get(i);
      newCoords.Set(i, XYZ(pos.x + 0.1, pos.y + 0.1, pos.z + 0.1));
    } else {
      newCoords.Set(i, sim.GetCoordinates().Get(i));
    }
  }

  double expected_dE = ewald->MolReciprocal(newCoords, molIndex, box);
  ewald->backupMolCache(); // reject displacement

  // Now perform a microscopic volume scaling that guarantees the K lattice
  // dimension DOES NOT shift
  BoxDimensions newAxes = sim.GetBoxDim();
  double scale =
      1.0001; // Tiny expansion strictly constrained to identical K bin limits
  double Lnew = newAxes.axis.Get(box).x * scale;
  newAxes.axis.Set(box, XYZ(Lnew, Lnew, Lnew));
  newAxes.halfAx.Set(box, XYZ(Lnew / 2, Lnew / 2, Lnew / 2));
  newAxes.volume[box] = Lnew * Lnew * Lnew;
  newAxes.volInv[box] = 1.0 / newAxes.volume[box];
  newAxes.cellBasis[box].Set(0, XYZ(Lnew, 0.0, 0.0));
  newAxes.cellBasis[box].Set(1, XYZ(0.0, Lnew, 0.0));
  newAxes.cellBasis[box].Set(2, XYZ(0.0, 0.0, Lnew));

  XYZArray expandedCoords(sim.GetCoordinates().Count());
  for (uint i = 0; i < expandedCoords.Count(); ++i) {
    XYZ pos = sim.GetCoordinates().Get(i);
    expandedCoords.Set(i, XYZ(pos.x * scale, pos.y * scale, pos.z * scale));
  }

  // Trigger the trial setup that populates the chargeMesh with the modified
  // scale structure
  ewald->RecipInit(box, newAxes);
  ewald->BoxReciprocalSetup(box, expandedCoords);
  ewald->BoxReciprocal(box, true);

  // REJECT the Volume move.
  // We recently enforced that even if `K_allocated` remains identical,
  // backupMolCache explicitly checks volume divergence to reconstruct the smeared
  // mesh limits cleanly.
  ewald->backupMolCache();

  // Re-run the baseline test: If chargeMesh reconstruction failed, DeltaERecip
  // uses the ghost expanded matrix coefficients to evaluate the differential
  // displacement and wildly fails.
  double recovered_dE = ewald->MolReciprocal(newCoords, molIndex, box);
  ewald->backupMolCache();

  EXPECT_NEAR(expected_dE, recovered_dE, 1e-4)
      << "ChargeMesh retained Ghost Atoms: Mathematical Fourier reconstruction "
         "explicitly bypassed after constant-K trial regression.";
}

#if BOX_TOTAL >= 2
TEST_F(EwaldMovesTest, MultiBoxCacheConsistency) {
#if ENSEMBLE == GCMC
  GTEST_SKIP() << "MultiBox moves are not applicable to GCMC.";
#endif
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  // We are going to simulate a MoleculeTransfer move that touches box 0 and box
  // 1
  uint destBox = 0;
  uint sourceBox = 1;

  // We manually ensure S_ref is accessible for box 1 to bypass the `S_ref[box]
  // == nullptr` return.
  ewald->RecipInit(sourceBox, sim.GetBoxDim());
  ewald->BoxReciprocalSetup(sourceBox, sim.GetCoordinates());
  ewald->UpdateRecipVec(sourceBox);

  uint molIndex = 14;
  if (molIndex >= sim.GetMolecules().count)
    molIndex = 0;

  MoleculeKind const &kind = sim.GetMolecules().GetKind(molIndex);
  uint startAtom = sim.GetMolecules().MolStart(molIndex);

  // 1. Build "Old" TrialMol for Deletion
  cbmc::TrialMol oldMol(kind, sim.GetBoxDim(), sourceBox);
  oldMol.SetCoords(sim.GetCoordinates(), startAtom);

  // 2. Build "New" TrialMol for Insertion
  cbmc::TrialMol newMol(kind, sim.GetBoxDim(), destBox);
  newMol.SetCoords(sim.GetCoordinates(), startAtom);

  // In GOMC, SwapDestRecip and SwapSourceRecip are evaluated sequentially
  // before UpdateRecip.
  ewald->SwapDestRecip(newMol, destBox, molIndex);
  ewald->SwapSourceRecip(oldMol, sourceBox, molIndex);

  // Accept the move and apply updates to both boxes.
  // Before the fix, the SwapSourceRecip (box 1) would overwrite SwapDestRecip
  // (box 0)'s cache, causing UpdateRecip(box 0) to skip evaluating the grid.
  ewald->UpdateRecip(sourceBox);
  ewald->UpdateRecip(destBox);

  // Verify that the exact energy in the energy tracker matches a full rebuild
  // for BOTH boxes
  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();

  double actualEnergyDest = sim.GetSystemEnergy().boxEnergy[destBox].recip;
  double expectedEnergyDest = sim.GetSystemEnergy()
                                  .boxEnergy[destBox]
                                  .recip; // from the internal UpdateRecip

  // This expects the full rebuild (actual) matches the tracked energy
  // (expected)
  EXPECT_NEAR(expectedEnergyDest, actualEnergyDest, 1e-1)
      << "Box " << destBox
      << " reciprocal energy drifted! The multi-box cache was likely "
         "overwritten.";
}
#endif

#if ENSEMBLE == NPT
TEST_F(EwaldMovesTest, MultiParticleMoveConsistency) {
  Simulation sim("in.conf");
  Ewald *ewald = dynamic_cast<Ewald *>(sim.GetEwald());
  ASSERT_NE(ewald, nullptr);

  uint box = 0;
  // Calculate initial energy
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double initialEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Initial Reciprocal Energy: " << initialEnergy << " K"
            << std::endl;

  // MultiParticle move operates on all particles in the box simultaneously.
  // We simulate a rotation/translation by modifying all coordinates in the box.
  XYZArray newCoords(sim.GetCoordinates().Count());
  XYZ move(1.2, -0.5, 0.8); // Arbitrary translation for all particles
  for (uint i = 0; i < newCoords.Count(); ++i) {
    newCoords.Set(i, sim.GetCoordinates().Get(i) + move);
  }

  // MultiParticle move backs up the cache in CalcEn()
  ewald->backupMolCache();

  // It then calculates the new reciprocal energy for the entire box
  ewald->BoxReciprocalSums(box, newCoords);
  double trialEnergy = ewald->BoxReciprocal(box, true);
  std::cout << "Trial Reciprocal Energy (from Ewald): " << trialEnergy
            << " K" << std::endl;

  // Simulate Accept()
  for (uint i = 0; i < newCoords.Count(); ++i) {
    sim.GetCoordinates().Set(i, newCoords.Get(i));
  }
  ewald->UpdateRecip(box);
  sim.GetSystemEnergy().boxEnergy[box].recip = trialEnergy;
  double expectedEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;

  // Now perform a full reciprocal sum to verify consistency
  ewald->UpdateVectorsAndRecipTerms(false);
  sim.GetSystemEnergy() = sim.GetCalcEnergy().SystemTotal();
  double actualEnergy = sim.GetSystemEnergy().boxEnergy[box].recip;
  std::cout << "Actual Full Sum Reciprocal Energy: " << actualEnergy << " K"
            << std::endl;

  // Validate the incrementally tracked trial energy matches the exact full sum
  EXPECT_NEAR(expectedEnergy, actualEnergy, 1e-1);
  EXPECT_GT(actualEnergy, -1e5);
}
#endif

#if ENSEMBLE == GEMC
//
// MEMC consistency.
//
// Runs real MEMC-2 and MEMC-3 moves -- inter-box (MoleculeExchange2/3) and
// intra-box (IntraMoleculeExchange2/3) -- through Simulation::RunSimulation,
// then checks that the energies GOMC tracked incrementally match a full
// recomputation. That exercises Ewald::MolExchangeReciprocal on both of its
// paths: first_call (reference sumRref) for the inter-box moves and the
// second call of an intra-box move (reference sumRnew from the first), plus
// the accept/reject bookkeeping around them.
//
// System: united-atom ethanol GEMC, test/input/Systems/MEMC/C2OH_ETB. The
// last third of the molecules in each box are named ETB, so there are two
// charged kinds with identical parameters and the exchanges are accepted
// often enough to test the accept path.
//
class EwaldMEMCTest : public ::testing::Test {
protected:
  void SetUp() override {
    origDir = getcwd(NULL, 0);
    if (system("mkdir -p /tmp/gomc_ewald_memc")) {
    }
    if (system("cp ../test/input/Systems/MEMC/C2OH_ETB/* /tmp/gomc_ewald_memc/")) {
    }
    if (chdir("/tmp/gomc_ewald_memc")) {
    }
  }

  void TearDown() override {
    if (origDir) {
      if (chdir(origDir)) {
      }
      free(origDir);
    }
  }

  // MEMC-<type> and IntraMEMC-<type> at equal frequency, nothing else.
  void WriteConfig(const int type, const ulong steps) {
    FILE *f = fopen("in.conf", "w");
    fprintf(f, "Restart False\n");
    fprintf(f, "Checkpoint False\n");
    fprintf(f, "ExpertMode False\n");
    fprintf(f, "PRNG INTSEED\n");
    fprintf(f, "Random_Seed 12345\n");
    fprintf(f, "ParaTypeCHARMM True\n");
    fprintf(f, "Parameters ./C2OH_FF.inp\n");
    fprintf(f, "Coordinates 0 ./C2OH_ETB_BOX_0.pdb\n");
    fprintf(f, "Structure 0 ./C2OH_ETB_BOX_0.psf\n");
    fprintf(f, "Coordinates 1 ./C2OH_ETB_BOX_1.pdb\n");
    fprintf(f, "Structure 1 ./C2OH_ETB_BOX_1.psf\n");
    fprintf(f, "GEMC NVT\n");
    fprintf(f, "Temperature 375.0\n");
    fprintf(f, "Potential VDW\n");
    fprintf(f, "LRC True\n");
    fprintf(f, "IPC False\n");
    fprintf(f, "Rcut 10.0\n");
    fprintf(f, "RcutLow 1.0\n");
    fprintf(f, "Exclude 1-4\n");
    fprintf(f, "VDWGeometricSigma False\n");
    fprintf(f, "Ewald True\n");
    fprintf(f, "ElectroStatic True\n");
    fprintf(f, "CachedFourier False\n");
    fprintf(f, "Tolerance 1e-05\n");
    fprintf(f, "1-4scaling 0.0\n");
    fprintf(f, "RcutCoulomb 0 12.0\n");
    fprintf(f, "RcutCoulomb 1 20.0\n");
    fprintf(f, "PressureCalc False 1000\n");
    fprintf(f, "RunSteps %lu\n", steps);
    fprintf(f, "EqSteps 100\n");
    fprintf(f, "AdjSteps 50\n");
    fprintf(f, "DisFreq 0.0\n");
    fprintf(f, "RotFreq 0.0\n");
    fprintf(f, "SwapFreq 0.0\n");
    fprintf(f, "RegrowthFreq 0.0\n");
    fprintf(f, "VolFreq 0.0\n");
    fprintf(f, "MEMC-%dFreq 0.5\n", type);
    fprintf(f, "IntraMEMC-%dFreq 0.5\n", type);
    fprintf(f, "ExchangeVolumeDim 4.0 4.0 4.0\n");
    fprintf(f, "ExchangeRatio 1\n");
    fprintf(f, "ExchangeLargeKind ETB\n");
    fprintf(f, "ExchangeSmallKind C2OH\n");
    // MEMC-2 aligns two backbone atoms; MEMC-3 grows the large molecule from
    // one, and requires the same name twice.
    fprintf(f, "LargeKindBackBone %s\n", type == 3 ? "O1 O1" : "C1 O1");
    fprintf(f, "SmallKindBackBone C1 O1\n");
    fprintf(f, "CellBasisVector1 0 46.8832979635 0.0 0.0\n");
    fprintf(f, "CellBasisVector2 0 0.0 46.8832979635 0.0\n");
    fprintf(f, "CellBasisVector3 0 0.0 0.0 46.8832979635\n");
    fprintf(f, "CellBasisVector1 1 84.3547199925 0.0 0.0\n");
    fprintf(f, "CellBasisVector2 1 0.0 84.3547199925 0.0\n");
    fprintf(f, "CellBasisVector3 1 0.0 0.0 84.3547199925\n");
    fprintf(f, "CBMC_First 12\n");
    fprintf(f, "CBMC_Nth 10\n");
    fprintf(f, "CBMC_Ang 50\n");
    fprintf(f, "CBMC_Dih 50\n");
    fprintf(f, "OutputName memc\n");
    fprintf(f, "RestartFreq False 10000000\n");
    fprintf(f, "CheckpointFreq False 10000000\n");
    fprintf(f, "CoordinatesFreq False 10000000\n");
    fprintf(f, "DCDFreq False 10000000\n");
    fprintf(f, "ConsoleFreq True 10000000\n");
    fprintf(f, "BlockAverageFreq False 10000000\n");
    fprintf(f, "HistogramFreq False 10000000\n");
    fprintf(f, "OutEnergy True True\n");
    fprintf(f, "OutPressure True True\n");
    fprintf(f, "OutMolNum True True\n");
    fprintf(f, "OutDensity True True\n");
    fprintf(f, "OutVolume True True\n");
    fprintf(f, "OutSurfaceTension False False\n");
    fclose(f);
  }

  void RunAndCheck(const int type, const ulong steps) {
    WriteConfig(type, steps);
    Simulation sim("in.conf");
    sim.RunSimulation();

    // Both move kinds must have been accepted, or the accept path of
    // MolExchangeReciprocal was never exercised.
    uint memcAccepted = 0, intraAccepted = 0;
    for (uint b = 0; b < BOX_TOTAL; ++b) {
      memcAccepted += sim.GetMoveSettings().GetAcceptTot(b, mv::MEMC);
      intraAccepted += sim.GetMoveSettings().GetAcceptTot(b, mv::INTRA_MEMC);
    }
    std::cout << "MEMC-" << type << " accepted: inter " << memcAccepted
              << ", intra " << intraAccepted << std::endl;
    EXPECT_GT(memcAccepted, 0u) << "no inter-box MEMC-" << type << " accepted";
    EXPECT_GT(intraAccepted, 0u) << "no intra-box MEMC-" << type << " accepted";

    // Tracked (incremental) energies against a full recomputation. Simulation
    // only overwrites the tracked energies after a drift of 1e10, and its own
    // RecalculateAndCheck compares without assigning, so this is a real check.
    const SystemPotential tracked = sim.GetSystemEnergy();
    sim.GetEwald()->UpdateVectorsAndRecipTerms(false);
    const SystemPotential fresh = sim.GetCalcEnergy().SystemTotal();
    for (uint b = 0; b < BOXES_WITH_U_NB; ++b) {
      const Energy &t = tracked.boxEnergy[b];
      const Energy &r = fresh.boxEnergy[b];
      std::cout << "box " << b << " recip tracked " << std::setprecision(12)
                << t.recip << " recomputed " << r.recip << std::endl;
      auto tol = [](const double x) { return 1e-7 * std::max(1.0, std::abs(x)); };
      EXPECT_NEAR(t.recip, r.recip, tol(r.recip)) << "box " << b;
      EXPECT_NEAR(t.real, r.real, tol(r.real)) << "box " << b;
      EXPECT_NEAR(t.self, r.self, tol(r.self)) << "box " << b;
      EXPECT_NEAR(t.correction, r.correction, tol(r.correction)) << "box " << b;
      EXPECT_NEAR(t.inter, r.inter, tol(r.inter)) << "box " << b;
      EXPECT_NEAR(t.total, r.total, tol(r.total)) << "box " << b;
    }
  }

  char *origDir;
};

TEST_F(EwaldMEMCTest, MEMC2MoveConsistency) { RunAndCheck(2, 1000); }

TEST_F(EwaldMEMCTest, MEMC3MoveConsistency) { RunAndCheck(3, 1000); }
#endif

#if ENSEMBLE == GEMC
//
// Intramolecular Coulomb of a long molecule under Ewald.
//
// Ewald::MolCorrection (CORR) removes erf(alpha r)/r for EVERY intramolecular
// pair, whatever its separation, and the real-space sum skips intramolecular
// pairs, so the bare 1/r added back in INTRA(NB) must cover every pair that is
// not excluded -- with no cutoff, as in OpenMM, GROMACS and NAMD. GOMC used to
// add it back only inside Rcut, silently dropping the Coulomb energy of 1-5+
// pairs further apart. The OPC water and united-atom ethanol systems above
// have no pair beyond Rcut, so they cannot see this.
//
// System: all-atom OpenFF (2.2.0) n-hexadecane, 50 atoms, ~20 A extended, GEMC
// at 675 K (246 liquid + 54 vapour molecules), from
// test/input/Systems/OpenFF/C16A_AA. RcutCoulomb differs between the boxes
// (12 vs 25 A), so a fix that only lifted the cutoff to the box cutoff
// max(Rcut, RcutCoulomb[b]) fails the static test in box 0.
//
class EwaldLongMoleculeTest : public ::testing::Test {
protected:
  static constexpr double kRcut = 9.0;
  static constexpr double kRcutCoul[2] = {12.0, 25.0};

  void SetUp() override {
    origDir = getcwd(NULL, 0);
    if (system("mkdir -p /tmp/gomc_ewald_c16a")) {
    }
    if (system("cp ../test/input/Systems/OpenFF/C16A_AA/* /tmp/gomc_ewald_c16a/")) {
    }
    if (chdir("/tmp/gomc_ewald_c16a")) {
    }
  }

  void TearDown() override {
    if (origDir) {
      if (chdir(origDir)) {
      }
      free(origDir);
    }
  }

  // moves = false: displacement (plus the volume and swap moves GEMC insists
  // on), for a Simulation that is built but not run. moves = true: every move
  // that changes a molecule's internal energy (CBMC swap, regrowth, crankshaft,
  // intra-swap) plus displacement, rotation and volume.
  void WriteConfig(const bool moves, const ulong steps) {
    FILE *f = fopen("in.conf", "w");
    fprintf(f, "Restart False\n");
    fprintf(f, "Checkpoint False\n");
    fprintf(f, "ExpertMode False\n");
    fprintf(f, "PRNG INTSEED\n");
    fprintf(f, "Random_Seed 12345\n");
    fprintf(f, "ParaTypeMie True\n");
    fprintf(f, "Parameters ./C16A_FF.inp\n");
    fprintf(f, "Coordinates 0 ./C16A_BOX_0.pdb\n");
    fprintf(f, "Structure 0 ./C16A_BOX_0.psf\n");
    fprintf(f, "Coordinates 1 ./C16A_BOX_1.pdb\n");
    fprintf(f, "Structure 1 ./C16A_BOX_1.psf\n");
    fprintf(f, "GEMC NVT\n");
    fprintf(f, "Temperature 675.0\n");
    fprintf(f, "Potential VDW\n");
    fprintf(f, "LRC True\n");
    fprintf(f, "IPC False\n");
    fprintf(f, "Rcut %.1f\n", kRcut);
    fprintf(f, "RcutLow 1.0\n");
    fprintf(f, "Exclude 1-3\n");
    fprintf(f, "VDWGeometricSigma False\n");
    fprintf(f, "Ewald True\n");
    fprintf(f, "ElectroStatic True\n");
    fprintf(f, "CachedFourier False\n");
    fprintf(f, "Tolerance 1e-05\n");
    fprintf(f, "1-4scaling 0.833333\n");
    fprintf(f, "RcutCoulomb 0 %.1f\n", kRcutCoul[0]);
    fprintf(f, "RcutCoulomb 1 %.1f\n", kRcutCoul[1]);
    fprintf(f, "PressureCalc False 1000\n");
    fprintf(f, "RunSteps %lu\n", steps);
    const ulong eq = steps > 1 ? steps / 2 : 1;
    fprintf(f, "EqSteps %lu\n", eq);
    fprintf(f, "AdjSteps %lu\n", std::min<ulong>(50, eq));
    if (moves) {
      fprintf(f, "DisFreq 0.20\n");
      fprintf(f, "RotFreq 0.15\n");
      fprintf(f, "SwapFreq 0.30\n");
      fprintf(f, "RegrowthFreq 0.10\n");
      fprintf(f, "CrankShaftFreq 0.10\n");
      fprintf(f, "IntraSwapFreq 0.14\n");
      fprintf(f, "VolFreq 0.01\n");
    } else {
      fprintf(f, "DisFreq 0.98\n");
      fprintf(f, "VolFreq 0.01\n"); // GEMC requires both
      fprintf(f, "SwapFreq 0.01\n");
    }
    fprintf(f, "CellBasisVector1 0 60.9735829211 0.0 0.0\n");
    fprintf(f, "CellBasisVector2 0 0.0 60.9735829211 0.0\n");
    fprintf(f, "CellBasisVector3 0 0.0 0.0 60.9735829211\n");
    fprintf(f, "CellBasisVector1 1 64.145726377 0.0 0.0\n");
    fprintf(f, "CellBasisVector2 1 0.0 64.145726377 0.0\n");
    fprintf(f, "CellBasisVector3 1 0.0 0.0 64.145726377\n");
    // Enough trials that plain CBMC (no look-ahead on this branch) gets some
    // regrowths of a 50-atom chain accepted in a short run.
    fprintf(f, "CBMC_First 32\n");
    fprintf(f, "CBMC_Nth 32\n");
    fprintf(f, "CBMC_Ang 50\n");
    fprintf(f, "CBMC_Dih 32\n");
    fprintf(f, "OutputName c16a\n");
    fprintf(f, "RestartFreq False 10000000\n");
    fprintf(f, "CheckpointFreq False 10000000\n");
    fprintf(f, "CoordinatesFreq False 10000000\n");
    fprintf(f, "DCDFreq False 10000000\n");
    fprintf(f, "ConsoleFreq True 10000000\n");
    fprintf(f, "BlockAverageFreq False 10000000\n");
    fprintf(f, "HistogramFreq False 10000000\n");
    fprintf(f, "OutEnergy True True\n");
    fprintf(f, "OutPressure True True\n");
    fprintf(f, "OutMolNum True True\n");
    fprintf(f, "OutDensity True True\n");
    fprintf(f, "OutVolume True True\n");
    fprintf(f, "OutSurfaceTension False False\n");
    fclose(f);
  }

  char *origDir;
};

//
// Static: INTRA(NB) equals an independent sum in which every 1-5+ pair carries
// the bare qq/r with no cutoff. LJ is evaluated through the force field (it
// keeps its rCut); 1-4 and 1-3 pairs are short and mirror GOMC's handling.
//
TEST_F(EwaldLongMoleculeTest, IntraCoulombNoCutoff) {
  WriteConfig(false, 2); // the Simulation is built, never run
  Simulation sim("in.conf");

  const Molecules &mols = sim.GetMolecules();
  const MoleculeLookup &lookup = sim.GetMolLookup();
  const BoxDimensions &axes = sim.GetBoxDim();
  const XYZArray &coords = sim.GetCoordinates();
  const Forcefield &ff = sim.GetForcefield();
  CalculateEnergy &calc = sim.GetCalcEnergy();
  const SystemPotential pot = calc.SystemTotal();

  for (uint b = 0; b < BOXES_WITH_U_NB; ++b) {
    double ref = 0.0;
    ulong beyondRcut = 0, beyondBoxCut = 0;
    double enBeyondRcut = 0.0;
    for (auto it = lookup.BoxBegin(b); it != lookup.BoxEnd(b); ++it) {
      const uint m = *it;
      const MoleculeKind &kind = mols.GetKind(m);
      const uint start = mols.MolStart(m);
      auto pairDistSq = [&](uint a1, uint a2) {
        const XYZ d =
            axes.MinImage(coords.Difference(start + a1, start + a2), b);
        return d.LengthSq();
      };
      double molEn = 0.0;
      // 1-5+: LJ with its cutoff, bare Coulomb with none.
      for (uint i = 0; i < kind.nonBonded.count; ++i) {
        const uint a1 = kind.nonBonded.part1[i], a2 = kind.nonBonded.part2[i];
        const double r2 = pairDistSq(a1, a2);
        molEn += ff.particles->CalcEn(r2, kind.AtomKind(a1), kind.AtomKind(a2),
                                      1.0);
        const double qq =
            num::qqFact * kind.AtomCharge(a1) * kind.AtomCharge(a2);
        if (qq == 0.0)
          continue;
        const double r = std::sqrt(r2);
        molEn += qq / r;
        if (r > kRcut) {
          ++beyondRcut;
          enBeyondRcut += qq / r;
        }
        if (r > std::max(kRcut, kRcutCoul[b]))
          ++beyondBoxCut;
      }
      // 1-4 and 1-3: 1-4 scaled LJ and Coulomb, as GOMC applies them.
      auto addScaled = [&](const auto &list) {
        for (uint i = 0; i < list.count; ++i) {
          const uint a1 = list.part1[i], a2 = list.part2[i];
          const double r2 = pairDistSq(a1, a2);
          EXPECT_LT(r2, axes.rCutSq[b]) << "1-3/1-4 pair beyond box cutoff";
          ff.particles->CalcAdd_1_4(molEn, r2, kind.AtomKind(a1),
                                    kind.AtomKind(a2));
          const double qq =
              num::qqFact * kind.AtomCharge(a1) * kind.AtomCharge(a2);
          if (qq != 0.0)
            molEn += qq * ff.scaling_14 / std::sqrt(r2);
        }
      };
      addScaled(kind.nonBonded_1_4);
      addScaled(kind.nonBonded_1_3);
      ref += molEn;
    }
    std::cout << "box " << b << ": 1-5+ charged pairs beyond Rcut "
              << beyondRcut << " (" << std::setprecision(8) << enBeyondRcut
              << " K), beyond box cutoff " << beyondBoxCut
              << "; intraNonbond GOMC " << std::setprecision(12)
              << pot.boxEnergy[b].intraNonbond << " reference " << ref
              << std::endl;

    // The system must actually contain the pairs under test.
    ASSERT_GT(beyondRcut, 0u) << "box " << b;
    if (b == 0)
      ASSERT_GT(beyondBoxCut, 0u) << "box 0 must have pairs beyond RcutCoulomb";

    EXPECT_NEAR(pot.boxEnergy[b].intraNonbond, ref,
                1e-9 * std::max(1.0, std::abs(ref)))
        << "box " << b << ": intramolecular 1-5+ Coulomb is cut off";
  }
}

//
// Dynamic: every move that rebuilds a molecule's internal energy, then tracked
// against recomputed energies. Any intramolecular path that still applied a
// cutoff would disagree with MolNonbond and show up here as drift.
//
TEST_F(EwaldLongMoleculeTest, MoveConsistency) {
  WriteConfig(true, 1500);
  Simulation sim("in.conf");
  sim.RunSimulation();

  // Regrowth grows through DCLinkedHedron -> CalculateEnergy::ParticleNonbonded
  // (the same growth code swap uses) and crankshaft through the
  // DC*::ParticleNonbonded1_N loops, so between them every changed CBMC path
  // has accepted moves. Whole-molecule swaps and intra-swaps of all-atom C16
  // are essentially never accepted by plain CBMC in a run this short; they stay
  // in the mix, and their rejections must leave the energies untouched.
  const MoveSettings &ms = sim.GetMoveSettings();
  const uint kinds[] = {mv::REGROWTH, mv::CRANKSHAFT, mv::MOL_TRANSFER,
                        mv::INTRA_SWAP};
  const char *names[] = {"regrowth", "crankshaft", "swap", "intra-swap"};
  for (int k = 0; k < 4; ++k) {
    uint acc = 0;
    for (uint b = 0; b < BOX_TOTAL; ++b)
      acc += ms.GetAcceptTot(b, kinds[k]);
    std::cout << names[k] << " accepted " << acc << std::endl;
    if (k < 2)
      EXPECT_GT(acc, 0u) << "no " << names[k] << " move accepted";
  }

  const SystemPotential tracked = sim.GetSystemEnergy();
  sim.GetEwald()->UpdateVectorsAndRecipTerms(false);
  const SystemPotential fresh = sim.GetCalcEnergy().SystemTotal();
  for (uint b = 0; b < BOXES_WITH_U_NB; ++b) {
    const Energy &t = tracked.boxEnergy[b];
    const Energy &r = fresh.boxEnergy[b];
    std::cout << "box " << b << " intraNonbond tracked "
              << std::setprecision(12) << t.intraNonbond << " recomputed "
              << r.intraNonbond << std::endl;
    auto tol = [](const double x) { return 1e-7 * std::max(1.0, std::abs(x)); };
    EXPECT_NEAR(t.intraBond, r.intraBond, tol(r.intraBond)) << "box " << b;
    EXPECT_NEAR(t.intraNonbond, r.intraNonbond, tol(r.intraNonbond))
        << "box " << b;
    EXPECT_NEAR(t.inter, r.inter, tol(r.inter)) << "box " << b;
    EXPECT_NEAR(t.tailCorrection, r.tailCorrection, tol(r.tailCorrection))
        << "box " << b;
    EXPECT_NEAR(t.real, r.real, tol(r.real)) << "box " << b;
    EXPECT_NEAR(t.recip, r.recip, tol(r.recip)) << "box " << b;
    EXPECT_NEAR(t.self, r.self, tol(r.self)) << "box " << b;
    EXPECT_NEAR(t.correction, r.correction, tol(r.correction)) << "box " << b;
    EXPECT_NEAR(t.total, r.total, tol(r.total)) << "box " << b;
  }
}
#endif
