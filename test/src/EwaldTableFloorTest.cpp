/******************************************************************************
GPU OPTIMIZED MONTE CARLO (GOMC) Copyright (C) GOMC Group
A copy of the MIT License can be found in License.txt with this program or at
<https://opensource.org/licenses/MIT>.
******************************************************************************/
//
// Pairs below the real-space table's floor must not reach the unchecked lookup.
//
// The tabulated Ewald real-space kernel (EwaldRealTable) covers distSq in
// [max(RcutLow^2, 0.25), RcutCoulomb^2). The pair loops in BoxInterTemplate
// compact each chunk's survivors and raise `tabBad` when any Coulomb survivor
// falls outside that window; only a chunk with tabBad clear may use the
// unchecked lookup, which does no range test and, below the floor, indexes
// before the start of the table.
//
// Before 48ff406e the cell-list path of BoxInterTemplate set tabBad only in
// its scalar remainder loop, not in the AVX-512 compress loop, so on an
// AVX-512 build a sub-floor pair that landed in the vector part of a chunk was
// evaluated with an out-of-bounds read instead of the exact erfc fallback.
//
// The test builds a configuration with many intermolecular charged pairs well
// inside the floor (two overlapping water molecules, 0.3 A apart, repeated
// across the box), and requires the tabulated real-space energy to agree with
// the same configuration evaluated with EwaldTabulateRealSpace off. Overlaps
// like this only arise in a hand-built or damaged initial configuration --
// moves reject them -- which is why the production runs never hit the bug.
//
// Two cutoffs, one per code path in BoxInterTemplate:
//   RcutCoulomb  8 A: 33/8  -> 4 cells per side, cell-list path
//   RcutCoulomb 12 A: 33/12 -> 2 cells per side, whole-box path
//
// It only detects the original bug on a build where GOMC_HAVE_COMPRESS is
// defined (-march with AVX-512F and AVX-512VL); elsewhere only the scalar loop
// runs, and it was always correct.
//
#include "Simulation.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <unistd.h>
#include <vector>

namespace {

const char *const kWorkDir = "/tmp/gomc_ewald_table_floor";
const char *const kSrcDir = "../test/input/Systems/OPC/GEMC/bench/1K/";
const double kBoxLen = 33.0;
const int kAtomsPerMol = 4; // OPC: O, H, H, M
const int kOverlapPairs = 50;
const double kOffset = 0.3; // A; distSq 0.09 against a floor of 0.49

// Copy initial_box_0.pdb, placing molecule a+1 on top of molecule a, shifted
// by kOffset along x, for kOverlapPairs values of a spread evenly over the
// molecule indices. Every atom of the moved molecule is then 0.3 A from its
// counterpart, so each charged site pair (H-H, H-M, M-M) is an intermolecular
// Coulomb pair below the table floor.
//
// The spread matters. A cell's atoms are visited in reverse index order (the
// cell list is built by head insertion), so overlapping only the
// lowest-numbered molecules puts every sub-floor pair at the end of its
// candidate range -- in the scalar remainder of pass 2, which always set
// tabBad -- and the test then passes on the buggy code. Pairs taken from
// across the index range land at every position within a range, most of them
// in the vector loop.
bool WriteOverlappedPdb(const std::string &in, const std::string &out) {
  std::ifstream src(in);
  if (!src)
    return false;
  std::vector<std::string> lines;
  std::vector<size_t> atomLine; // index into lines of each ATOM record
  std::string line;
  while (std::getline(src, line)) {
    if (line.compare(0, 4, "ATOM") == 0)
      atomLine.push_back(lines.size());
    lines.push_back(line);
  }
  const int nMol = (int)atomLine.size() / kAtomsPerMol;
  const int stride = nMol / kOverlapPairs;
  if (stride < 2)
    return false;

  auto coord = [&](size_t a, int c) {
    return std::stod(lines[atomLine[a]].substr(30 + 8 * c, 8));
  };
  auto setCoord = [&](size_t a, double x, double y, double z) {
    char buf[32];
    snprintf(buf, sizeof buf, "%8.3f%8.3f%8.3f", x, y, z);
    lines[atomLine[a]].replace(30, 24, buf);
  };

  for (int k = 0; k < kOverlapPairs; ++k) {
    const size_t a0 = (size_t)(k * stride) * kAtomsPerMol;
    const size_t b0 = a0 + kAtomsPerMol;
    // Shift away from whichever face is nearer, so the copy stays in the box.
    double maxX = 0.0;
    for (int i = 0; i < kAtomsPerMol; ++i)
      maxX = std::max(maxX, coord(a0 + i, 0));
    const double dx = (maxX + kOffset < kBoxLen) ? kOffset : -kOffset;
    for (int i = 0; i < kAtomsPerMol; ++i)
      setCoord(b0 + i, coord(a0 + i, 0) + dx, coord(a0 + i, 1),
               coord(a0 + i, 2));
  }

  std::ofstream dst(out);
  for (const std::string &l : lines)
    dst << l << '\n';
  return (bool)dst;
}

void WriteConfig(const std::string &path, double rCutCoulomb, bool tabulate) {
  FILE *f = fopen(path.c_str(), "w");
  fprintf(f, "Restart False\n");
  fprintf(f, "Checkpoint False\n");
  fprintf(f, "ExpertMode False\n");
  fprintf(f, "PRNG INTSEED\n");
  fprintf(f, "Random_Seed 12345\n");
  fprintf(f, "ParaTypeCHARMM True\n");
  fprintf(f, "Parameters ./OPC_FF.inp\n");
  fprintf(f, "Coordinates 0 ./overlap_box_0.pdb\n");
  fprintf(f, "Structure 0 ./initial_box_0.psf\n");
  fprintf(f, "Temperature 300.0\n");
  fprintf(f, "Potential VDW\n");
  fprintf(f, "LRC True\n");
  fprintf(f, "IPC False\n");
  fprintf(f, "Rcut 8.0\n");
  fprintf(f, "RcutLow 0.7\n");
  fprintf(f, "RcutCoulomb 0 %.1f\n", rCutCoulomb);
  fprintf(f, "Exclude 1-4\n");
  fprintf(f, "Ewald True\n");
  fprintf(f, "EwaldTabulateRealSpace %s\n", tabulate ? "True" : "False");
  fprintf(f, "CachedFourier False\n");
  fprintf(f, "ElectroStatic True\n");
  fprintf(f, "Tolerance 1e-05\n");
  fprintf(f, "1-4scaling 0.0\n");
  fprintf(f, "PressureCalc False 10000000\n");
  fprintf(f, "RunSteps 2\n");
  fprintf(f, "EqSteps 1\n");
  fprintf(f, "AdjSteps 1\n");
  fprintf(f, "DisFreq 0.50\n");
  fprintf(f, "RotFreq 0.50\n");
  fprintf(f, "CellBasisVector1 0 %.1f 0.0 0.0\n", kBoxLen);
  fprintf(f, "CellBasisVector2 0 0.0 %.1f 0.0\n", kBoxLen);
  fprintf(f, "CellBasisVector3 0 0.0 0.0 %.1f\n", kBoxLen);
  fprintf(f, "CBMC_First 12\n");
  fprintf(f, "CBMC_Nth 10\n");
  fprintf(f, "CBMC_Ang 50\n");
  fprintf(f, "CBMC_Dih 50\n");
  fprintf(f, "OutputName table_floor\n");
  fprintf(f, "RestartFreq False 10000000\n");
  fprintf(f, "CheckpointFreq False 10000000\n");
  fprintf(f, "CoordinatesFreq False 10000000\n");
  fprintf(f, "DCDFreq False 10000000\n");
  fprintf(f, "ConsoleFreq True 1\n");
  fprintf(f, "BlockAverageFreq False 10000000\n");
  fprintf(f, "HistogramFreq False 10000000\n");
  fprintf(f, "OutEnergy True True\n");
  fprintf(f, "OutPressure False False\n");
  fprintf(f, "OutMolNum True True\n");
  fprintf(f, "OutDensity True True\n");
  fprintf(f, "OutVolume True True\n");
  fprintf(f, "OutSurfaceTension False False\n");
  fclose(f);
}

// Real-space energy of box 0 from a fresh full evaluation.
double BoxRealEnergy(const char *conf) {
  Simulation sim(conf);
  return sim.GetCalcEnergy().SystemTotal().boxEnergy[0].real;
}

} // namespace

class EwaldTableFloorTest : public ::testing::TestWithParam<double> {
protected:
  void SetUp() override {
#if ENSEMBLE != NVT
    GTEST_SKIP() << "Single-box configuration; run under the NVT build.";
#endif
    origDir = getcwd(NULL, 0);
    const std::string mk = std::string("mkdir -p ") + kWorkDir;
    ASSERT_EQ(system(mk.c_str()), 0);
    const std::string cp = std::string("cp ") + kSrcDir + "OPC_FF.inp " +
                           kSrcDir + "initial_box_0.psf " + kWorkDir;
    ASSERT_EQ(system(cp.c_str()), 0);
    ASSERT_TRUE(WriteOverlappedPdb(std::string(kSrcDir) + "initial_box_0.pdb",
                                   std::string(kWorkDir) +
                                       "/overlap_box_0.pdb"));
    ASSERT_EQ(chdir(kWorkDir), 0);
  }

  void TearDown() override {
    if (origDir) {
      if (chdir(origDir)) {
      }
      free(origDir);
      origDir = nullptr;
    }
  }

  char *origDir = nullptr;
};

TEST_P(EwaldTableFloorTest, SubFloorPairsUseExactKernel) {
  const double rCutCoulomb = GetParam();
  WriteConfig("tab.conf", rCutCoulomb, /*tabulate=*/true);
  WriteConfig("exact.conf", rCutCoulomb, /*tabulate=*/false);

  const double realTab = BoxRealEnergy("tab.conf");
  const double realExact = BoxRealEnergy("exact.conf");
  std::printf("RcutCoulomb %.1f: real (tabulated) = %.10e, real (exact) = "
              "%.10e, diff = %.3e\n",
              rCutCoulomb, realTab, realExact, realTab - realExact);

  ASSERT_TRUE(std::isfinite(realTab));
  ASSERT_TRUE(std::isfinite(realExact));
  // The table's own error is ~2e-7 relative per pair (EwaldRealTable.h), well
  // under 1e-6 of the box total. One sub-floor pair evaluated through the
  // unchecked lookup is off by O(1e5) K.
  EXPECT_NEAR(realTab, realExact, 1e-6 * std::fabs(realExact));
}

INSTANTIATE_TEST_SUITE_P(CellListAndWholeBox, EwaldTableFloorTest,
                         ::testing::Values(8.0, 12.0),
                         [](const ::testing::TestParamInfo<double> &info) {
                           return info.param < 10.0 ? std::string("CellList")
                                                    : std::string("WholeBox");
                         });
