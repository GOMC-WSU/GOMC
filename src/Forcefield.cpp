/******************************************************************************
GPU OPTIMIZED MONTE CARLO (GOMC) Copyright (C) GOMC Group
A copy of the MIT License can be found in License.txt with this program or at
<https://opensource.org/licenses/MIT>.
******************************************************************************/
#include "Forcefield.h" //Header spec.
// Setup partner classes
#include "FFExp6.h"
#include "FFShift.h"
#include "FFVdwStd.h"
#include "FFSwitch.h"
#include "FFSwitchMartini.h"
#include "FFTabulated.h"
#include "Setup.h"

Forcefield::Forcefield()
    : useLRC{}, useIPC{}, T_in_K{}, beta{}, rCut{}, rCutSq{}, rCutLow{},
      rCutLowSq{}, rCutCoulomb{{}}, rCutCoulombSq{{}}, alpha{{}}, alphaSq{{}},
      recip_rcut{{}}, recip_rcut_Sq{{}}, tolerance{}, rswitch{}, dielectric{},
      scaling_14{}, sc_alpha{}, sc_sigma{}, sc_sigma_6{}, electrostatic{},
      ewald{}, vdwGeometricSigma{}, isMartini{}, exp6{}, freeEnergy{},
      sc_coul{}, vdwKind{}, exckind{}, sc_power{}, isCHARMM{} {
  particles = nullptr;
  angles = nullptr;
  OneThree = false; // default behavior is to turn off 1-3 interaction
  OneFour = true;   // to turn on 1-4 interaction
  OneN = true;      // and turn on 1-n interaction
#if ENSEMBLE == GCMC
  isFugacity = false;
#endif
}

Forcefield::~Forcefield() {
  delete particles;
  delete angles;
}

void Forcefield::Init(const Setup &set) {
  InitBasicVals(set.config.sys, set.config.in.ffKind);
  // Store tabulated potential file name if available
  if (set.config.in.files.tabulated_potential.size() > 0) {
    tabulatedPotentialFile = set.config.in.files.tabulated_potential[0].name;
  }
  // Store interpolation type for tabulated potential
  interpolationType = set.config.sys.ff.interpolationType;

  // If using tabulated potentials, pass the NBtable data to particles->Init()
  if (vdwKind == set.config.sys.ff.VDW_TABULATED_KIND) {
    FF_TABULATED *tabParticles = dynamic_cast<FF_TABULATED *>(particles);
    if (tabParticles) {
      // Initialize with NBtable data available
      tabParticles->InitWithNBtable(set.ff.mie, set.ff.nbfix, set.ff.nbtable);
    }
  } else {
    // For non-tabulated forcefields, use regular Init
    particles->Init(set.ff.mie, set.ff.nbfix);
  }

  bonds.Init(set.ff.bond);
  angles->Init(set.ff.angle);
  dihedrals.Init(set.ff.dih);
}

void Forcefield::InitBasicVals(config_setup::SystemVals const &val,
                               config_setup::FFKind const &ffKind) {
  useLRC = val.ff.doTailCorr;
  useIPC = val.ff.doImpulsePressureCorr;
  T_in_K = val.T.inKelvin;
  rCut = val.ff.cutoff;
  rCutSq = rCut * rCut;
  rCutLow = val.ff.cutoffLow;
  rCutLowSq = rCutLow * rCutLow;
  scaling_14 = val.elect.oneFourScale;
  beta = 1 / T_in_K;

  vdwKind = val.ff.VDW_KIND;
  exckind = val.exclude.EXCLUDE_KIND;
  freeEnergy = val.freeEn.enable;

  electrostatic = val.elect.enable;
  ewald = val.elect.ewald;
  tolerance = val.elect.tolerance;
  rswitch = val.ff.rswitch;
  dielectric = val.elect.dielectric;

  if (val.freeEn.enable) {
    sc_alpha = val.freeEn.scaleAlpha;
    sc_sigma = val.freeEn.scaleSigma;
    sc_power = val.freeEn.scalePower;
    sc_coul = val.freeEn.scaleCoulomb;
  } else if (val.neMTMCVal.enable) {
    sc_alpha = val.neMTMCVal.scaleAlpha;
    sc_sigma = val.neMTMCVal.scaleSigma;
    sc_power = val.neMTMCVal.scalePower;
    sc_coul = val.neMTMCVal.scaleCoulomb;
  } else {
    sc_alpha = 0.0;
    sc_sigma = 0.0;
    sc_power = 0;
    sc_coul = false;
  }
  sc_sigma_6 = pow(sc_sigma, 6.0);

  for (uint b = 0; b < BOX_TOTAL; b++) {
    rCutCoulomb[b] = val.elect.cutoffCoulomb[b];
    rCutCoulombSq[b] = rCutCoulomb[b] * rCutCoulomb[b];
    alpha[b] = sqrt(-log(tolerance)) / rCutCoulomb[b];
    alphaSq[b] = alpha[b] * alpha[b];
    recip_rcut[b] = -2.0 * log(tolerance) / rCutCoulomb[b];
    recip_rcut_Sq[b] = recip_rcut[b] * recip_rcut[b];
  }

  // alpha and the Coulomb cutoff are fixed for the run, so the real-space
  // kernels can be tabulated once here. Boxes whose Coulomb cutoff makes the
  // table too large to stay cache-resident keep the standard erfc; see
  // EwaldRealTable::MaxCutoff.
  if (ewald && val.elect.tabulateRealSpace) {
    realTable.Init(alpha, rCutCoulombSq, rCutLowSq);
  } else if (ewald) {
    printf("%-40s %-s \n", "Info: Tabulated Ewald real space", "Inactive");
  }

  vdwGeometricSigma = val.ff.vdwGeometricSigma;
  isMartini = ffKind.isMARTINI;
  exp6 = (vdwKind == val.ff.VDW_EXP6_KIND);
  isCHARMM = ffKind.isCHARMM;

#if ENSEMBLE == GCMC
  isFugacity = val.chemPot.isFugacity;
#endif

  if (vdwKind == val.ff.VDW_STD_KIND)
    particles = new FF_VDW_STD(*this);
  else if (vdwKind == val.ff.VDW_EXP6_KIND)
    particles = new FF_EXP6(*this);
  else if (vdwKind == val.ff.VDW_SHIFT_KIND)
    particles = new FF_SHIFT(*this);
  else if (vdwKind == val.ff.VDW_TABULATED_KIND)
    particles = new FF_TABULATED(*this);
  else if (vdwKind == val.ff.VDW_SWITCH_KIND && ffKind.isMARTINI)
    particles = new FF_SWITCH_MARTINI(*this);
  else if (vdwKind == val.ff.VDW_SWITCH_KIND && !ffKind.isMARTINI)
    particles = new FF_SWITCH(*this);
  else {
    std::cout << "Undefined Potential Type detected!\n"
              << "Exiting!\n";
    exit(EXIT_FAILURE);
  }

  if (ffKind.isMARTINI)
    angles = new FFAngleMartini();
  else
    angles = new FFAngles();

  // Define type of interaction to be included. ex. 1-3, 1-4 and more
  if (exckind == val.exclude.EXC_ONETWO_KIND) {
    OneThree = true, OneFour = true, OneN = true;
  } else if (exckind == val.exclude.EXC_ONETHREE_KIND) {
    OneThree = false, OneFour = true, OneN = true;
  } else if (exckind == val.exclude.EXC_ONEFOUR_KIND) {
    OneThree = false, OneFour = false, OneN = true;
  } else {
    std::cout << "Error: Unknown exclude value.\n";
    exit(EXIT_FAILURE);
  }
}
