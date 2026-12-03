/******************************************************************************
GPU OPTIMIZED MONTE CARLO (GOMC) Copyright (C) GOMC Group
A copy of the MIT License can be found in License.txt with this program or at
<https://opensource.org/licenses/MIT>.
******************************************************************************/
#include "Ewald.h"
#include "FFParticle.h" // forcefield.particles-> ; Forcefield.h only forward-declares it

#include <algorithm>
#include <cassert>

// Target working set for one atom block of the reciprocal contraction, in
// bytes; 0 disables blocking entirely. Set from CMake via
// -DGOMC_RECIP_BLOCKING=off, which reproduces the pre-blocking summation order
// bit for bit at the cost of the speedup. See CMakeLists.txt.
#ifndef GOMC_RECIP_BLOCK_BYTES
#define GOMC_RECIP_BLOCK_BYTES (256 * 1024)
#endif

#include "BasicTypes.h" //uint
#include "BoxDimensions.h"
#include "CalculateEnergy.h"
#include "Coordinates.h"
#include "EnergyTypes.h"          //Energy structs
#include "EnsemblePreprocessor.h" //Flags
#include "Forcefield.h"
#include "GeomLib.h"
#include "MoleculeKind.h"
#include "NumLib.h"
#include "StaticVals.h" //For init
#include "System.h"     //For init
#include "TrialMol.h"
#ifdef GOMC_CUDA
#include "CalculateEwaldCUDAKernel.cuh"
#include "CalculateForceCUDAKernel.cuh"
#include "ConstantDefinitionsCUDAKernel.cuh"
#endif
#include "GOMCEventsProfile.h"

//
//
//    Energy Calculation functions for Ewald summation method
//    Calculating self, correction and reciprocal part of ewald
//
//    Developed by Y. Li and Mohammad S. Barhaghi
//
//

using namespace geom;

Ewald::Ewald(StaticVals &stat, System &sys)
    : currentEnergyRecip{}, ff(stat.forcefield), mols(stat.mol),
      currentCoords(sys.coordinates),
#ifdef VARIABLE_PARTICLE_NUMBER
      molLookup(sys.molLookup),
#else
      molLookup(stat.molLookup),
#endif
      currentAxes(sys.boxDimRef), currentCOM(sys.com), sysPotRef(sys.potential),
      lambdaRef(sys.lambdaRef), imageSize{}, imageSizeRef{}, imageTotal{},
      kmax{}, sumRnew{}, sumInew{}, sumRref{}, sumIref{}, kx{}, kxRef{}, ky{},
      kyRef{}, kz{}, kzRef{}, hsqr{}, hsqrRef{}, prefact{}, prefactRef{},
      boxStart{}, boxEnd{} {
  ewald = false;
  electrostatic = false;
  alpha = 0.0;
  recip_rcut = 0.0;
  recip_rcut_Sq = 0.0;
  multiParticleEnabled = stat.multiParticleEnabled;
}

Ewald::~Ewald() {
  if (ff.ewald) {
#ifdef GOMC_CUDA
    DestroyEwaldCUDAVars(ff.particles->getCUDAVars());
#endif
    for (uint b = 0; b < BOXES_WITH_U_NB; b++) {
      delete[] kx[b];
      delete[] ky[b];
      delete[] kz[b];
      delete[] kx_ind[b];
      delete[] ky_ind[b];
      delete[] kz_ind[b];
      delete[] hsqr[b];
      delete[] prefact[b];
      delete[] kxRef[b];
      delete[] kyRef[b];
      delete[] kzRef[b];
      delete[] kx_indRef[b];
      delete[] ky_indRef[b];
      delete[] kz_indRef[b];
      delete[] hsqrRef[b];
      delete[] prefactRef[b];
      delete[] sumRnew[b];
      delete[] sumInew[b];
      delete[] sumRref[b];
      delete[] sumIref[b];
    }

    delete[] kmax;
    delete[] kx;
    delete[] ky;
    delete[] kz;
    delete[] kx_ind;
    delete[] ky_ind;
    delete[] kz_ind;
    delete[] hsqr;
    delete[] prefact;
    delete[] kxRef;
    delete[] kyRef;
    delete[] kzRef;
    delete[] kx_indRef;
    delete[] ky_indRef;
    delete[] kz_indRef;
    delete[] hsqrRef;
    delete[] prefactRef;
    delete[] sumRnew;
    delete[] sumInew;
    delete[] sumRref;
    delete[] sumIref;
    delete[] imageSize;
    delete[] imageSizeRef;
  }
}

void Ewald::Init() {
  for (uint m = 0; m < mols.count; ++m) {
    const MoleculeKind &molKind = mols.GetKind(m);
    for (uint a = 0; a < molKind.NumAtoms(); ++a) {
      particleKind.push_back(molKind.AtomKind(a));
      particleMol.push_back(m);
      particleCharge.push_back(molKind.AtomCharge(a));
      if (std::abs(molKind.AtomCharge(a)) < 0.000000001) {
        particleHasNoCharge.push_back(true);
      } else {
        particleHasNoCharge.push_back(false);
      }
    }
  }

  // initialize starting index and length index of each molecule
  startMol.resize(currentCoords.Count());
  lengthMol.resize(currentCoords.Count());

  for (int atom = 0; atom < (int)currentCoords.Count(); atom++) {
    startMol[atom] = mols.MolStart(particleMol[atom]);
    lengthMol[atom] = mols.MolLength(particleMol[atom]);
  }

  AllocMem();
  // initialize K vectors and reciprocal terms
  UpdateVectorsAndRecipTerms(true);
}

void Ewald::UpdateVectorsAndRecipTerms(bool output) {
  for (uint b = 0; b < BOXES_WITH_U_NB; ++b) {
    RecipInit(b, currentAxes);
    BoxReciprocalSetup(b, currentCoords);
    SetRecipRef(b);
    if (output) {
      printf("Box: %u, RecipVectors: %6u, kmax: %u\n", b, imageSize[b],
             kmax[b]);
    }
  }
}

void Ewald::AllocMem() {
  // get size of image using defined Kmax
  // Allocate Memory
  kmax = new uint[BOXES_WITH_U_NB];
  imageSize = new uint[BOXES_WITH_U_NB];
  imageSizeRef = new uint[BOXES_WITH_U_NB];
  sumRnew = new double *[BOXES_WITH_U_NB];
  sumInew = new double *[BOXES_WITH_U_NB];
  sumRref = new double *[BOXES_WITH_U_NB];
  sumIref = new double *[BOXES_WITH_U_NB];
  kx = new double *[BOXES_WITH_U_NB];
  ky = new double *[BOXES_WITH_U_NB];
  kz = new double *[BOXES_WITH_U_NB];
  kx_ind = new int *[BOXES_WITH_U_NB];
  ky_ind = new int *[BOXES_WITH_U_NB];
  kz_ind = new int *[BOXES_WITH_U_NB];
  hsqr = new double *[BOXES_WITH_U_NB];
  prefact = new double *[BOXES_WITH_U_NB];
  kxRef = new double *[BOXES_WITH_U_NB];
  kyRef = new double *[BOXES_WITH_U_NB];
  kzRef = new double *[BOXES_WITH_U_NB];
  kx_indRef = new int *[BOXES_WITH_U_NB];
  ky_indRef = new int *[BOXES_WITH_U_NB];
  kz_indRef = new int *[BOXES_WITH_U_NB];
  hsqrRef = new double *[BOXES_WITH_U_NB];
  prefactRef = new double *[BOXES_WITH_U_NB];

  for (uint b = 0; b < BOXES_WITH_U_NB; b++) {
    RecipCountInit(b, currentAxes);
  }
  // 25% larger than original box size, reserved for image size change
  imageTotal = findLargeImage();

  for (uint b = 0; b < BOXES_WITH_U_NB; b++) {
    kx[b] = new double[imageTotal];
    ky[b] = new double[imageTotal];
    kz[b] = new double[imageTotal];
    kx_ind[b] = new int[imageTotal];
    ky_ind[b] = new int[imageTotal];
    kz_ind[b] = new int[imageTotal];
    hsqr[b] = new double[imageTotal];
    prefact[b] = new double[imageTotal];
    kxRef[b] = new double[imageTotal];
    kyRef[b] = new double[imageTotal];
    kzRef[b] = new double[imageTotal];
    kx_indRef[b] = new int[imageTotal];
    ky_indRef[b] = new int[imageTotal];
    kz_indRef[b] = new int[imageTotal];
    hsqrRef[b] = new double[imageTotal];
    prefactRef[b] = new double[imageTotal];
    sumRnew[b] = new double[imageTotal];
    sumInew[b] = new double[imageTotal];
    sumRref[b] = new double[imageTotal];
    sumIref[b] = new double[imageTotal];
  }

#ifdef GOMC_CUDA
  InitEwaldVariablesCUDA(ff.particles->getCUDAVars(), imageTotal);
#endif
}

/*
 * Tiny Cache Ewald Recurrence Algorithm
 *
 * This helper function precomputes the trigonometric components for Ewald
 * K-vectors using a numerically stable recurrence relation. Instead of
 * computing sin() and cos() for every (atom, kx, ky, kz) combination—which
 * requires millions of expensive transcendentals—we generate the base 1D
 * harmonics (kx*x, ky*y, kz*z) up to kmax.
 *
 * The cache is transposed into a SoA (Structure of Arrays) format where all
 * atoms for a given harmonic index `n` are stored contiguously in memory. This
 * enables the compiler to aggressively vectorize the inner K-vector loops using
 * `#pragma omp simd`.
 *
 * During standard moves (e.g., MolReciprocal, SwapDestRecip), we pass the
 * subset of atoms moving. During volume moves, we pass the entire box.
 */
static void
build_tiny_cache(const std::vector<XYZ> &coords, int kmax_val, int numAtoms,
                 const XYZ &b1, const XYZ &b2, const XYZ &b3,
                 std::vector<double> &cos_x, std::vector<double> &sin_x,
                 std::vector<double> &cos_y, std::vector<double> &sin_y,
                 std::vector<double> &cos_z, std::vector<double> &sin_z) {
#ifdef _OPENMP
#pragma omp parallel for default(none)                                         \
    shared(coords, cos_x, sin_x, cos_y, sin_y, cos_z, sin_z, kmax_val,         \
               numAtoms, b1, b2, b3)
#endif
  for (int i = 0; i < numAtoms; i++) {
    XYZ r = coords[i];
    double theta_x = b1.x * r.x + b2.x * r.y + b3.x * r.z;
    double theta_y = b1.y * r.x + b2.y * r.y + b3.y * r.z;
    double theta_z = b1.z * r.x + b2.z * r.y + b3.z * r.z;

    double alpha_x = 2.0 * std::sin(theta_x / 2.0) * std::sin(theta_x / 2.0);
    double beta_x = std::sin(theta_x);
    double alpha_y = 2.0 * std::sin(theta_y / 2.0) * std::sin(theta_y / 2.0);
    double beta_y = std::sin(theta_y);
    double alpha_z = 2.0 * std::sin(theta_z / 2.0) * std::sin(theta_z / 2.0);
    double beta_z = std::sin(theta_z);

    cos_x[0 * numAtoms + i] = 1.0;
    sin_x[0 * numAtoms + i] = 0.0;
    cos_y[0 * numAtoms + i] = 1.0;
    sin_y[0 * numAtoms + i] = 0.0;
    cos_z[0 * numAtoms + i] = 1.0;
    sin_z[0 * numAtoms + i] = 0.0;

    cos_x[1 * numAtoms + i] = std::cos(theta_x);
    sin_x[1 * numAtoms + i] = beta_x;
    cos_y[1 * numAtoms + i] = std::cos(theta_y);
    sin_y[1 * numAtoms + i] = beta_y;
    cos_z[1 * numAtoms + i] = std::cos(theta_z);
    sin_z[1 * numAtoms + i] = beta_z;

    for (int n = 1; n < kmax_val; n++) {
      cos_x[(n + 1) * numAtoms + i] =
          cos_x[n * numAtoms + i] - (alpha_x * cos_x[n * numAtoms + i] +
                                     beta_x * sin_x[n * numAtoms + i]);
      sin_x[(n + 1) * numAtoms + i] =
          sin_x[n * numAtoms + i] - (alpha_x * sin_x[n * numAtoms + i] -
                                     beta_x * cos_x[n * numAtoms + i]);

      cos_y[(n + 1) * numAtoms + i] =
          cos_y[n * numAtoms + i] - (alpha_y * cos_y[n * numAtoms + i] +
                                     beta_y * sin_y[n * numAtoms + i]);
      sin_y[(n + 1) * numAtoms + i] =
          sin_y[n * numAtoms + i] - (alpha_y * sin_y[n * numAtoms + i] -
                                     beta_y * cos_y[n * numAtoms + i]);

      cos_z[(n + 1) * numAtoms + i] =
          cos_z[n * numAtoms + i] - (alpha_z * cos_z[n * numAtoms + i] +
                                     beta_z * sin_z[n * numAtoms + i]);
      sin_z[(n + 1) * numAtoms + i] =
          sin_z[n * numAtoms + i] - (alpha_z * sin_z[n * numAtoms + i] -
                                     beta_z * cos_z[n * numAtoms + i]);
    }
  }
}

// calculate reciprocal terms for a box. Should be called only at
// the start of the simulation to initialize the settings and when
// testing a change in box dimensions, such as a volume transfer.
void Ewald::BoxReciprocalSetup(uint box, XYZArray const &molCoords) {
  if (box < BOXES_WITH_U_NB) {
    GOMC_EVENT_START(1, GomcProfileEvent::RECIP_BOX_SETUP);
    MoleculeLookup::box_iterator end = molLookup.BoxEnd(box);
    MoleculeLookup::box_iterator thisMol = molLookup.BoxBegin(box);

#ifdef GOMC_CUDA
    int numberOfAtoms = 0, i = 0;

    for (int k = 0; k < (int)mols.GetKindsCount(); k++) {
      MoleculeKind const &thisKind = mols.kinds[k];
      numberOfAtoms += thisKind.NumAtoms() * molLookup.NumKindInBox(k, box);
    }

    XYZArray thisBoxCoords(numberOfAtoms);
    std::vector<double> chargeBox;

    while (thisMol != end) {
      MoleculeKind const &thisKind = mols.GetKind(*thisMol);
      double lambdaCoef = GetLambdaCoef(*thisMol, box);
      for (uint j = 0; j < thisKind.NumAtoms(); j++) {
        thisBoxCoords.Set(i, molCoords[mols.MolStart(*thisMol) + j]);
        chargeBox.push_back(thisKind.AtomCharge(j) * lambdaCoef);
        i++;
      }
      ++thisMol;
    }
    CallBoxReciprocalSetupGPU(
        ff.particles->getCUDAVars(), thisBoxCoords, kx[box], ky[box], kz[box],
        chargeBox, imageSize[box], sumRnew[box], sumInew[box], prefact[box],
        hsqr[box], currentEnergyRecip[box], box);
#else
#ifdef _OPENMP
#pragma omp parallel sections default(none) shared(box)
    {
#pragma omp section
      std::memset(sumRnew[box], 0.0, sizeof(double) * imageSize[box]);
#pragma omp section
      std::memset(sumInew[box], 0.0, sizeof(double) * imageSize[box]);
    }
#else
    std::memset(sumRnew[box], 0.0, sizeof(double) * imageSize[box]);
    std::memset(sumInew[box], 0.0, sizeof(double) * imageSize[box]);
#endif
    // 1. Flatten the molecules into a contiguous list of charges and
    // coordinates. We also track the number of charged atoms per molecule
    // (molLengths) so that we can accumulate structure factors on a per-molecule
    // basis later, avoiding catastrophic cancellation issues.
    // Members, cleared rather than constructed; see Ewald.h.
    std::vector<XYZ> &flatCoords = flatCoordsBuf;
    std::vector<double> &flatCharges = flatChargesBuf;
    std::vector<uint> &molLengths = molLengthsBuf;
    flatCoords.clear();
    flatCharges.clear();
    molLengths.clear();

    thisMol = molLookup.BoxBegin(box);
    while (thisMol != end) {
      MoleculeKind const &thisKind = mols.GetKind(*thisMol);
      double lambdaCoef = GetLambdaCoef(*thisMol, box);
      uint start = mols.MolStart(*thisMol);
      uint mol_len = 0;
      for (uint j = 0; j < thisKind.NumAtoms(); j++) {
        unsigned long currentAtom = start + j;
        if (!particleHasNoCharge[currentAtom]) {
          flatCoords.push_back(molCoords.Get(currentAtom));
          flatCharges.push_back(thisKind.AtomCharge(j) * lambdaCoef);
          mol_len++;
        }
      }
      if (mol_len > 0) molLengths.push_back(mol_len);
      thisMol++;
    }
    int numFlatAtoms = flatCoords.size();

    // Fill cache
    int kmax_val = kmax[box];
    int cacheSize = numFlatAtoms * (kmax_val + 1);

    // Create 1D Caches for all atoms. Members that only grow; see Ewald.h.
    if ((int)trigCosX.size() < cacheSize) {
      trigCosX.resize(cacheSize);
      trigSinX.resize(cacheSize);
      trigCosY.resize(cacheSize);
      trigSinY.resize(cacheSize);
      trigCosZ.resize(cacheSize);
      trigSinZ.resize(cacheSize);
    }
    std::vector<double> &cos_x = trigCosX, &sin_x = trigSinX;
    std::vector<double> &cos_y = trigCosY, &sin_y = trigSinY;
    std::vector<double> &cos_z = trigCosZ, &sin_z = trigSinZ;

    XYZ b1 = b1_vec[box];
    XYZ b2 = b2_vec[box];
    XYZ b3 = b3_vec[box];

    build_tiny_cache(flatCoords, kmax_val, numFlatAtoms, b1, b2, b3, cos_x,
                     sin_x, cos_y, sin_y, cos_z, sin_z);

    // Tile the atom loop OUTSIDE the k loop; see GOMC_RECIP_BLOCK_BYTES.
    // sumRnew/sumInew were memset to zero above, so blocks accumulate with +=.
    const int recipRowBytes = 6 * (kmax_val + 1) * 8;
    int atomBlock = numFlatAtoms;
    if (GOMC_RECIP_BLOCK_BYTES > 0 &&
        (long)recipRowBytes * numFlatAtoms > GOMC_RECIP_BLOCK_BYTES)
      atomBlock = std::max(64, GOMC_RECIP_BLOCK_BYTES / recipRowBytes);

    for (int jBlock = 0; jBlock < numFlatAtoms; jBlock += atomBlock) {
      const int jEnd = std::min(jBlock + atomBlock, numFlatAtoms);
#ifdef _OPENMP
#pragma omp parallel for default(none)                                         \
    shared(box, flatCharges, numFlatAtoms, kmax_val, kx_ind, ky_ind, kz_ind,   \
               sumRnew, sumInew, imageSize, cos_x, sin_x, cos_y, sin_y, cos_z, \
               sin_z, molLengths, jBlock, jEnd)
#endif
    for (int i = 0; i < (int)imageSize[box]; i++) {
      double totalReal = 0.0;
      double totalImaginary = 0.0;

      int nx = std::abs(kx_ind[box][i]);
      int ny = std::abs(ky_ind[box][i]);
      int nz = std::abs(kz_ind[box][i]);
      const double sign_x = kx_ind[box][i] < 0 ? -1.0 : 1.0;
      const double sign_y = ky_ind[box][i] < 0 ? -1.0 : 1.0;
      const double sign_z = kz_ind[box][i] < 0 ? -1.0 : 1.0;

      // The cache is accessed using (n * numAtoms + j), which allows inner-loop
      // contiguous access across the `numAtoms` dimension.
      int nx_offset = nx * numFlatAtoms;
      int ny_offset = ny * numFlatAtoms;
      int nz_offset = nz * numFlatAtoms;

      // One flat pass over the charged atoms.
      //
      // This used to be nested molecule-by-molecule, to keep the partial sums
      // small. That grouping came out of a bug hunt whose real cause turned out
      // to be the k-vector update after an accepted volume move, not summation
      // accuracy -- and it cost the loop all of its vector width, because the
      // inner trip count was the charged atoms in one molecule: 3 for OPC
      // water. No compiler vectorises a 3-trip loop, so this ran one lane wide
      // at 69% of runtime.
      //
      // It was not buying accuracy either. |S(k)| ~ sqrt(N) built from O(1)
      // terms is a random walk, not catastrophic cancellation; the one k where
      // the charges sum to zero exactly, k = 0, is excluded from the Ewald sum.
      // The vector accumulators the compiler builds here are a wider reduction
      // tree than the per-molecule one was, so the error bound improves rather
      // than degrades: ~N/8 * eps against ~N/3 * eps.
      const double *const cxp = cos_x.data() + nx_offset;
      const double *const sxp = sin_x.data() + nx_offset;
      const double *const cyp = cos_y.data() + ny_offset;
      const double *const syp = sin_y.data() + ny_offset;
      const double *const czp = cos_z.data() + nz_offset;
      const double *const szp = sin_z.data() + nz_offset;
      const double *const qp = flatCharges.data();

      // The reduction is what kept this scalar even after flattening: icpx will
      // not reassociate floating-point adds at -O3 without being told it may,
      // and we are not building with fast-math. omp simd grants exactly that
      // permission and nothing else.
#ifdef _OPENMP
#pragma omp simd reduction(+ : totalReal, totalImaginary)
#endif
      for (int j = jBlock; j < jEnd; j++) {
        const double cx = cxp[j];
        const double sx = sxp[j] * sign_x;
        const double cy = cyp[j];
        const double sy = syp[j] * sign_y;
        const double cz = czp[j];
        const double sz = szp[j] * sign_z;

        const double cxy = cx * cy - sx * sy;
        const double sxy = sx * cy + cx * sy;

        totalReal += qp[j] * (cxy * cz - sxy * sz);
        totalImaginary += qp[j] * (sxy * cz + cxy * sz);
      }
      sumRnew[box][i] += totalReal;
      sumInew[box][i] += totalImaginary;
    }
    }
#endif
    GOMC_EVENT_STOP(1, GomcProfileEvent::RECIP_BOX_SETUP);
  }
}

// Calculate reciprocal terms for a box, when an updated value is needed
// because the number and location of molecules could have changed since
// the volume was set. Examples include MultiParticle and Molecule Exchange
// moves. For these calls, we need to use the Reference settings, since
// these hold the information for the current box dimensions.
void Ewald::BoxReciprocalSums(uint box, XYZArray const &molCoords) {
  if (box < BOXES_WITH_U_NB) {
    GOMC_EVENT_START(1, GomcProfileEvent::RECIP_BOX_SETUP);
    MoleculeLookup::box_iterator thisMol = molLookup.BoxBegin(box);
    MoleculeLookup::box_iterator end = molLookup.BoxEnd(box);

#ifdef GOMC_CUDA
    int numberOfAtoms = 0, i = 0;

    for (int k = 0; k < (int)mols.GetKindsCount(); k++) {
      MoleculeKind const &thisKind = mols.kinds[k];
      numberOfAtoms += thisKind.NumAtoms() * molLookup.NumKindInBox(k, box);
    }

    XYZArray thisBoxCoords(numberOfAtoms);
    std::vector<double> chargeBox;

    while (thisMol != end) {
      MoleculeKind const &thisKind = mols.GetKind(*thisMol);
      double lambdaCoef = GetLambdaCoef(*thisMol, box);
      for (uint j = 0; j < thisKind.NumAtoms(); j++) {
        thisBoxCoords.Set(i, molCoords[mols.MolStart(*thisMol) + j]);
        chargeBox.push_back(thisKind.AtomCharge(j) * lambdaCoef);
        i++;
      }
      ++thisMol;
    }
    CallBoxReciprocalSumsGPU(ff.particles->getCUDAVars(), thisBoxCoords,
                             chargeBox, imageSizeRef[box], sumRnew[box],
                             sumInew[box], currentEnergyRecip[box], box);
#else
#ifdef _OPENMP
#pragma omp parallel sections default(none) shared(box)
    {
#pragma omp section
      std::memset(sumRnew[box], 0.0, sizeof(double) * imageSizeRef[box]);
#pragma omp section
      std::memset(sumInew[box], 0.0, sizeof(double) * imageSizeRef[box]);
    }
#else
    std::memset(sumRnew[box], 0.0, sizeof(double) * imageSizeRef[box]);
    std::memset(sumInew[box], 0.0, sizeof(double) * imageSizeRef[box]);
#endif
    // 1. Flatten the molecules into a contiguous list of charges and
    // coordinates. We also track the number of charged atoms per molecule
    // (molLengths) so that we can accumulate structure factors on a per-molecule
    // basis later, avoiding catastrophic cancellation issues.
    // Members, cleared rather than constructed; see Ewald.h.
    std::vector<XYZ> &flatCoords = flatCoordsBuf;
    std::vector<double> &flatCharges = flatChargesBuf;
    std::vector<uint> &molLengths = molLengthsBuf;
    flatCoords.clear();
    flatCharges.clear();
    molLengths.clear();

    thisMol = molLookup.BoxBegin(box);
    while (thisMol != end) {
      MoleculeKind const &thisKind = mols.GetKind(*thisMol);
      double lambdaCoef = GetLambdaCoef(*thisMol, box);
      uint start = mols.MolStart(*thisMol);
      uint mol_len = 0;
      for (uint j = 0; j < thisKind.NumAtoms(); j++) {
        unsigned long currentAtom = start + j;
        if (!particleHasNoCharge[currentAtom]) {
          flatCoords.push_back(molCoords.Get(currentAtom));
          flatCharges.push_back(thisKind.AtomCharge(j) * lambdaCoef);
          mol_len++;
        }
      }
      if (mol_len > 0) molLengths.push_back(mol_len);
      thisMol++;
    }
    int numFlatAtoms = flatCoords.size();
    // Fill cache
    int kmax_val = kmax[box];
    int cacheSize = numFlatAtoms * (kmax_val + 1);

    // Create 1D Caches for all atoms. Members that only grow; see Ewald.h.
    if ((int)trigCosX.size() < cacheSize) {
      trigCosX.resize(cacheSize);
      trigSinX.resize(cacheSize);
      trigCosY.resize(cacheSize);
      trigSinY.resize(cacheSize);
      trigCosZ.resize(cacheSize);
      trigSinZ.resize(cacheSize);
    }
    std::vector<double> &cos_x = trigCosX, &sin_x = trigSinX;
    std::vector<double> &cos_y = trigCosY, &sin_y = trigSinY;
    std::vector<double> &cos_z = trigCosZ, &sin_z = trigSinZ;

    XYZ b1 = b1_vecRef[box];
    XYZ b2 = b2_vecRef[box];
    XYZ b3 = b3_vecRef[box];

    build_tiny_cache(flatCoords, kmax_val, numFlatAtoms, b1, b2, b3, cos_x,
                     sin_x, cos_y, sin_y, cos_z, sin_z);

    // Tile the atom loop OUTSIDE the k loop; see GOMC_RECIP_BLOCK_BYTES.
    // sumRnew/sumInew were memset to zero above, so blocks accumulate with +=.
    const int recipRowBytes = 6 * (kmax_val + 1) * 8;
    int atomBlock = numFlatAtoms;
    if (GOMC_RECIP_BLOCK_BYTES > 0 &&
        (long)recipRowBytes * numFlatAtoms > GOMC_RECIP_BLOCK_BYTES)
      atomBlock = std::max(64, GOMC_RECIP_BLOCK_BYTES / recipRowBytes);

    for (int jBlock = 0; jBlock < numFlatAtoms; jBlock += atomBlock) {
      const int jEnd = std::min(jBlock + atomBlock, numFlatAtoms);
#ifdef _OPENMP
#pragma omp parallel for default(none)                                         \
    shared(box, flatCharges, numFlatAtoms, kmax_val, kx_indRef, ky_indRef,     \
               kz_indRef, sumRnew, sumInew, imageSizeRef, cos_x, sin_x, cos_y, \
               sin_y, cos_z, sin_z, molLengths, jBlock, jEnd)
#endif
    for (int i = 0; i < (int)imageSizeRef[box]; i++) {
      double totalReal = 0.0;
      double totalImaginary = 0.0;

      int nx = std::abs(kx_indRef[box][i]);
      int ny = std::abs(ky_indRef[box][i]);
      int nz = std::abs(kz_indRef[box][i]);
      const double sign_x = kx_indRef[box][i] < 0 ? -1.0 : 1.0;
      const double sign_y = ky_indRef[box][i] < 0 ? -1.0 : 1.0;
      const double sign_z = kz_indRef[box][i] < 0 ? -1.0 : 1.0;

      int nx_offset = nx * numFlatAtoms;
      int ny_offset = ny * numFlatAtoms;
      int nz_offset = nz * numFlatAtoms;

      // One flat pass over the charged atoms.
      //
      // This used to be nested molecule-by-molecule, to keep the partial sums
      // small. That grouping came out of a bug hunt whose real cause turned out
      // to be the k-vector update after an accepted volume move, not summation
      // accuracy -- and it cost the loop all of its vector width, because the
      // inner trip count was the charged atoms in one molecule: 3 for OPC
      // water. No compiler vectorises a 3-trip loop, so this ran one lane wide
      // at 69% of runtime.
      //
      // It was not buying accuracy either. |S(k)| ~ sqrt(N) built from O(1)
      // terms is a random walk, not catastrophic cancellation; the one k where
      // the charges sum to zero exactly, k = 0, is excluded from the Ewald sum.
      // The vector accumulators the compiler builds here are a wider reduction
      // tree than the per-molecule one was, so the error bound improves rather
      // than degrades: ~N/8 * eps against ~N/3 * eps.
      const double *const cxp = cos_x.data() + nx_offset;
      const double *const sxp = sin_x.data() + nx_offset;
      const double *const cyp = cos_y.data() + ny_offset;
      const double *const syp = sin_y.data() + ny_offset;
      const double *const czp = cos_z.data() + nz_offset;
      const double *const szp = sin_z.data() + nz_offset;
      const double *const qp = flatCharges.data();

      // The reduction is what kept this scalar even after flattening: icpx will
      // not reassociate floating-point adds at -O3 without being told it may,
      // and we are not building with fast-math. omp simd grants exactly that
      // permission and nothing else.
#ifdef _OPENMP
#pragma omp simd reduction(+ : totalReal, totalImaginary)
#endif
      for (int j = jBlock; j < jEnd; j++) {
        const double cx = cxp[j];
        const double sx = sxp[j] * sign_x;
        const double cy = cyp[j];
        const double sy = syp[j] * sign_y;
        const double cz = czp[j];
        const double sz = szp[j] * sign_z;

        const double cxy = cx * cy - sx * sy;
        const double sxy = sx * cy + cx * sy;

        totalReal += qp[j] * (cxy * cz - sxy * sz);
        totalImaginary += qp[j] * (sxy * cz + cxy * sz);
      }
      sumRnew[box][i] += totalReal;
      sumInew[box][i] += totalImaginary;
    }
    }
#endif
    GOMC_EVENT_STOP(1, GomcProfileEvent::RECIP_BOX_SETUP);
  }
}

// Calculate reciprocal energy for a box. This function is called for two
// reasons:
// 1. During a volume move, we call this function to total the sums for the new
//    volume. For these calls, need to total the sums with the new volume
//    settings.
// 2. During a Molecule Exchange or MultiParticle move, we need to recompute
// these
//    sums for the current volume, since the number and location of molecules
//    could have changed since the volume was set. For these calls, we need to
//    use the Reference settings, since these hold the information for the
//    current box dimensions. Also called at the start of the simulation, after
//    the Reference volume parameters have been set.
double Ewald::BoxReciprocal(uint box, bool isNewVolume) const {
  double energyRecip = 0.0;

  if (box < BOXES_WITH_U_NB) {
    // GOMC_EVENT_START(1, GomcProfileEvent::RECIP_BOX_ENERGY);
#ifdef GOMC_CUDA
    return currentEnergyRecip[box];
#else
    double *prefactPtr;
    int imageSzVal;
    if (isNewVolume) {
      prefactPtr = prefact[box];
      imageSzVal = static_cast<int>(imageSize[box]);
    } else {
      prefactPtr = prefactRef[box];
      imageSzVal = static_cast<int>(imageSizeRef[box]);
    }
#ifdef _OPENMP
#pragma omp parallel for default(none) shared(box, imageSzVal, prefactPtr)     \
    reduction(+ : energyRecip)
#endif
    for (int i = 0; i < imageSzVal; i++) {
      energyRecip += ((sumRnew[box][i] * sumRnew[box][i] +
                       sumInew[box][i] * sumInew[box][i]) *
                      prefactPtr[i]);
    }
#endif
    // GOMC_EVENT_STOP(1, GomcProfileEvent::RECIP_BOX_ENERGY);
  }

  return energyRecip;
}

// calculate reciprocal term for displacement and rotation move
double Ewald::MolReciprocal(XYZArray const &molCoords, const uint molIndex,
                            const uint box) {
  double energyRecipNew = 0.0;
  double energyRecipOld = 0.0;

  if (box < BOXES_WITH_U_NB) {
    GOMC_EVENT_START(1, GomcProfileEvent::RECIP_MOL_ENERGY);
    MoleculeKind const &thisKind = mols.GetKind(molIndex);
    uint length = thisKind.NumAtoms();
    uint startAtom = mols.MolStart(molIndex);
    double lambdaCoef = GetLambdaCoef(molIndex, box);
#ifdef GOMC_CUDA
    XYZArray cCoords(length);
    std::vector<double> MolCharge;
    for (uint p = 0; p < length; p++) {
      cCoords.Set(p, currentCoords[startAtom + p]);
      MolCharge.push_back(thisKind.AtomCharge(p) * lambdaCoef);
    }
    CallMolReciprocalGPU(ff.particles->getCUDAVars(), cCoords, molCoords,
                         MolCharge, imageSizeRef[box], sumRnew[box],
                         sumInew[box], energyRecipNew, box);
#else
    std::vector<XYZ> coordsNew, coordsOld;
    std::vector<double> charges;
    for (uint p = 0; p < length; ++p) {
      uint currentAtom = startAtom + p;
      if (!particleHasNoCharge[currentAtom]) {
        coordsNew.push_back(molCoords.Get(p));
        coordsOld.push_back(currentCoords.Get(currentAtom));
        charges.push_back(thisKind.AtomCharge(p) * lambdaCoef);
      }
    }

    int numFlatAtoms = coordsNew.size();
    int kmax_val = kmax[box];
    int cacheSize = (kmax_val + 1) * numFlatAtoms;

    std::vector<double> cos_x_new(cacheSize), sin_x_new(cacheSize);
    std::vector<double> cos_y_new(cacheSize), sin_y_new(cacheSize);
    std::vector<double> cos_z_new(cacheSize), sin_z_new(cacheSize);

    std::vector<double> cos_x_old(cacheSize), sin_x_old(cacheSize);
    std::vector<double> cos_y_old(cacheSize), sin_y_old(cacheSize);
    std::vector<double> cos_z_old(cacheSize), sin_z_old(cacheSize);

    XYZ b1 = b1_vecRef[box];
    XYZ b2 = b2_vecRef[box];
    XYZ b3 = b3_vecRef[box];

    if (numFlatAtoms > 0) {
      build_tiny_cache(coordsNew, kmax_val, numFlatAtoms, b1, b2, b3, cos_x_new,
                       sin_x_new, cos_y_new, sin_y_new, cos_z_new, sin_z_new);
      build_tiny_cache(coordsOld, kmax_val, numFlatAtoms, b1, b2, b3, cos_x_old,
                       sin_x_old, cos_y_old, sin_y_old, cos_z_old, sin_z_old);
    }

#ifdef _OPENMP
#pragma omp parallel for default(none)                                         \
    shared(box, lambdaCoef, charges, numFlatAtoms, kmax_val, kx_indRef,        \
               ky_indRef, kz_indRef, sumRnew, sumInew, sumRref, sumIref,       \
               prefactRef, imageSizeRef, cos_x_new, sin_x_new, cos_y_new,      \
               sin_y_new, cos_z_new, sin_z_new, cos_x_old, sin_x_old,          \
               cos_y_old, sin_y_old, cos_z_old, sin_z_old)                     \
    reduction(+ : energyRecipNew)
#endif
    for (int i = 0; i < (int)imageSizeRef[box]; i++) {
      double sumRealNew = 0.0;
      double sumImaginaryNew = 0.0;
      double sumRealOld = 0.0;
      double sumImaginaryOld = 0.0;

      int nx = std::abs(kx_indRef[box][i]);
      int ny = std::abs(ky_indRef[box][i]);
      int nz = std::abs(kz_indRef[box][i]);
      int sign_x = kx_indRef[box][i] < 0 ? -1 : 1;
      int sign_y = ky_indRef[box][i] < 0 ? -1 : 1;
      int sign_z = kz_indRef[box][i] < 0 ? -1 : 1;

      int nx_offset = nx * numFlatAtoms;
      int ny_offset = ny * numFlatAtoms;
      int nz_offset = nz * numFlatAtoms;

#pragma omp simd reduction(+ : sumRealNew, sumImaginaryNew, sumRealOld,        \
                               sumImaginaryOld)
      for (int j = 0; j < numFlatAtoms; ++j) {
        // NEW
        double cx = cos_x_new[nx_offset + j];
        double sx = sin_x_new[nx_offset + j] * sign_x;
        double cy = cos_y_new[ny_offset + j];
        double sy = sin_y_new[ny_offset + j] * sign_y;
        double cz = cos_z_new[nz_offset + j];
        double sz = sin_z_new[nz_offset + j] * sign_z;

        double cxy = cx * cy - sx * sy;
        double sxy = sx * cy + cx * sy;
        double cNew = cxy * cz - sxy * sz;
        double sNew = sxy * cz + cxy * sz;

        sumRealNew += charges[j] * cNew;
        sumImaginaryNew += charges[j] * sNew;

        // OLD
        cx = cos_x_old[nx_offset + j];
        sx = sin_x_old[nx_offset + j] * sign_x;
        cy = cos_y_old[ny_offset + j];
        sy = sin_y_old[ny_offset + j] * sign_y;
        cz = cos_z_old[nz_offset + j];
        sz = sin_z_old[nz_offset + j] * sign_z;

        cxy = cx * cy - sx * sy;
        sxy = sx * cy + cx * sy;
        double cOld = cxy * cz - sxy * sz;
        double sOld = sxy * cz + cxy * sz;

        sumRealOld += charges[j] * cOld;
        sumImaginaryOld += charges[j] * sOld;
      }

      double deltaR = sumRealNew - sumRealOld;
      double deltaI = sumImaginaryNew - sumImaginaryOld;

      sumRnew[box][i] = sumRref[box][i] + deltaR;
      sumInew[box][i] = sumIref[box][i] + deltaI;

      energyRecipNew += (deltaR * (2.0 * sumRref[box][i] + deltaR) +
                         deltaI * (2.0 * sumIref[box][i] + deltaI)) *
                        prefactRef[box][i];
    }
#endif
    // energyRecipOld is not needed for the analytical difference, 
    // but the GOMC_EVENT_STOP remains.
    GOMC_EVENT_STOP(1, GomcProfileEvent::RECIP_MOL_ENERGY);
  }
  return energyRecipNew;
}

// calculate reciprocal term in destination box for swap move
// No need to scale the charge with lambda, since this function will not be
// called in free energy of NeMTMC
double Ewald::SwapDestRecip(const cbmc::TrialMol &newMol, const uint box,
                            const int molIndex) {
  double energyRecipNew = 0.0;
  double energyRecipOld = 0.0;

  if (box < BOXES_WITH_U_NB) {
    GOMC_EVENT_START(1, GomcProfileEvent::RECIP_SWAP_ENERGY);
    MoleculeKind const &thisKind = newMol.GetKind();
    XYZArray molCoords = newMol.GetCoords();
    uint length = thisKind.NumAtoms();
#ifdef GOMC_CUDA
    bool insert = true;
    std::vector<double> MolCharge;
    for (uint p = 0; p < length; p++) {
      MolCharge.push_back(thisKind.AtomCharge(p));
    }
    CallSwapReciprocalGPU(ff.particles->getCUDAVars(), molCoords, MolCharge,
                          imageSizeRef[box], sumRnew[box], sumInew[box], insert,
                          energyRecipNew, box);
#else
    uint startAtom = mols.MolStart(molIndex);
    std::vector<XYZ> coordsNew;
    std::vector<double> charges;
    for (uint p = 0; p < length; ++p) {
      if (!particleHasNoCharge[startAtom + p]) {
        coordsNew.push_back(molCoords.Get(p));
        charges.push_back(thisKind.AtomCharge(p));
      }
    }

    int numFlatAtoms = coordsNew.size();
    int kmax_val = kmax[box];
    int cacheSize = (kmax_val + 1) * numFlatAtoms;

    std::vector<double> cos_x_new(cacheSize), sin_x_new(cacheSize);
    std::vector<double> cos_y_new(cacheSize), sin_y_new(cacheSize);
    std::vector<double> cos_z_new(cacheSize), sin_z_new(cacheSize);

    XYZ b1 = b1_vecRef[box];
    XYZ b2 = b2_vecRef[box];
    XYZ b3 = b3_vecRef[box];

    if (numFlatAtoms > 0) {
      build_tiny_cache(coordsNew, kmax_val, numFlatAtoms, b1, b2, b3, cos_x_new,
                       sin_x_new, cos_y_new, sin_y_new, cos_z_new, sin_z_new);
    }

#ifdef _OPENMP
#pragma omp parallel for default(none)                                         \
    shared(box, charges, numFlatAtoms, kmax_val, kx_indRef, ky_indRef,         \
               kz_indRef, sumRnew, sumInew, sumRref, sumIref, prefactRef,      \
               imageSizeRef, cos_x_new, sin_x_new, cos_y_new, sin_y_new,       \
               cos_z_new, sin_z_new) reduction(+ : energyRecipNew)
#endif
    for (int i = 0; i < (int)imageSizeRef[box]; i++) {
      double sumRealNew = 0.0;
      double sumImaginaryNew = 0.0;

      int nx = std::abs(kx_indRef[box][i]);
      int ny = std::abs(ky_indRef[box][i]);
      int nz = std::abs(kz_indRef[box][i]);
      int sign_x = kx_indRef[box][i] < 0 ? -1 : 1;
      int sign_y = ky_indRef[box][i] < 0 ? -1 : 1;
      int sign_z = kz_indRef[box][i] < 0 ? -1 : 1;

      int nx_offset = nx * numFlatAtoms;
      int ny_offset = ny * numFlatAtoms;
      int nz_offset = nz * numFlatAtoms;

#pragma omp simd reduction(+ : sumRealNew, sumImaginaryNew)
      for (int j = 0; j < numFlatAtoms; ++j) {
        double cx = cos_x_new[nx_offset + j];
        double sx = sin_x_new[nx_offset + j] * sign_x;
        double cy = cos_y_new[ny_offset + j];
        double sy = sin_y_new[ny_offset + j] * sign_y;
        double cz = cos_z_new[nz_offset + j];
        double sz = sin_z_new[nz_offset + j] * sign_z;

        double cxy = cx * cy - sx * sy;
        double sxy = sx * cy + cx * sy;
        double cNew = cxy * cz - sxy * sz;
        double sNew = sxy * cz + cxy * sz;

        sumRealNew += charges[j] * cNew;
        sumImaginaryNew += charges[j] * sNew;
      }

      double deltaR = sumRealNew;
      double deltaI = sumImaginaryNew;

      sumRnew[box][i] = sumRref[box][i] + deltaR;
      sumInew[box][i] = sumIref[box][i] + deltaI;

      energyRecipNew += (deltaR * (2.0 * sumRref[box][i] + deltaR) +
                         deltaI * (2.0 * sumIref[box][i] + deltaI)) *
                        prefactRef[box][i];
    }
#endif
    GOMC_EVENT_STOP(1, GomcProfileEvent::RECIP_SWAP_ENERGY);
  }

  return energyRecipNew;
}

// calculate reciprocal term for lambdaNew and Old with same coordinates
double Ewald::ChangeLambdaRecip(XYZArray const &molCoords,
                                const double lambdaOld, const double lambdaNew,
                                const uint molIndex, const uint box) {
  double energyRecipNew = 0.0;
  double energyRecipOld = 0.0;

  if (box < BOXES_WITH_U_NB) {
    GOMC_EVENT_START(1, GomcProfileEvent::RECIP_NEMTMC_ENERGY);
    MoleculeKind const &thisKind = mols.GetKind(molIndex);
    int length = thisKind.NumAtoms();
    double lambdaCoef = sqrt(lambdaNew) - sqrt(lambdaOld);
#ifdef GOMC_CUDA
    std::vector<double> MolCharge;
    for (int p = 0; p < length; ++p) {
      MolCharge.push_back(thisKind.AtomCharge(p));
    }
    CallChangeLambdaMolReciprocalGPU(
        ff.particles->getCUDAVars(), molCoords, MolCharge, imageSizeRef[box],
        sumRnew[box], sumInew[box], energyRecipNew, lambdaCoef, box);
#else
    int startAtom = mols.MolStart(molIndex);
    std::vector<XYZ> coordsNew;
    std::vector<double> charges;
    for (uint p = 0; p < length; ++p) {
      if (!particleHasNoCharge[startAtom + p]) {
        coordsNew.push_back(molCoords.Get(p));
        charges.push_back(thisKind.AtomCharge(p));
      }
    }

    int numFlatAtoms = coordsNew.size();
    int kmax_val = kmax[box];
    int cacheSize = (kmax_val + 1) * numFlatAtoms;

    std::vector<double> cos_x_new(cacheSize), sin_x_new(cacheSize);
    std::vector<double> cos_y_new(cacheSize), sin_y_new(cacheSize);
    std::vector<double> cos_z_new(cacheSize), sin_z_new(cacheSize);

    XYZ b1 = b1_vecRef[box];
    XYZ b2 = b2_vecRef[box];
    XYZ b3 = b3_vecRef[box];

    if (numFlatAtoms > 0) {
      build_tiny_cache(coordsNew, kmax_val, numFlatAtoms, b1, b2, b3, cos_x_new,
                       sin_x_new, cos_y_new, sin_y_new, cos_z_new, sin_z_new);
    }

#ifdef _OPENMP
#pragma omp parallel for default(none)                                         \
    shared(box, lambdaCoef, charges, numFlatAtoms, kmax_val, kx_indRef,        \
               ky_indRef, kz_indRef, sumRnew, sumInew, sumRref, sumIref,       \
               prefactRef, imageSizeRef, cos_x_new, sin_x_new, cos_y_new,      \
               sin_y_new, cos_z_new, sin_z_new) reduction(+ : energyRecipNew)
#endif
    for (int i = 0; i < static_cast<int>(imageSizeRef[box]); ++i) {
      double sumRealNew = 0.0;
      double sumImaginaryNew = 0.0;

      int nx = std::abs(kx_indRef[box][i]);
      int ny = std::abs(ky_indRef[box][i]);
      int nz = std::abs(kz_indRef[box][i]);
      int sign_x = kx_indRef[box][i] < 0 ? -1 : 1;
      int sign_y = ky_indRef[box][i] < 0 ? -1 : 1;
      int sign_z = kz_indRef[box][i] < 0 ? -1 : 1;

      int nx_offset = nx * numFlatAtoms;
      int ny_offset = ny * numFlatAtoms;
      int nz_offset = nz * numFlatAtoms;

#pragma omp simd reduction(+ : sumRealNew, sumImaginaryNew)
      for (int j = 0; j < numFlatAtoms; ++j) {
        double cx = cos_x_new[nx_offset + j];
        double sx = sin_x_new[nx_offset + j] * sign_x;
        double cy = cos_y_new[ny_offset + j];
        double sy = sin_y_new[ny_offset + j] * sign_y;
        double cz = cos_z_new[nz_offset + j];
        double sz = sin_z_new[nz_offset + j] * sign_z;

        double cxy = cx * cy - sx * sy;
        double sxy = sx * cy + cx * sy;
        double cNew = cxy * cz - sxy * sz;
        double sNew = sxy * cz + cxy * sz;

        sumRealNew += charges[j] * cNew;
        sumImaginaryNew += charges[j] * sNew;
      }

      double deltaR = lambdaCoef * sumRealNew;
      double deltaI = lambdaCoef * sumImaginaryNew;

      // sumRealNew;
      sumRnew[box][i] = sumRref[box][i] + deltaR;
      // sumImaginaryNew;
      sumInew[box][i] = sumIref[box][i] + deltaI;

      energyRecipNew += (deltaR * (2.0 * sumRref[box][i] + deltaR) +
                         deltaI * (2.0 * sumIref[box][i] + deltaI)) *
                        prefactRef[box][i];
    }
#endif
    GOMC_EVENT_STOP(1, GomcProfileEvent::RECIP_NEMTMC_ENERGY);
  }

  return energyRecipNew;
}

// calculate reciprocal term for lambdaNew and Old with same coordinates
// used in free energy calculation
void Ewald::ChangeRecip(Energy *energyDiff, Energy &dUdL_Coul,
                        const std::vector<double> &lambda_Coul,
                        const uint iState, const uint molIndex,
                        const uint box) const {
  // Need to implement GPU
  uint length = mols.GetKind(molIndex).NumAtoms();
  uint startAtom = mols.MolStart(molIndex);
  uint lambdaSize = lambda_Coul.size();
  double *energyRecip = new double[lambdaSize];
  std::fill_n(energyRecip, lambdaSize, 0.0);

    std::vector<XYZ> coords;
    std::vector<double> charges;
    for (uint p = 0; p < length; ++p) {
        unsigned long currentAtom = startAtom + p;
        if (!particleHasNoCharge[currentAtom]) {
            coords.push_back(currentCoords.Get(currentAtom));
            charges.push_back(particleCharge[currentAtom]);
        }
    }
    
    int numFlatAtoms = coords.size();
    int kmax_val = kmax[box];
    int cacheSize = (kmax_val + 1) * numFlatAtoms;

    std::vector<double> cos_x(cacheSize), sin_x(cacheSize);
    std::vector<double> cos_y(cacheSize), sin_y(cacheSize);
    std::vector<double> cos_z(cacheSize), sin_z(cacheSize);

    XYZ b1 = b1_vecRef[box];
    XYZ b2 = b2_vecRef[box];
    XYZ b3 = b3_vecRef[box];

    if (numFlatAtoms > 0) {
        build_tiny_cache(coords, kmax_val, numFlatAtoms, b1, b2, b3,
                         cos_x, sin_x, cos_y, sin_y, cos_z, sin_z);
    }

#if defined _OPENMP && _OPENMP >= 201511 // check if OpenMP version is 4.5
#pragma omp parallel for default(none) shared(lambda_Coul, charges, numFlatAtoms, kmax_val, kx_indRef, ky_indRef, kz_indRef, sumRref, sumIref, prefactRef, imageSizeRef, cos_x, sin_x, cos_y, sin_y, cos_z, sin_z) \
    firstprivate(lambdaSize, length, startAtom, box, iState) \
    reduction(+ : energyRecip[ : lambdaSize])
#endif
  for (int i = 0; i < (int)imageSizeRef[box]; i++) {
    double sumReal = 0.0;
    double sumImaginary = 0.0;

    int nx = std::abs(kx_indRef[box][i]);
    int ny = std::abs(ky_indRef[box][i]);
    int nz = std::abs(kz_indRef[box][i]);
    int sign_x = kx_indRef[box][i] < 0 ? -1 : 1;
    int sign_y = ky_indRef[box][i] < 0 ? -1 : 1;
    int sign_z = kz_indRef[box][i] < 0 ? -1 : 1;

    int nx_offset = nx * numFlatAtoms;
    int ny_offset = ny * numFlatAtoms;
    int nz_offset = nz * numFlatAtoms;

#pragma omp simd reduction(+ : sumReal, sumImaginary)
    for (int j = 0; j < numFlatAtoms; ++j) {
       double cx = cos_x[nx_offset + j];
       double sx = sin_x[nx_offset + j] * sign_x;
       double cy = cos_y[ny_offset + j];
       double sy = sin_y[ny_offset + j] * sign_y;
       double cz = cos_z[nz_offset + j];
       double sz = sin_z[nz_offset + j] * sign_z;

       double cxy = cx * cy - sx * sy;
       double sxy = sx * cy + cx * sy;
       double c = cxy * cz - sxy * sz;
       double s = sxy * cz + cxy * sz;

       sumReal += charges[j] * c;
       sumImaginary += charges[j] * s;
    }
    for (uint s = 0; s < lambdaSize; s++) {
      // Calculate the energy of other state
      double coefDiff = sqrt(lambda_Coul[s]) - sqrt(lambda_Coul[iState]);
      energyRecip[s] += prefactRef[box][i] *
                        ((sumRref[box][i] + coefDiff * sumReal) *
                             (sumRref[box][i] + coefDiff * sumReal) +
                         (sumIref[box][i] + coefDiff * sumImaginary) *
                             (sumIref[box][i] + coefDiff * sumImaginary));
    }
  }

  double energyRecipOld = sysPotRef.boxEnergy[box].recip;
  for (uint s = 0; s < lambdaSize; s++) {
    energyDiff[s].recip = energyRecip[s] - energyRecipOld;
  }
  // Calculate du/dl of Reciprocal for current state  with linear scaling
  // energy difference E(lambda =1) - E(lambda = 0)
  dUdL_Coul.recip += energyDiff[lambdaSize - 1].recip - energyDiff[0].recip;
  delete[] energyRecip;
}

void Ewald::RecipInit(uint box, BoxDimensions const &boxAxes) {
  GOMC_EVENT_START(1, GomcProfileEvent::RECIP_INIT);
  if (boxAxes.orthogonal[box])
    RecipInitOrth(box, boxAxes);
  else
    RecipInitNonOrth(box, boxAxes);

  GOMC_EVENT_STOP(1, GomcProfileEvent::RECIP_INIT);
}

// calculate reciprocal term in source box for swap move
// No need to scale the charge with lambda, since this function is not being
// called for free energy and NeMTMC
double Ewald::SwapSourceRecip(const cbmc::TrialMol &oldMol, const uint box,
                              const int molIndex) {
  double energyRecipNew = 0.0;
  double energyRecipOld = 0.0;

  if (box < BOXES_WITH_U_NB) {
    GOMC_EVENT_START(1, GomcProfileEvent::RECIP_SWAP_ENERGY);
    MoleculeKind const &thisKind = oldMol.GetKind();
    XYZArray molCoords = oldMol.GetCoords();
    uint length = thisKind.NumAtoms();
#ifdef GOMC_CUDA
    bool insert = false;
    std::vector<double> MolCharge;
    for (uint p = 0; p < length; p++) {
      MolCharge.push_back(thisKind.AtomCharge(p));
    }
    CallSwapReciprocalGPU(ff.particles->getCUDAVars(), molCoords, MolCharge,
                          imageSizeRef[box], sumRnew[box], sumInew[box], insert,
                          energyRecipNew, box);

#else
    uint startAtom = mols.MolStart(molIndex);
    std::vector<XYZ> coordsNew;
    std::vector<double> charges;
    for (uint p = 0; p < length; ++p) {
      if (!particleHasNoCharge[startAtom + p]) {
        coordsNew.push_back(molCoords.Get(p));
        charges.push_back(thisKind.AtomCharge(p));
      }
    }

    int numFlatAtoms = coordsNew.size();
    int kmax_val = kmax[box];
    int cacheSize = (kmax_val + 1) * numFlatAtoms;

    std::vector<double> cos_x_new(cacheSize), sin_x_new(cacheSize);
    std::vector<double> cos_y_new(cacheSize), sin_y_new(cacheSize);
    std::vector<double> cos_z_new(cacheSize), sin_z_new(cacheSize);

    XYZ b1 = b1_vecRef[box];
    XYZ b2 = b2_vecRef[box];
    XYZ b3 = b3_vecRef[box];

    if (numFlatAtoms > 0) {
      build_tiny_cache(coordsNew, kmax_val, numFlatAtoms, b1, b2, b3, cos_x_new,
                       sin_x_new, cos_y_new, sin_y_new, cos_z_new, sin_z_new);
    }

#ifdef _OPENMP
#pragma omp parallel for default(none)                                         \
    shared(box, charges, numFlatAtoms, kmax_val, kx_indRef, ky_indRef,         \
               kz_indRef, sumRnew, sumInew, sumRref, sumIref, prefactRef,      \
               imageSizeRef, cos_x_new, sin_x_new, cos_y_new, sin_y_new,       \
               cos_z_new, sin_z_new) reduction(+ : energyRecipNew)
#endif
    for (int i = 0; i < (int)imageSizeRef[box]; i++) {
      double sumRealNew = 0.0;
      double sumImaginaryNew = 0.0;

      int nx = std::abs(kx_indRef[box][i]);
      int ny = std::abs(ky_indRef[box][i]);
      int nz = std::abs(kz_indRef[box][i]);
      int sign_x = kx_indRef[box][i] < 0 ? -1 : 1;
      int sign_y = ky_indRef[box][i] < 0 ? -1 : 1;
      int sign_z = kz_indRef[box][i] < 0 ? -1 : 1;

      int nx_offset = nx * numFlatAtoms;
      int ny_offset = ny * numFlatAtoms;
      int nz_offset = nz * numFlatAtoms;

#pragma omp simd reduction(+ : sumRealNew, sumImaginaryNew)
      for (int j = 0; j < numFlatAtoms; ++j) {
        double cx = cos_x_new[nx_offset + j];
        double sx = sin_x_new[nx_offset + j] * sign_x;
        double cy = cos_y_new[ny_offset + j];
        double sy = sin_y_new[ny_offset + j] * sign_y;
        double cz = cos_z_new[nz_offset + j];
        double sz = sin_z_new[nz_offset + j] * sign_z;

        double cxy = cx * cy - sx * sy;
        double sxy = sx * cy + cx * sy;
        double cNew = cxy * cz - sxy * sz;
        double sNew = sxy * cz + cxy * sz;

        sumRealNew += charges[j] * cNew;
        sumImaginaryNew += charges[j] * sNew;
      }

      double deltaR = -sumRealNew;
      double deltaI = -sumImaginaryNew;

      sumRnew[box][i] = sumRref[box][i] + deltaR;
      sumInew[box][i] = sumIref[box][i] + deltaI;

      energyRecipNew += (deltaR * (2.0 * sumRref[box][i] + deltaR) +
                         deltaI * (2.0 * sumIref[box][i] + deltaI)) *
                        prefactRef[box][i];
    }
#endif
    GOMC_EVENT_STOP(1, GomcProfileEvent::RECIP_SWAP_ENERGY);
  }
  return energyRecipNew;
}

// calculate reciprocal term for inserting some molecules (kindA) in destination
// box and removing molecule (kindB) from destination box
double Ewald::MolExchangeReciprocal(const std::vector<cbmc::TrialMol> &newMol,
                                    const std::vector<cbmc::TrialMol> &oldMol,
                                    const std::vector<uint> &molIndexNew,
                                    const std::vector<uint> &molIndexOld,
                                    bool first_call) {
  double energyRecipNew = 0.0;
  double energyRecipOld = 0.0;
  // Change in reciprocal happens in the same box.
  uint box = newMol[0].GetBox();

  if (box < BOXES_WITH_U_NB) {
    GOMC_EVENT_START(1, GomcProfileEvent::RECIP_MEMC_ENERGY);
    uint lengthNew, lengthOld;
    MoleculeKind const &thisKindNew = newMol[0].GetKind();
    MoleculeKind const &thisKindOld = oldMol[0].GetKind();
    lengthNew = thisKindNew.NumAtoms();
    lengthOld = thisKindOld.NumAtoms();

    std::vector<XYZ> coordsNew, coordsOld;
    std::vector<double> chargesNew, chargesOld;

    for (uint m = 0; m < newMol.size(); m++) {
        uint newMoleculeIndex = molIndexNew[m];
        double lambdaCoef = GetLambdaCoef(newMoleculeIndex, box);
        for (uint p = 0; p < lengthNew; ++p) {
            unsigned long currentAtom = mols.MolStart(newMoleculeIndex) + p;
            if (!particleHasNoCharge[currentAtom]) {
                coordsNew.push_back(newMol[m].GetCoords().Get(p));
                chargesNew.push_back(thisKindNew.AtomCharge(p) * lambdaCoef);
            }
        }
    }

    for (uint m = 0; m < oldMol.size(); m++) {
        uint oldMoleculeIndex = molIndexOld[m];
        double lambdaCoef = GetLambdaCoef(oldMoleculeIndex, box);
        for (uint p = 0; p < lengthOld; ++p) {
            unsigned long currentAtom = mols.MolStart(oldMoleculeIndex) + p;
            if (!particleHasNoCharge[currentAtom]) {
                coordsOld.push_back(oldMol[m].GetCoords().Get(p));
                chargesOld.push_back(thisKindOld.AtomCharge(p) * lambdaCoef);
            }
        }
    }

    int numFlatAtomsNew = coordsNew.size();
    int numFlatAtomsOld = coordsOld.size();
    int kmax_val = kmax[box];

    int cacheSizeNew = (kmax_val + 1) * numFlatAtomsNew;
    std::vector<double> cos_x_new(cacheSizeNew), sin_x_new(cacheSizeNew);
    std::vector<double> cos_y_new(cacheSizeNew), sin_y_new(cacheSizeNew);
    std::vector<double> cos_z_new(cacheSizeNew), sin_z_new(cacheSizeNew);

    int cacheSizeOld = (kmax_val + 1) * numFlatAtomsOld;
    std::vector<double> cos_x_old(cacheSizeOld), sin_x_old(cacheSizeOld);
    std::vector<double> cos_y_old(cacheSizeOld), sin_y_old(cacheSizeOld);
    std::vector<double> cos_z_old(cacheSizeOld), sin_z_old(cacheSizeOld);

    XYZ b1 = b1_vecRef[box];
    XYZ b2 = b2_vecRef[box];
    XYZ b3 = b3_vecRef[box];

    if (numFlatAtomsNew > 0) {
        build_tiny_cache(coordsNew, kmax_val, numFlatAtomsNew, b1, b2, b3,
                         cos_x_new, sin_x_new, cos_y_new, sin_y_new, cos_z_new, sin_z_new);
    }
    if (numFlatAtomsOld > 0) {
        build_tiny_cache(coordsOld, kmax_val, numFlatAtomsOld, b1, b2, b3,
                         cos_x_old, sin_x_old, cos_y_old, sin_y_old, cos_z_old, sin_z_old);
    }

#ifdef _OPENMP
#pragma omp parallel for default(none)                                         \
    shared(box, first_call, chargesNew, chargesOld, numFlatAtomsNew, numFlatAtomsOld, kmax_val, \
           kx_indRef, ky_indRef, kz_indRef, sumRnew, sumInew, sumRref, sumIref, prefactRef, imageSizeRef, \
           cos_x_new, sin_x_new, cos_y_new, sin_y_new, cos_z_new, sin_z_new, \
           cos_x_old, sin_x_old, cos_y_old, sin_y_old, cos_z_old, sin_z_old) \
    reduction(+ : energyRecipNew)
#endif
    for (int i = 0; i < (int)imageSizeRef[box]; i++) {
      double sumRealNew = 0.0;
      double sumImaginaryNew = 0.0;

      int nx = std::abs(kx_indRef[box][i]);
      int ny = std::abs(ky_indRef[box][i]);
      int nz = std::abs(kz_indRef[box][i]);
      int sign_x = kx_indRef[box][i] < 0 ? -1 : 1;
      int sign_y = ky_indRef[box][i] < 0 ? -1 : 1;
      int sign_z = kz_indRef[box][i] < 0 ? -1 : 1;

      int nx_offset_new = nx * numFlatAtomsNew;
      int ny_offset_new = ny * numFlatAtomsNew;
      int nz_offset_new = nz * numFlatAtomsNew;

#pragma omp simd reduction(+ : sumRealNew, sumImaginaryNew)
      for (int j = 0; j < numFlatAtomsNew; ++j) {
         double cx = cos_x_new[nx_offset_new + j];
         double sx = sin_x_new[nx_offset_new + j] * sign_x;
         double cy = cos_y_new[ny_offset_new + j];
         double sy = sin_y_new[ny_offset_new + j] * sign_y;
         double cz = cos_z_new[nz_offset_new + j];
         double sz = sin_z_new[nz_offset_new + j] * sign_z;

         double cxy = cx * cy - sx * sy;
         double sxy = sx * cy + cx * sy;
         double cNew = cxy * cz - sxy * sz;
         double sNew = sxy * cz + cxy * sz;

         sumRealNew += chargesNew[j] * cNew;
         sumImaginaryNew += chargesNew[j] * sNew;
      }

      int nx_offset_old = nx * numFlatAtomsOld;
      int ny_offset_old = ny * numFlatAtomsOld;
      int nz_offset_old = nz * numFlatAtomsOld;

#pragma omp simd reduction(- : sumRealNew, sumImaginaryNew)
      for (int j = 0; j < numFlatAtomsOld; ++j) {
         double cx = cos_x_old[nx_offset_old + j];
         double sx = sin_x_old[nx_offset_old + j] * sign_x;
         double cy = cos_y_old[ny_offset_old + j];
         double sy = sin_y_old[ny_offset_old + j] * sign_y;
         double cz = cos_z_old[nz_offset_old + j];
         double sz = sin_z_old[nz_offset_old + j] * sign_z;

         double cxy = cx * cy - sx * sy;
         double sxy = sx * cy + cx * sy;
         double cOld = cxy * cz - sxy * sz;
         double sOld = sxy * cz + cxy * sz;

         sumRealNew -= chargesOld[j] * cOld;
         sumImaginaryNew -= chargesOld[j] * sOld;
      }

      // Update the new sum value based on the difference and previous sum
      // If this is the first call to this function within the same pair of
      // molecules, then use the ref variable to update new However, if this is
      // the second time calling it then use the previous result as reference
      if (first_call) {
        sumRnew[box][i] = sumRref[box][i] + sumRealNew;
        sumInew[box][i] = sumIref[box][i] + sumImaginaryNew;

        energyRecipNew += (sumRealNew * (2.0 * sumRref[box][i] + sumRealNew) +
                           sumImaginaryNew * (2.0 * sumIref[box][i] + sumImaginaryNew)) *
                          prefactRef[box][i];
      } else {
        double oldR = sumRnew[box][i];
        double oldI = sumInew[box][i];
        sumRnew[box][i] += sumRealNew;
        sumInew[box][i] += sumImaginaryNew;

        energyRecipNew += (sumRealNew * (2.0 * oldR + sumRealNew) +
                           sumImaginaryNew * (2.0 * oldI + sumImaginaryNew)) *
                          prefactRef[box][i];
      }
    }

    GOMC_EVENT_STOP(1, GomcProfileEvent::RECIP_MEMC_ENERGY);
  }

// Because MolExchangeReciprocal does not have a matching GPU function, this is
// a stub function to copy the CPU sumRnew and sumInew vectors to the GPU in
// case the move is accepted. If this function is ported to the GPU, this call
// should be moved to the beginning of the MolExchangeReciprocal function and
// called instead of running the CPU code.
#ifdef GOMC_CUDA
  CallMolExchangeReciprocalGPU(ff.particles->getCUDAVars(), imageSizeRef[box],
                               sumRnew[box], sumInew[box], box);
#endif

  // Return the difference between old and new reciprocal energies
  return energyRecipNew;
}

// restore cosMol and sinMol
void Ewald::RestoreMol(int molIndex) { return; }

// restore the whole cosMolRef & sinMolRef into cosMolBoxRecip & sinMolBoxRecip
void Ewald::exgMolCache() { return; }

// compare number of images in different boxes and select the largest one
uint Ewald::findLargeImage() {
  uint maxImg = 0;
  for (int b = 0; b < BOXES_WITH_U_NB; b++) {
    if (maxImg < imageSize[b])
      maxImg = imageSize[b];
  }
  return maxImg;
}

// backup the whole cosMolRef & sinMolRef into cosMolBoxRecip & sinMolBoxRecip
void Ewald::backupMolCache() { return; }

void Ewald::RecipInitOrth(uint box, BoxDimensions const &boxAxes) {
  uint counter = 0;
  int x, y, z, nkx_max, nky_max, nky_min, nkz_max, nkz_min;
  double alpsqr4 = 1.0 / (4.0 * ff.alphaSq[box]);
  XYZ constValue = boxAxes.axis.Get(box);
  constValue.Inverse();
  constValue *= 2.0 * M_PI;
  b1_vec[box] = XYZ(constValue.x, 0.0, 0.0);
  b2_vec[box] = XYZ(0.0, constValue.y, 0.0);
  b3_vec[box] = XYZ(0.0, 0.0, constValue.z);

  double vol = boxAxes.volume[box] / (4.0 * M_PI);
  nkx_max =
      int(ff.recip_rcut[box] * boxAxes.axis.Get(box).x / (2.0 * M_PI)) + 1;
  nky_max =
      int(ff.recip_rcut[box] * boxAxes.axis.Get(box).y / (2.0 * M_PI)) + 1;
  nkz_max =
      int(ff.recip_rcut[box] * boxAxes.axis.Get(box).z / (2.0 * M_PI)) + 1;
  kmax[box] = std::max(std::max(nkx_max, nky_max), std::max(nky_max, nkz_max));

  for (x = 0; x <= nkx_max; x++) {
    if (x == 0.0)
      nky_min = 0;
    else
      nky_min = -nky_max;

    for (y = nky_min; y <= nky_max; y++) {
      if (x == 0.0 && y == 0.0)
        nkz_min = 1;
      else
        nkz_min = -nkz_max;

      for (z = nkz_min; z <= nkz_max; z++) {
        double kX = constValue.x * x;
        double kY = constValue.y * y;
        double kZ = constValue.z * z;
        double ksqr = kX * kX + kY * kY + kZ * kZ;

        if (ksqr < ff.recip_rcut_Sq[box]) {
          kx[box][counter] = kX;
          ky[box][counter] = kY;
          kz[box][counter] = kZ;
          kx_ind[box][counter] = x;
          ky_ind[box][counter] = y;
          kz_ind[box][counter] = z;
          hsqr[box][counter] = ksqr;
          prefact[box][counter] =
              num::qqFact * exp(-ksqr * alpsqr4) / (ksqr * vol);
          counter++;
        }
      }
    }
  }

  imageSize[box] = counter;

  if (counter > imageTotal) {
    std::cout << "Error: Kmax exceeded due to large change in system volume.\n";
    std::cout << "Restart the simulation from restart files.\n";
    exit(EXIT_FAILURE);
  }
}

void Ewald::RecipInitNonOrth(uint box, BoxDimensions const &boxAxes) {
  uint counter = 0;
  int x, y, z, nkx_max, nky_max, nky_min, nkz_max, nkz_min;
  double alpsqr4 = 1.0 / (4.0 * ff.alphaSq[box]);
  XYZArray cellB(boxAxes.cellBasis[box]);
  cellB.Scale(0, boxAxes.axis.Get(box).x);
  cellB.Scale(1, boxAxes.axis.Get(box).y);
  cellB.Scale(2, boxAxes.axis.Get(box).z);
  XYZArray cellB_Inv(3);
  double det = cellB.AdjointMatrix(cellB_Inv);
  cellB_Inv.ScaleRange(0, 3, (2.0 * M_PI) / det);
  b1_vec[box] = cellB_Inv.Get(0);
  b2_vec[box] = cellB_Inv.Get(1);
  b3_vec[box] = cellB_Inv.Get(2);

  double vol = boxAxes.volume[box] / (4.0 * M_PI);
  nkx_max =
      int(ff.recip_rcut[box] * boxAxes.axis.Get(box).x / (2.0 * M_PI)) + 1;
  nky_max =
      int(ff.recip_rcut[box] * boxAxes.axis.Get(box).y / (2.0 * M_PI)) + 1;
  nkz_max =
      int(ff.recip_rcut[box] * boxAxes.axis.Get(box).z / (2.0 * M_PI)) + 1;
  kmax[box] = std::max(std::max(nkx_max, nky_max), std::max(nky_max, nkz_max));

  for (x = 0; x <= nkx_max; x++) {
    if (x == 0.0)
      nky_min = 0;
    else
      nky_min = -nky_max;

    for (y = nky_min; y <= nky_max; y++) {
      if (x == 0.0 && y == 0.0)
        nkz_min = 1;
      else
        nkz_min = -nkz_max;

      for (z = nkz_min; z <= nkz_max; z++) {
        double kX = Dot(cellB_Inv.Get(0), XYZ(x, y, z));
        double kY = Dot(cellB_Inv.Get(1), XYZ(x, y, z));
        double kZ = Dot(cellB_Inv.Get(2), XYZ(x, y, z));
        double ksqr = kX * kX + kY * kY + kZ * kZ;

        if (ksqr < ff.recip_rcut_Sq[box]) {
          kx[box][counter] = kX;
          ky[box][counter] = kY;
          kz[box][counter] = kZ;
          kx_ind[box][counter] = x;
          ky_ind[box][counter] = y;
          kz_ind[box][counter] = z;
          hsqr[box][counter] = ksqr;
          prefact[box][counter] =
              num::qqFact * exp(-ksqr * alpsqr4) / (ksqr * vol);
          counter++;
        }
      }
    }
  }

  imageSize[box] = counter;

  if (counter > imageTotal) {
    std::cout << "Error: Kmax exceeded due to large change in system volume.\n";
    std::cout << "Restart the simulation from restart files.\n";
    exit(EXIT_FAILURE);
  }
}

// estimate number of vectors
void Ewald::RecipCountInit(uint box, BoxDimensions const &boxAxes) {
  uint counter = 0;
  int x, y, z, nkx_max, nky_max, nky_min, nkz_max, nkz_min;
  double ksqr, excess, kX, kY, kZ;
  XYZArray cellB(boxAxes.cellBasis[box]);
  XYZ constValue = boxAxes.axis.Get(box);
#if ENSEMBLE == GEMC
  excess = 1.25;
#elif ENSEMBLE == NPT
  excess = 1.5;
#else
  excess = 1.00;
#endif
  constValue *= excess;
  cellB.Scale(0, constValue.x);
  cellB.Scale(1, constValue.y);
  cellB.Scale(2, constValue.z);
  XYZArray cellB_Inv(3);
  double det = cellB.AdjointMatrix(cellB_Inv);
  cellB_Inv.ScaleRange(0, 3, (2.0 * M_PI) / det);

  nkx_max = int(ff.recip_rcut[box] * constValue.x / (2.0 * M_PI)) + 1;
  nky_max = int(ff.recip_rcut[box] * constValue.y / (2.0 * M_PI)) + 1;
  nkz_max = int(ff.recip_rcut[box] * constValue.z / (2.0 * M_PI)) + 1;

  for (x = 0; x <= nkx_max; x++) {
    if (x == 0.0)
      nky_min = 0;
    else
      nky_min = -nky_max;

    for (y = nky_min; y <= nky_max; y++) {
      if (x == 0.0 && y == 0.0)
        nkz_min = 1;
      else
        nkz_min = -nkz_max;

      for (z = nkz_min; z <= nkz_max; z++) {
        kX = Dot(cellB_Inv.Get(0), XYZ(x, y, z));
        kY = Dot(cellB_Inv.Get(1), XYZ(x, y, z));
        kZ = Dot(cellB_Inv.Get(2), XYZ(x, y, z));
        ksqr = kX * kX + kY * kY + kZ * kZ;

        if (ksqr < ff.recip_rcut_Sq[box]) {
          counter++;
        }
      }
    }
  }
  imageSize[box] = counter;
}

// back up reciprocal value to Ref (will be called during initialization)
void Ewald::SetRecipRef(uint box) {
#ifdef _OPENMP
#pragma omp parallel sections default(none) shared(box)
  {
#pragma omp section
    std::memcpy(sumRref[box], sumRnew[box], sizeof(double) * imageSize[box]);
#pragma omp section
    std::memcpy(sumIref[box], sumInew[box], sizeof(double) * imageSize[box]);
#pragma omp section
    std::memcpy(kxRef[box], kx[box], sizeof(double) * imageSize[box]);
#pragma omp section
    std::memcpy(kyRef[box], ky[box], sizeof(double) * imageSize[box]);
#pragma omp section
    std::memcpy(kzRef[box], kz[box], sizeof(double) * imageSize[box]);
#pragma omp section
    std::memcpy(kx_indRef[box], kx_ind[box], sizeof(int) * imageSize[box]);
#pragma omp section
    std::memcpy(ky_indRef[box], ky_ind[box], sizeof(int) * imageSize[box]);
#pragma omp section
    std::memcpy(kz_indRef[box], kz_ind[box], sizeof(int) * imageSize[box]);
#pragma omp section
    std::memcpy(hsqrRef[box], hsqr[box], sizeof(double) * imageSize[box]);
#pragma omp section
    std::memcpy(prefactRef[box], prefact[box], sizeof(double) * imageSize[box]);
  }
#else
  std::memcpy(sumRref[box], sumRnew[box], sizeof(double) * imageSize[box]);
  std::memcpy(sumIref[box], sumInew[box], sizeof(double) * imageSize[box]);
  std::memcpy(kxRef[box], kx[box], sizeof(double) * imageSize[box]);
  std::memcpy(kyRef[box], ky[box], sizeof(double) * imageSize[box]);
  std::memcpy(kzRef[box], kz[box], sizeof(double) * imageSize[box]);
  std::memcpy(kx_indRef[box], kx_ind[box], sizeof(int) * imageSize[box]);
  std::memcpy(ky_indRef[box], ky_ind[box], sizeof(int) * imageSize[box]);
  std::memcpy(kz_indRef[box], kz_ind[box], sizeof(int) * imageSize[box]);
  std::memcpy(hsqrRef[box], hsqr[box], sizeof(double) * imageSize[box]);
  std::memcpy(prefactRef[box], prefact[box], sizeof(double) * imageSize[box]);
#endif
  b1_vecRef[box] = b1_vec[box];
  b2_vecRef[box] = b2_vec[box];
  b3_vecRef[box] = b3_vec[box];
#ifdef GOMC_CUDA
  CopyCurrentToRefCUDA(ff.particles->getCUDAVars(), box, imageSize[box]);
#endif
  imageSizeRef[box] = imageSize[box];
}

// calculate correction term for a molecule, with system lambda
double Ewald::MolCorrection(uint molIndex, uint box) const {
  if (box >= BOXES_WITH_U_NB)
    return 0.0;

  GOMC_EVENT_START(1, GomcProfileEvent::CORR_MOL);
  double dist, distSq;
  double correction = 0.0;
  XYZ virComponents;

  MoleculeKind &thisKind = mols.kinds[mols.kIndex[molIndex]];
  uint atomSize = thisKind.NumAtoms();
  uint start = mols.MolStart(molIndex);
  double lambdaCoef = GetLambdaCoef(molIndex, box);

  for (uint i = 0; i < atomSize; i++) {
    if (particleHasNoCharge[start + i]) {
      continue;
    }
    for (uint j = i + 1; j < atomSize; j++) {
      currentAxes.InRcut(distSq, virComponents, currentCoords, start + i,
                         start + j, box);
      dist = sqrt(distSq);
      correction += (thisKind.AtomCharge(i) * thisKind.AtomCharge(j) *
                     erf(ff.alpha[box] * dist) / dist);
    }
  }

  GOMC_EVENT_STOP(1, GomcProfileEvent::CORR_MOL);
  return -1.0 * num::qqFact * correction * lambdaCoef * lambdaCoef;
}

// It's called in free energy calculation to calculate the change in
// correction energy in all lambda states
void Ewald::ChangeCorrection(Energy *energyDiff, Energy &dUdL_Coul,
                             const std::vector<double> &lambda_Coul,
                             const uint iState, const uint molIndex,
                             const uint box) const {
  uint atomSize = mols.GetKind(molIndex).NumAtoms();
  uint start = mols.MolStart(molIndex);
  uint lambdaSize = lambda_Coul.size();
  double distSq, dist, correction = 0.0;
  XYZ virComponents;

  // Calculate the correction energy with lambda = 1
  for (uint i = 0; i < atomSize; i++) {
    if (particleHasNoCharge[start + i]) {
      continue;
    }

    for (uint j = i + 1; j < atomSize; j++) {
      distSq = 0.0;
      currentAxes.InRcut(distSq, virComponents, currentCoords, start + i,
                         start + j, box);
      dist = sqrt(distSq);
      correction += (particleCharge[i + start] * particleCharge[j + start] *
                     erf(ff.alpha[box] * dist) / dist);
    }
  }
  correction *= -1.0 * num::qqFact;
  // Calculate the energy difference for each lambda state
  for (uint s = 0; s < lambdaSize; s++) {
    double coefDiff = lambda_Coul[s] - lambda_Coul[iState];
    energyDiff[s].correction += coefDiff * correction;
  }
  // Calculate du/dl of correction for current state, for linear scaling
  dUdL_Coul.correction += correction;
}

// calculate self term for a box, using system lambda
double Ewald::BoxSelf(uint box) const {
  if (box >= BOXES_WITH_U_NB)
    return 0.0;

  GOMC_EVENT_START(1, GomcProfileEvent::SELF_BOX);
  double self = 0.0;
  double lambdaCoef = 1.0;

  for (uint i = 0; i < mols.GetKindsCount(); i++) {
    MoleculeKind const &thisKind = mols.kinds[i];
    const uint length = thisKind.NumAtoms();
    uint molNum = molLookup.NumKindInBox(i, box);
    if (lambdaRef.KindIsFractional(i, box)) {
      // If a molecule is fractional, we subtract the fractional molecule and
      // add it later
      --molNum;
      // returns lambda and not sqrt(lambda)
      lambdaCoef = lambdaRef.GetLambdaCoulomb(i, box);
    }

    double molSelfEnergy = 0.0;
    for (uint j = 0; j < length; j++) {
      molSelfEnergy += (thisKind.AtomCharge(j) * thisKind.AtomCharge(j));
    }
    self += (molSelfEnergy * molNum);
    if (lambdaRef.KindIsFractional(i, box)) {
      // Add the fractional molecule part
      self += (molSelfEnergy * lambdaCoef);
    }
  }

  // M_2_SQRTPI is 2/sqrt(PI), so need to multiply by 0.5 to get sqrt(PI)
  self *= -1.0 * ff.alpha[box] * num::qqFact * M_2_SQRTPI * 0.5;

  GOMC_EVENT_STOP(1, GomcProfileEvent::SELF_BOX);
  return self;
}

// NOTE: The calculation of W12, W13, W23 is expensive and would not be
// required for pressure and surface tension calculation. So, they have been
// commented out. In case you need to calculate them, uncomment them.
Virial Ewald::VirialReciprocal(Virial &virial, uint box) const {
  Virial tempVir = virial;
  if (box >= BOXES_WITH_U_NB)
    return tempVir;

  GOMC_EVENT_START(1, GomcProfileEvent::RECIP_BOX_VIRIAL);
  double wT11 = 0.0, wT12 = 0.0, wT13 = 0.0;
  double wT22 = 0.0, wT23 = 0.0, wT33 = 0.0;

  double constVal = 1.0 / (4.0 * ff.alphaSq[box]);
  double lambdaCoef;
  uint p, length, startAtom, atom;

  MoleculeLookup::box_iterator thisMol = molLookup.BoxBegin(box),
                               end = molLookup.BoxEnd(box);

  XYZ atomC, comC, diffC;

#ifdef GOMC_CUDA
  int numberOfAtoms = 0, atomIndex = 0;

  for (int k = 0; k < (int)mols.GetKindsCount(); k++) {
    MoleculeKind const &thisKind = mols.kinds[k];
    numberOfAtoms += thisKind.NumAtoms() * molLookup.NumKindInBox(k, box);
  }

  XYZArray thisBoxCoords(numberOfAtoms);
  XYZArray thisBoxCOMDiff(numberOfAtoms);
  std::vector<double> chargeBox;

  while (thisMol != end) {
    length = mols.GetKind(*thisMol).NumAtoms();
    startAtom = mols.MolStart(*thisMol);
    comC = currentCOM.Get(*thisMol);
    lambdaCoef = GetLambdaCoef(*thisMol, box);

    for (p = 0; p < length; p++) {
      atom = startAtom + p;
      // compute the vector of the bead to the COM (p)
      // need to unwrap the atom coordinate
      atomC = currentCoords.Get(atom);
      currentAxes.UnwrapPBC(atomC, box, comC);
      diffC = atomC - comC;

      thisBoxCoords.Set(atomIndex, atomC);
      thisBoxCOMDiff.Set(atomIndex, diffC);
      // scale the charge with lambda
      chargeBox.push_back(particleCharge[atom] * lambdaCoef);
      atomIndex++;
    }
    ++thisMol;
  }

  CallVirialReciprocalGPU(ff.particles->getCUDAVars(), thisBoxCoords,
                          thisBoxCOMDiff, chargeBox, wT11, wT12, wT13, wT22,
                          wT23, wT33, imageSizeRef[box], constVal, box);
#else
  // `simd` as well as `parallel for`: without it icpx keeps this scalar, the
  // same way it did in BoxReciprocalSetup -- it will not reassociate the
  // floating-point reduction at -O3 and we do not build with fast-math. The
  // body is a straight k-vector sweep with unit-stride loads, so the only
  // thing that was ever holding it back was permission.
#ifdef _OPENMP
#pragma omp parallel for simd default(none) shared(box, constVal)              \
    reduction(+ : wT11, wT22, wT33)
#endif
  for (int i = 0; i < (int)imageSizeRef[box]; i++) {
    double factor = prefactRef[box][i] * (sumRref[box][i] * sumRref[box][i] +
                                          sumIref[box][i] * sumIref[box][i]);

    wT11 += factor * (1.0 - 2.0 * (constVal + 1.0 / hsqrRef[box][i]) *
                                kxRef[box][i] * kxRef[box][i]);

    wT22 += factor * (1.0 - 2.0 * (constVal + 1.0 / hsqrRef[box][i]) *
                                kyRef[box][i] * kyRef[box][i]);

    wT33 += factor * (1.0 - 2.0 * (constVal + 1.0 / hsqrRef[box][i]) *
                                kzRef[box][i] * kzRef[box][i]);
  }

  // Intramolecular part
  std::vector<XYZ> flatCoords;
  std::vector<XYZ> flatDiffC;
  std::vector<double> flatCharges;

  while (thisMol != end) {
    length = mols.GetKind(*thisMol).NumAtoms();
    startAtom = mols.MolStart(*thisMol);
    comC = currentCOM.Get(*thisMol);
    lambdaCoef = GetLambdaCoef(*thisMol, box);

    for (p = 0; p < length; p++) {
      atom = startAtom + p;
      if (particleHasNoCharge[atom]) {
        continue;
      }
      // compute the vector of the bead to the COM (p)
      // need to unwrap the atom coordinate
      atomC = currentCoords.Get(atom);
      currentAxes.UnwrapPBC(atomC, box, comC);
      diffC = atomC - comC;
      // scale the charge with lambda for Free energy calc
      double charge = particleCharge[atom] * lambdaCoef;

      flatCoords.push_back(currentCoords.Get(atom));
      flatDiffC.push_back(diffC);
      flatCharges.push_back(charge);
    }
    ++thisMol;
  }

  int numFlatAtoms = flatCoords.size();
  int kmax_val = kmax[box];
  int cacheSize = (kmax_val + 1) * numFlatAtoms;

  std::vector<double> cos_x(cacheSize), sin_x(cacheSize);
  std::vector<double> cos_y(cacheSize), sin_y(cacheSize);
  std::vector<double> cos_z(cacheSize), sin_z(cacheSize);

  XYZ b1 = b1_vecRef[box];
  XYZ b2 = b2_vecRef[box];
  XYZ b3 = b3_vecRef[box];

  if (numFlatAtoms > 0) {
      build_tiny_cache(flatCoords, kmax_val, numFlatAtoms, b1, b2, b3,
                       cos_x, sin_x, cos_y, sin_y, cos_z, sin_z);
  }

#ifdef _OPENMP
#pragma omp parallel for default(none) shared(box, numFlatAtoms, kmax_val, kx_indRef, ky_indRef, kz_indRef, sumRref, sumIref, prefactRef, imageSizeRef, cos_x, sin_x, cos_y, sin_y, cos_z, sin_z, flatCharges, flatDiffC, kxRef, kyRef, kzRef) \
    reduction(+ : wT11, wT22, wT33)
#endif
  for (int i = 0; i < (int)imageSizeRef[box]; i++) {
    int nx = std::abs(kx_indRef[box][i]);
    int ny = std::abs(ky_indRef[box][i]);
    int nz = std::abs(kz_indRef[box][i]);
    int sign_x = kx_indRef[box][i] < 0 ? -1 : 1;
    int sign_y = ky_indRef[box][i] < 0 ? -1 : 1;
    int sign_z = kz_indRef[box][i] < 0 ? -1 : 1;

    int nx_offset = nx * numFlatAtoms;
    int ny_offset = ny * numFlatAtoms;
    int nz_offset = nz * numFlatAtoms;

    double sumI = sumIref[box][i];
    double sumR = sumRref[box][i];
    double prefact = prefactRef[box][i] * 2.0;

    double temp_wT11 = 0.0;
    double temp_wT22 = 0.0;
    double temp_wT33 = 0.0;

#pragma omp simd reduction(+ : temp_wT11, temp_wT22, temp_wT33)
    for (int j = 0; j < numFlatAtoms; ++j) {
       double cx = cos_x[nx_offset + j];
       double sx = sin_x[nx_offset + j] * sign_x;
       double cy = cos_y[ny_offset + j];
       double sy = sin_y[ny_offset + j] * sign_y;
       double cz = cos_z[nz_offset + j];
       double sz = sin_z[nz_offset + j] * sign_z;

       double cxy = cx * cy - sx * sy;
       double sxy = sx * cy + cx * sy;
       double c = cxy * cz - sxy * sz;
       double s = sxy * cz + cxy * sz;

       double factor = prefact * (sumI * c - sumR * s) * flatCharges[j];

       temp_wT11 += factor * (kxRef[box][i] * flatDiffC[j].x);
       temp_wT22 += factor * (kyRef[box][i] * flatDiffC[j].y);
       temp_wT33 += factor * (kzRef[box][i] * flatDiffC[j].z);
    }
    wT11 += temp_wT11;
    wT22 += temp_wT22;
    wT33 += temp_wT33;
  }
#endif

  // set the all tensor values
  tempVir.recipTens[0][0] = wT11;
  tempVir.recipTens[0][1] = wT12;
  tempVir.recipTens[0][2] = wT13;

  tempVir.recipTens[1][0] = wT12;
  tempVir.recipTens[1][1] = wT22;
  tempVir.recipTens[1][2] = wT23;

  tempVir.recipTens[2][0] = wT13;
  tempVir.recipTens[2][1] = wT23;
  tempVir.recipTens[2][2] = wT33;

  // setting virial of reciprocal space
  tempVir.recip = wT11 + wT22 + wT33;
  GOMC_EVENT_STOP(1, GomcProfileEvent::RECIP_BOX_VIRIAL);

  return tempVir;
}

// calculate correction term for a molecule with lambda = 1
// It's called when the molecule configuration changes, moleculeTransfer, MEMC
// It never been called in Free Energy calculation, because we are in
// NVT and NPT ensemble
double Ewald::SwapCorrection(const cbmc::TrialMol &trialMol) const {
  uint box = trialMol.GetBox();
  if (box >= BOXES_WITH_U_NB)
    return 0.0;

  GOMC_EVENT_START(1, GomcProfileEvent::CORR_SWAP);
  double distSq;
  double correction = 0.0;
  XYZ virComponents;
  const MoleculeKind &thisKind = trialMol.GetKind();
  uint atomSize = thisKind.NumAtoms();

  for (uint i = 0; i < atomSize; i++) {
    for (uint j = i + 1; j < atomSize; j++) {
      currentAxes.InRcut(distSq, virComponents, trialMol.GetCoords(), i, j,
                         box);

      double dist = sqrt(distSq);
      correction -= (thisKind.AtomCharge(i) * thisKind.AtomCharge(j) *
                     erf(ff.alpha[box] * dist) / dist);
    }
  }
  GOMC_EVENT_STOP(1, GomcProfileEvent::CORR_SWAP);
  return num::qqFact * correction;
}

// calculate correction term for a molecule with system lambda
// It's called when the molecule configuration changes, regrowth, crankshaft,
// IntraSwap, IntraMEMC ...
double Ewald::SwapCorrection(const cbmc::TrialMol &trialMol,
                             const uint molIndex) const {
  uint box = trialMol.GetBox();
  if (box >= BOXES_WITH_U_NB)
    return 0.0;

  GOMC_EVENT_START(1, GomcProfileEvent::CORR_SWAP);
  double dist, distSq;
  double correction = 0.0;
  XYZ virComponents;
  const MoleculeKind &thisKind = trialMol.GetKind();
  uint atomSize = thisKind.NumAtoms();
  uint start = mols.MolStart(molIndex);
  double lambdaCoef = GetLambdaCoef(molIndex, box);

  for (uint i = 0; i < atomSize; i++) {
    if (particleHasNoCharge[start + i]) {
      continue;
    }
    for (uint j = i + 1; j < atomSize; j++) {
      currentAxes.InRcut(distSq, virComponents, trialMol.GetCoords(), i, j,
                         box);

      dist = sqrt(distSq);
      correction -= (thisKind.AtomCharge(i) * thisKind.AtomCharge(j) *
                     erf(ff.alpha[box] * dist) / dist);
    }
  }
  GOMC_EVENT_STOP(1, GomcProfileEvent::CORR_SWAP);
  return num::qqFact * correction * lambdaCoef * lambdaCoef;
}

// It's called if we transfer one molecule from one box to another
// No need to scale the charge with lambda, since this function is not being
// called from free energy or NeMTMC
double Ewald::SwapSelf(const cbmc::TrialMol &trialMol) const {
  uint box = trialMol.GetBox();
  if (box >= BOXES_WITH_U_NB)
    return 0.0;

  GOMC_EVENT_START(1, GomcProfileEvent::SELF_SWAP);
  MoleculeKind const &thisKind = trialMol.GetKind();
  uint atomSize = thisKind.NumAtoms();
  double en_self = 0.0;

  for (uint i = 0; i < atomSize; i++) {
    en_self -= (thisKind.AtomCharge(i) * thisKind.AtomCharge(i));
  }
  GOMC_EVENT_STOP(1, GomcProfileEvent::SELF_SWAP);
  // M_2_SQRTPI is 2/sqrt(PI), so need to multiply by 0.5 to get sqrt(PI)
  return (en_self * ff.alpha[box] * num::qqFact * M_2_SQRTPI * 0.5);
}

// It's called in free energy calculation to calculate the change in
// self energy in all lambda states
void Ewald::ChangeSelf(Energy *energyDiff, Energy &dUdL_Coul,
                       const std::vector<double> &lambda_Coul,
                       const uint iState, const uint molIndex,
                       const uint box) const {
  uint atomSize = mols.GetKind(molIndex).NumAtoms();
  uint start = mols.MolStart(molIndex);
  uint lambdaSize = lambda_Coul.size();
  double en_self = 0.0;
  // Calculate the self energy with lambda = 1
  for (uint i = 0; i < atomSize; i++) {
    en_self += (particleCharge[i + start] * particleCharge[i + start]);
  }
  // M_2_SQRTPI is 2/sqrt(PI), so need to multiply by 0.5 to get sqrt(PI)
  en_self *= -1.0 * ff.alpha[box] * num::qqFact * M_2_SQRTPI * 0.5;

  // Calculate the energy difference for each lambda state
  for (uint s = 0; s < lambdaSize; s++) {
    double coefDiff = lambda_Coul[s] - lambda_Coul[iState];
    energyDiff[s].self += coefDiff * en_self;
  }
  // Calculate du/dl of self for current state, for linear scaling
  dUdL_Coul.self += en_self;
}

// update reciprocal values
void Ewald::UpdateRecip(uint box) {
  if (box >= BOXES_WITH_U_NB)
    return;

  double *tempR, *tempI;
  tempR = sumRnew[box];
  tempI = sumInew[box];
  sumRnew[box] = sumRref[box];
  sumInew[box] = sumIref[box];
  sumRref[box] = tempR;
  sumIref[box] = tempI;
#ifdef GOMC_CUDA
  UpdateRecipCUDA(ff.particles->getCUDAVars(), box);
#endif
}

// copy reciprocal values from ref to new
// Used to reinitialize these two arrays for MultiParticle moves so that the
// forces can be computed using the current positions, before making the MP
// move. The other option would be to create different versions of these
// functions to access SumIref and SumRref instead of SumInew and SumRnew.
void Ewald::CopyRecip(uint box) {
  if (box >= BOXES_WITH_U_NB)
    return;

#ifdef _OPENMP
#pragma omp parallel sections default(none) shared(box)
  {
#pragma omp section
    std::memcpy(sumRnew[box], sumRref[box], sizeof(double) * imageSizeRef[box]);
#pragma omp section
    std::memcpy(sumInew[box], sumIref[box], sizeof(double) * imageSizeRef[box]);
  }
#else
  std::memcpy(sumRnew[box], sumRref[box], sizeof(double) * imageSizeRef[box]);
  std::memcpy(sumInew[box], sumIref[box], sizeof(double) * imageSizeRef[box]);
#endif
#ifdef GOMC_CUDA
  CopyRefToNewCUDA(ff.particles->getCUDAVars(), box, imageSizeRef[box]);
#endif
}

void Ewald::UpdateRecipVec(uint box) {
  double *tempKx, *tempKy, *tempKz, *tempHsqr, *tempPrefact;
  int *tempKx_ind, *tempKy_ind, *tempKz_ind;
  XYZ tempB1, tempB2, tempB3;

  tempKx = kxRef[box];
  tempKy = kyRef[box];
  tempKz = kzRef[box];
  tempHsqr = hsqrRef[box];
  tempPrefact = prefactRef[box];
  tempKx_ind = kx_indRef[box];
  tempKy_ind = ky_indRef[box];
  tempKz_ind = kz_indRef[box];
  tempB1 = b1_vecRef[box];
  tempB2 = b2_vecRef[box];
  tempB3 = b3_vecRef[box];

  kxRef[box] = kx[box];
  kyRef[box] = ky[box];
  kzRef[box] = kz[box];
  hsqrRef[box] = hsqr[box];
  prefactRef[box] = prefact[box];
  kx_indRef[box] = kx_ind[box];
  ky_indRef[box] = ky_ind[box];
  kz_indRef[box] = kz_ind[box];
  b1_vecRef[box] = b1_vec[box];
  b2_vecRef[box] = b2_vec[box];
  b3_vecRef[box] = b3_vec[box];

  kx[box] = tempKx;
  ky[box] = tempKy;
  kz[box] = tempKz;
  hsqr[box] = tempHsqr;
  prefact[box] = tempPrefact;
  kx_ind[box] = tempKx_ind;
  ky_ind[box] = tempKy_ind;
  kz_ind[box] = tempKz_ind;
  b1_vec[box] = tempB1;
  b2_vec[box] = tempB2;
  b3_vec[box] = tempB3;

  imageSizeRef[box] = imageSize[box];

#ifdef GOMC_CUDA
  UpdateRecipVecCUDA(ff.particles->getCUDAVars(), box);
#endif
}

void compareDouble(const double &x, const double &y, const int &i) {
  if (std::fabs(x - y) > 1e-15) {
    printf("%d: %lf != %lf\n", i, x, y);
  }
}

// calculate reciprocal force term for a box with molCoords
void Ewald::BoxForceReciprocal(XYZArray const &molCoords,
                               XYZArray &atomForceRec, XYZArray &molForceRec,
                               uint box) {
  if (multiParticleEnabled && (box < BOXES_WITH_U_NB)) {
    GOMC_EVENT_START(1, GomcProfileEvent::RECIP_BOX_FORCE);
    // M_2_SQRTPI is 2/sqrt(PI)
    double constValue = ff.alpha[box] * M_2_SQRTPI;

#ifdef GOMC_CUDA
    bool *particleUsed;
    particleUsed = new bool[atomForceRec.Count()];
    memset(static_cast<void *>(particleUsed), false,
           atomForceRec.Count() * sizeof(bool));
#if ENSEMBLE == GEMC || ENSEMBLE == GCMC
    memset(static_cast<void *>(particleUsed), false,
           atomForceRec.Count() * sizeof(bool));
    MoleculeLookup::box_iterator thisMol = molLookup.BoxBegin(box);
    MoleculeLookup::box_iterator end = molLookup.BoxEnd(box);
    while (thisMol != end) {
      uint molIndex = *thisMol;
      uint length = mols.GetKind(molIndex).NumAtoms();
      uint start = mols.MolStart(molIndex);
      for (uint p = 0; p < length; p++) {
        atomForceRec.Set(start + p, 0.0, 0.0, 0.0);
        particleUsed[start + p] = true;
      }
      molForceRec.Set(molIndex, 0.0, 0.0, 0.0);
      ++thisMol;
    }
#else
    // Only one box, so clear all atoms and molecules and mark all particles as
    // Used
    atomForceRec.Reset();
    molForceRec.Reset();
    memset(static_cast<void *>(particleUsed), true,
           atomForceRec.Count() * sizeof(bool));
#endif

    CallBoxForceReciprocalGPU(
        ff.particles->getCUDAVars(), atomForceRec, molForceRec, particleCharge,
        particleMol, particleHasNoCharge, particleUsed, startMol, lengthMol,
        constValue, imageSizeRef[box], molCoords, currentAxes, box);
    delete[] particleUsed;
#else
    // molecule iterator
    MoleculeLookup::box_iterator thisMol = molLookup.BoxBegin(box);
    MoleculeLookup::box_iterator end = molLookup.BoxEnd(box);

    std::vector<XYZ> flatCoords;
    std::vector<double> flatCharges;
    std::vector<uint> flatAtomIndices;

    while (thisMol != end) {
      uint molIndex = *thisMol;
      uint length, start, p;
      double distSq;
      XYZ distVect;
      molForceRec.Set(molIndex, 0.0, 0.0, 0.0);
      length = mols.GetKind(molIndex).NumAtoms();
      start = mols.MolStart(molIndex);
      double lambdaCoef = GetLambdaCoef(molIndex, box);

      for (p = start; p < start + length; p++) {
        double X = 0.0, Y = 0.0, Z = 0.0;

        if (!particleHasNoCharge[p]) {
          // subtract the intra forces(correction)
          for (uint j = start; j < start + length; j++) {
            // no self term in force
            if (p != j) {
              currentAxes.InRcut(distSq, distVect, molCoords, p, j, box);
              double dist = sqrt(distSq);
              double expConstValue = exp(-1.0 * ff.alphaSq[box] * distSq);
              double qiqj = particleCharge[p] * particleCharge[j] * num::qqFact;
              double intraForce = qiqj * lambdaCoef * lambdaCoef / distSq;
              intraForce *= ((erf(ff.alpha[box] * dist) / dist) -
                             constValue * expConstValue);
              X -= intraForce * distVect.x;
              Y -= intraForce * distVect.y;
              Z -= intraForce * distVect.z;
            }
          }
          flatCoords.push_back(molCoords.Get(p));
          flatCharges.push_back(particleCharge[p] * lambdaCoef);
          flatAtomIndices.push_back(p);
        }
        atomForceRec.Set(p, X, Y, Z);
        molForceRec.Add(molIndex, X, Y, Z);
      }
      ++thisMol;
    }

    int numFlatAtoms = flatCoords.size();
    if (numFlatAtoms > 0) {
      int kmax_val = kmax[box];
      int cacheSize = (kmax_val + 1) * numFlatAtoms;

      std::vector<double> cos_x(cacheSize), sin_x(cacheSize);
      std::vector<double> cos_y(cacheSize), sin_y(cacheSize);
      std::vector<double> cos_z(cacheSize), sin_z(cacheSize);

      XYZ b1 = b1_vecRef[box];
      XYZ b2 = b2_vecRef[box];
      XYZ b3 = b3_vecRef[box];

      build_tiny_cache(flatCoords, kmax_val, numFlatAtoms, b1, b2, b3,
                       cos_x, sin_x, cos_y, sin_y, cos_z, sin_z);

      double* flatX = new double[numFlatAtoms];
      double* flatY = new double[numFlatAtoms];
      double* flatZ = new double[numFlatAtoms];
      std::fill_n(flatX, numFlatAtoms, 0.0);
      std::fill_n(flatY, numFlatAtoms, 0.0);
      std::fill_n(flatZ, numFlatAtoms, 0.0);

#if defined _OPENMP && _OPENMP >= 201511 // check if OpenMP version is 4.5
#pragma omp parallel for default(none) shared(box, numFlatAtoms, kmax_val, kx_indRef, ky_indRef, kz_indRef, sumRnew, sumInew, prefactRef, imageSizeRef, cos_x, sin_x, cos_y, sin_y, cos_z, sin_z, flatCharges, kxRef, kyRef, kzRef) \
      reduction(+ : flatX[:numFlatAtoms], flatY[:numFlatAtoms], flatZ[:numFlatAtoms])
#endif
      for (int i = 0; i < (int)imageSizeRef[box]; i++) {
        int nx = std::abs(kx_indRef[box][i]);
        int ny = std::abs(ky_indRef[box][i]);
        int nz = std::abs(kz_indRef[box][i]);
        int sign_x = kx_indRef[box][i] < 0 ? -1 : 1;
        int sign_y = ky_indRef[box][i] < 0 ? -1 : 1;
        int sign_z = kz_indRef[box][i] < 0 ? -1 : 1;

        int nx_offset = nx * numFlatAtoms;
        int ny_offset = ny * numFlatAtoms;
        int nz_offset = nz * numFlatAtoms;

        double sumI = sumInew[box][i];
        double sumR = sumRnew[box][i];
        double prefact = prefactRef[box][i] * 2.0;

#pragma omp simd
        for (int j = 0; j < numFlatAtoms; ++j) {
           double cx = cos_x[nx_offset + j];
           double sx = sin_x[nx_offset + j] * sign_x;
           double cy = cos_y[ny_offset + j];
           double sy = sin_y[ny_offset + j] * sign_y;
           double cz = cos_z[nz_offset + j];
           double sz = sin_z[nz_offset + j] * sign_z;

           double cxy = cx * cy - sx * sy;
           double sxy = sx * cy + cx * sy;
           double c = cxy * cz - sxy * sz;
           double s = sxy * cz + cxy * sz;

           double factor = prefact * flatCharges[j] * (s * sumR - c * sumI);

           flatX[j] += factor * kxRef[box][i];
           flatY[j] += factor * kyRef[box][i];
           flatZ[j] += factor * kzRef[box][i];
        }
      }

      for (int j = 0; j < numFlatAtoms; ++j) {
        uint p = flatAtomIndices[j];
        uint molIndex = particleMol[p];
        atomForceRec.Add(p, flatX[j], flatY[j], flatZ[j]);
        molForceRec.Add(molIndex, flatX[j], flatY[j], flatZ[j]);
      }

      delete[] flatX;
      delete[] flatY;
      delete[] flatZ;
    }
#endif
    GOMC_EVENT_STOP(1, GomcProfileEvent::RECIP_BOX_FORCE);
  }
}

double Ewald::GetLambdaCoef(uint molA, uint box) const {
  double lambda = lambdaRef.GetLambdaCoulomb(molA, box);
  // Each charge gets sq root of it.
  return sqrt(lambda);
}
