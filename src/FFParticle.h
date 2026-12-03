/******************************************************************************
GPU OPTIMIZED MONTE CARLO (GOMC) Copyright (C) GOMC Group
A copy of the MIT License can be found in License.txt with this program or at
<https://opensource.org/licenses/MIT>.
******************************************************************************/
#ifndef FF_PARTICLE_H
#define FF_PARTICLE_H

#include "BasicTypes.h"
#include "CoulEvaluators.h"
#include "VdwEvaluators.h" //for uint
#include "FFConst.h"    //constants related to particles.
#include "Forcefield.h"
#include "NumLib.h" //For Cb, Sq
#include "Setup.h"
#ifdef GOMC_CUDA
#include "VariablesCUDA.cuh"
#endif

// Virial and LJ potential calculation:
// U(rij) = cn * eps_ij * ( (sig_ij/rij)^n - (sig_ij/rij)^6)
//
// cn = n/(n-6) * ((n/6)^(6/(n-6)))
//
// eps_E_cn = cn * eps_ij
//                  __________const__________________
// U_lrc = density * 0.5 * 4.0 / (n-3) * cn * pi * eps_ij * sig_ij^3 *
//          ( (sig_ij/rij)^(n-3) - (n-3)/3*(sig_ij/rij)^3)
//
// Vir(r) = cn * eps_ij * n * (sig_ij/rij)^n - cn * eps_ij * 6 * (sig_ij/rij)^6
// Vir(r) = cn * eps_ij * n * repulse - cn * eps_ij * 6 * attract
// Vir(r) = cn * eps_ij * (n * repulse - 6 * attract)
// Vir(r) = cn * eps_ij * 6 * ((n/6) * repulse - attract)
//
// CalcVir returns the scalar Wij = (-dE/dr)/r so that
// r_vector * Wij = force vector. Since F = -dE/dr:
// Wij = F / r = cn * eps_ij * 6 * ((n/6) * repulse - attract) / r
//
// Vir_lrc = density * 0.5 * 4.0 * 2/3 * cn * pi * eps_ij * sig_ij^3 *
//          ( n/(n-3) * 3/2 * (sig_ij/rij)^(n-3) - 3*(sig_ij/rij)^3)

namespace ff_setup {
class Particle;
class NBfix;
} // namespace ff_setup

// Test-only access to the precomputed integer Mie exponent, so the exponent
// fast path can be compared against its own pow() fallback. The concrete
// forcefields are `final` (needed to devirtualise the energy kernels), so the
// tests cannot reach it by deriving a fixture.
struct MieExponentTestAccess;
// Test-only access to derived forcefield parameters, so the analytic tests can
// pin each potential against its closed form. The concrete forcefields are
// `final`, so fixtures cannot reach them by derivation.
struct FFTestAccess;

//
// Parameter storage and the forcefield interface.
//
// This used to be a concrete forcefield as well -- it *was* VDW_STD. That is
// now FF_VDW_STD (FFVdwStd.h), built from FFAdapter like the other four, so
// the pair kernels below are pure virtual and every concrete forcefield is
// `final`.
//
struct FFParticle {
  friend struct MieExponentTestAccess;
  friend struct FFTestAccess;

public:
  FFParticle(Forcefield &ff);
  virtual ~FFParticle(void);
  FFParticle(const FFParticle &) = delete;
  FFParticle &operator=(const FFParticle &) = delete;

  virtual void Init(ff_setup::Particle const &mie,
                    ff_setup::NBfix const &nbfix);

  double GetEpsilon(const uint i, const uint j) const;
  double GetEpsilon_1_4(const uint i, const uint j) const;
  double GetSigma(const uint i, const uint j) const;
  double GetSigma_1_4(const uint i, const uint j) const;
  double GetN(const uint i, const uint j) const;
  double GetN_1_4(const uint i, const uint j) const;
  virtual double GetRmin(const uint i, const uint j) const;
  virtual double GetRmax(const uint i, const uint j) const;
  virtual double GetRmin_1_4(const uint i, const uint j) const;
  virtual double GetRmax_1_4(const uint i, const uint j) const;

  // LJ interaction functions
  virtual double CalcEn(const double distSq, const uint kind1, const uint kind2,
                        const double lambda) const = 0;
  virtual double CalcVir(const double distSq, const uint kind1,
                         const uint kind2, const double lambda) const = 0;
  virtual void CalcAdd_1_4(double &en, const double distSq, const uint kind1,
                           const uint kind2) const = 0;

  // coulomb interaction functions
  virtual double CalcCoulomb(const double distSq, const uint kind1,
                             const uint kind2, const double qi_qj_Fact,
                             const double lambda, const uint b) const = 0;
  virtual double CalcCoulombVir(const double distSq, const uint kind1,
                                const uint kind2, const double qi_qj,
                                const double lambda, uint b) const = 0;
  virtual void CalcCoulombAdd_1_4(double &en, const double distSq,
                                  const double qi_qj_Fact, const bool NB) const = 0;

  //! Returns Energy long-range correction term for a kind pair
  virtual double EnergyLRC(const uint kind1, const uint kind2) const;
  //! Returns Energy long-range correction term for a kind pair
  virtual double VirialLRC(const uint kind1, const uint kind2) const;
  //! Returns impulse pressure correction term for a kind pair
  virtual double ImpulsePressureCorrection(const uint kind1,
                                           const uint kind2) const;

  // Calculate the dE/dlambda for vdw energy
  virtual double CalcdEndL(const double distSq, const uint kind1,
                           const uint kind2, const double lambda) const = 0;
  // Calculate the dE/dlambda for Coulomb energy
  virtual double CalcCoulombdEndL(const double distSq, const uint kind1,
                                  const uint kind2, const double qi_qj_Fact,
                                  const double lambda, uint b) const = 0;

  uint NumKinds() const { return count; }
  double GetMass(const uint kind) const { return mass[kind]; }

#ifdef GOMC_CUDA
  VariablesCUDA *getCUDAVars() { return varCUDA; }
#endif


  //! Parameter views for the composable evaluators (see VdwEvaluators.h).
  //! Defined below, inline: FFAdapter builds one per pair in the inner loop
  //! and reaches them through CRTP so the compiler can see through them.
  ff::VdwParams VdwView() const;
  ff::VdwParams VdwView14() const;
  //! Parameter view for the electrostatic evaluators.
  ff::CoulParams CoulView(const uint b) const;

  //
  // Whether every pair kind shares one usable integer Mie exponent, and what
  // it is. Set once at the end of Init, after Blend and AdjNBfix have both had
  // their say about nExp. Public because the energy kernels read them to pick
  // a specialisation; see CalculateEnergy's pass 3.
  //
  // This is the predicate to dispatch on, rather than "nExp == 12": a uniform
  // 16 (the Potoff force fields) vectorises exactly as well as a uniform 12,
  // and testing for 12 would quietly exclude it. Mixed integer exponents and
  // the non-integer case keep the runtime path -- see the note on
  // MIE_EXP_NOT_INTEGER in MiePotential.h.
  //
  bool nExpUniform = false;
  uint nExpValue = 0;

  //! Number of particle kinds; the stride of the flat pair-parameter arrays.
  //! Public so callers can hoist FlatIndex out of a vectorised pair loop.
  uint KindCount() const { return count; }

protected:
  void ClassifyExponents();

  virtual double CalcEn(const double distSq, const uint index) const = 0;
  virtual double CalcVir(const double distSq, const uint index) const = 0;
  virtual double CalcCoulomb(const double distSq, const double qi_qj_Fact,
                             const uint b) const = 0;
  virtual double CalcCoulombVir(const double distSq, const double qi_qj,
                                uint b) const = 0;
  // Find the index of the pair kind
  uint FlatIndex(const uint i, const uint j) const { return i + j * count; }
  // Combining sigma, epsilon, and n value for different kind
  void Blend(ff_setup::Particle const &mie);
  // Use NBFIX to adjust sigma, epsilon, and n value for different kind
  void AdjNBfix(ff_setup::NBfix const &nbfix);
  // To access rcut and other forcefield data
  const Forcefield &forcefield;

  double *mass;
  std::string *nameFirst;
  std::string *nameSec;

  // vars for LJ-LJ pairs
  double *n, *n_1_4;
  // For LJ eps_cn(en) --> 4eps, eps_cn_6 --> 24eps, eps_cn_n --> 48eps
  double *sigmaSq, *sigmaSq_1_4, *epsilon, *epsilon_1_4, *epsilon_cn,
      *epsilon_cn_1_4, *epsilon_cn_6, *epsilon_cn_6_1_4, *nOver6, *nOver6_1_4;
  uint *nExp, *nExp_1_4;
#ifdef GOMC_CUDA
  VariablesCUDA *varCUDA;
#endif
  uint count;
  bool exp6;
};

  //! Parameter view for the composable evaluators (see VdwEvaluators.h).
inline ff::CoulParams FFParticle::CoulView(const uint b) const {
  ff::CoulParams c = {};
  c.table = forcefield.ewald ? &forcefield.realTable : nullptr;
  c.alpha = forcefield.alpha[b];
  c.rCut = forcefield.rCut;
  c.rCutSq = forcefield.rCutSq;
  c.box = b;
  return c;
}

//
// Every member is assigned, none left to value-initialisation.
//
// `ff::VdwParams p = {}` looks harmless and is not: the struct is ~176 bytes,
// so the compiler emits memsets for the fields the function does not go on to
// set. Inside a vectorised pair loop GCC reports those as "statement clobbers
// memory" and abandons the loop. The cost is invisible anywhere else, which is
// why it survived -- but a caller that hoists this out of a loop pays it once
// and a caller that does not pays it per pair.
//
inline ff::VdwParams FFParticle::VdwView() const {
  ff::VdwParams p;
  p.sigmaSq = sigmaSq; p.epsilon_cn = epsilon_cn; p.n = n; p.nExp = nExp;
  p.epsilon_cn_6 = epsilon_cn_6; p.nOver6 = nOver6;
  p.shiftConst = NULL;
  p.rCutSq = forcefield.rCutSq;
  p.rOnSq = 0.0; p.factor1 = 0.0; p.factor2 = 0.0;
  p.An = NULL; p.Bn = NULL; p.Cn = NULL; p.sig6 = NULL; p.sign = NULL;
  p.A6 = 0.0; p.B6 = 0.0; p.C6 = 0.0; p.rOn = 0.0;
  p.expConst = NULL; p.rMin = NULL;
  return p;
  }
  //! Same, over the 1-4 parameter set.
inline ff::VdwParams FFParticle::VdwView14() const {
  ff::VdwParams p = {};   // value-initialised; evaluators read a subset
  p.sigmaSq = sigmaSq_1_4; p.epsilon_cn = epsilon_cn_1_4;
  p.n = n_1_4; p.nExp = nExp_1_4;
  p.epsilon_cn_6 = epsilon_cn_6_1_4; p.nOver6 = nOver6_1_4;
  p.rCutSq = forcefield.rCutSq;
  return p;
  }


inline double FFParticle::GetRmin(const uint i, const uint j) const {
  return 0.0;
}
inline double FFParticle::GetRmax(const uint i, const uint j) const {
  return 0.0;
}
inline double FFParticle::GetRmin_1_4(const uint i, const uint j) const {
  return 0.0;
}
inline double FFParticle::GetRmax_1_4(const uint i, const uint j) const {
  return 0.0;
}

#endif /*FF_PARTICLE_H*/
