/* ----------------------------------------------------------------------
   SPARTA - Stochastic PArallel Rarefied-gas Time-accurate Analyzer
   http://sparta.github.io
   Steve Plimpton, sjplimp@gmail.com, Michael Gallis, magalli@sandia.gov
   Sandia National Laboratories

   Copyright (2014) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level SPARTA directory.
------------------------------------------------------------------------- */

#ifdef COLLIDE_CLASS

CollideStyle(fp,CollideFP)

#else

#ifndef SPARTA_COLLIDE_FP_H
#define SPARTA_COLLIDE_FP_H

#include "collide_vss.h"
#include "particle.h"
#include "collide_fp_kernels.h"

namespace SPARTA_NS {

// kinetic models, selected by the model keyword:
// - single species: cell_coeffs() calls the model function, which fills
//     all NCOEF entries of the coefficient vector of a linear drift and
//     anisotropic diffusion (see collide_fp.cpp) from the cell
//     properties of cell_props(), for the time integration set by
//     scheme (FIRST or USP); fp_update_cell(), the conservative
//     correction and interp random and poly (entries below NGHOST)
//     use only that vector
// - mixture: mix_coeffs() calls mix_production() for the Boltzmann
//     production terms and the exchange between species, then the
//     model function per species, and stores the coefficients of the
//     cell in mcoef with mix_pack(); mix_step() then calls mix_advance(),
//     which reads only mcoef of the coefficients and sets etrexp of
//     each species, and mix_correct(), which scales the translational
//     energy of each species to etrexp before the correction of the
//     cell
//   mix_production() also sets the ES parameters beta0 and tau0 of
//     Kim and Jun (2025a), which set the step of the temperature
//     exchange of scheme FIRST; a model with another relaxation time
//     changes them there
//   the model function (for scheme USP mix_coeffs_usp(), called after
//     mix_stress_trap(), and for ESFPM+ after mix_heat_trap()) sets per
//     species tau, chol, ktrot, qvib, erotexp, levexp, the internal decay
//     factors arot, brot, b2vib, and nlflag, and chi and gam
//     if nlflag = 1, and for scheme USP alpha and b2, em, gd and estr,
//     which mix_pack() stores
// gas-phase reactions: chem_cell() performs those of an FP cell before
//   its update, see collide_fp_react.cpp
// a new model adds an enum value in both .cpp files, its keyword in
//   the constructor, its class (single species or mixture) in init(),
//   and its case in cell_coeffs() or mix_coeffs()

class CollideFP : public CollideVSS {
 public:
  CollideFP(class SPARTA *, int, char **);
  virtual ~CollideFP();
  virtual void init();
  virtual void collisions();
  virtual void end_of_run();

  // per-cell results of the last collision step
  // allocated for owned cells

  int nmodecell;        // # of owned cells with valid fpmode values
  bigint ncollstep;     // # of collision steps performed
  int *fpmode;          // per cell: 1 = FP, 0 = DSMC, -1 = < 2 particles
  double *dt_tauc;      // per cell: dt / mean collision time
  double *dx_lambda;    // per cell: cell size / mean free path

 protected:
  int scheme;           // FIRST or USP time integration
  double dtmax_first;   // largest dt/tau_c of an FP cell with scheme FIRST
                        //   during the run
  int model;            // kinetic model: FPM, ESFPM or ESFPMPLUS
  int model_set;        // 1 if the model keyword was used
  int hybrid;           // 1 if cells switch between FP and DSMC
  double ktau,klambda;  // switching thresholds
  int nmin;             // cells with fewer particles use DSMC
  int interp;           // NOINTERP, RANDOM or POLY interpolation of
                        //   cell coefficients
  int porder;           // order of the polynomial reconstruction, 2 or 4
  int prstyle;          // EUCKEN or PRVSS, the Prandtl number

  int maxcell;          // allocated length of per-cell arrays
  double **coef;        // per-cell FP coefficients, owned + ghost cells
  double **mcoef;       // per-cell mixture coefficients, owned + ghost
  int mghost,mncoef;    // # of mcoef entries sent to ghosts, in all
  int *coefvalid;       // 1 if coef (mcoef with interp) of a cell is set,
                        //   2 if the cell can have coefficients, which are
                        //   not computed yet, owned + ghost cells
  int *skipflag;        // 1 for owned cells skipped by DSMC

  int npmax_fp;         // allocated length of per-particle scratch
  double *erot_old,*evib_old;
  int *lev_old;
  int *fplist;          // particle indices of an FP cell
  int maxlist;          // allocated length of partlist
  int *partlist;        // particle indices cell by cell, see list_particles()
  int *listend;         // per owned cell: end of its indices in partlist,
                        //   -1 if its linked list has changed since
  int *celllist;        // indices of a cell with a changed list
  enum{NPARRAY=21};
  double *pblock;       // the following arrays; those of a species start at
                        //   a multiple of FPKernels::NLANE
  double *pv[3];        // velocities, one array per component
  double *pw[3];        // their noise
  double *erot_new;     // rotational energies after the update
  int *lev_new;         // vibrational levels after it
  double *gran;         // Gaussian random numbers, for up to 3 variables
  double *pd[3];        // drift part of the new velocities, interp random
                        //   and scheme first of the mixture model
  double *px[3];        // positions, for interp poly
  double *pint[5];      // coefficients of the internal modes per particle,
                        //   k T_rot^rel, q_vib, a and b of rotation, b^2
                        //   of vibration

  // mixture model, used when the collision mixture has several species

  struct MixSpecies {
    int isp;                    // particle species index
    int np,first;               // # of particles, offset in fplist
    double mass,rgas;           // mass, k/mass
    double ndens,rho;           // number and mass density
    int xirot,vibflag;          // rotational DOF, 1 for discrete vibration
    double thetav;              // vibrational temperature
    double r1[3];               // <C^_i> = u^_i, diffusion velocity
    double r2[6];               // <C^_i C^_j>, xx,yy,zz,xy,xz,yz
    double r3[3][3][3];         // <C^_i C^_j C^_k>
    double r4[6];               // <C^2 C^_i C^_j>
    double c2avg;               // <C^2>
    double erot,lev;            // mean rotational energy, vib level
    double theta,that,ttr;      // R T^_tr, T^_tr, own T_tr
    double sig[6];              // sigma^_ij, per volume
    double hred[3];             // reduced heat flux h^_i, per volume
    double tauc;                // mean collision time
    double hn,qm;               // 1/np, share of one particle in the mass
                                //   of the cell, 0 for scheme first
    double f3;                  // third moment about vmix relative to that
                                //   of the gas
    double rateself;            // collision rate with its own species
    double tgas;                // T^_tr of the gas
    double tdrive;              // T_mix that drives the internal exchange
    double fhred;               // reduced heat flux of the gas relative to
                                //   hred
    double uran[3];             // random parts over the step, scheme usp:
    double eran;                //   of unew, the translational energy of
    double rotvar,levvar;       // variances of rotran, levran
    double rotran,levran;       //   all particles, and per particle the
                                //   rotational energy and level
    double dmv,muv;             // parts of the third moment carried by vmix
                                //   and u^, see mix_stress_trap()
    double raq;                 // decay factor of its third moment, ESFPM+
    double rrvar;               // relative variance of its stress left
                                //   from the old stresses
    double em[9];               // change of the decay factor alpha of the
                                //   thermal velocities by the random strain
                                //   and the map of usp_map()
    double gd[3];               // drift of usp_drift()
    double estr;                // energy of em per particle
    double pth[6];              // <C~_i C~_j> after the step
    double frot;                // scaling of the rotational energies
    double erotsum;             // sum of these after the update
    FPKernels::Sums sums;       // of the decayed velocities and the noise,
                                //   scheme usp
    double vsum[4];             // sums of the velocities after the step and
                                //   of their squares
    double taurot,tauvib;       // internal relaxation times
    double crot,cvib;           // internal heat capacities
    double trot,tvib;           // internal temperatures
    double wr,wv;               // dt / (dt + 2 tau_rot), ... tau_vib
    double derot,dlev;          // internal exchange over the step
    double dthat,qstep;         // exchange change of T^, energy release
    double sigtrap[6];          // trapezoidal stress after the step, usp
    double mtrap[3];            // trapezoidal rho <C^_i C^2> after it, usp
    int mtrapok;                // 1 if mtrap is set
    double alpha,b2;            // USP decay factor, 1 - alpha^2
    double qint;                // internal energy release per volume,
                                //   as a rate over dte
    double prandtl;             // Prandtl number
    double sumnu;               // sum of collision frequencies
    double beta0,beta,tau0,tau; // ES parameter, relaxation times
    double kheat[3];            // heat flux part of P(C^_i)/rho
    double kvel[3];             // relaxation velocity K_i
    double unew[3];             // diffusion velocity after the step
    double ptrmix;              // species exchange part of ptr
    double duu[6];              // change of u^_i u^_j over the step
                                //   / dte, replaces K_i u^_j + K_j u^_i
    double tdiff;               // dT^/dt from the diffusion velocities
    double dte;                 // effective time over which the
                                //   relaxation toward ttil applies
                                //   a rate
    double smix[6];             // species exchange part of psig
    double ptr;                 // Boltzmann production of rho C^2
    double psig[6];             // ... of rho C^<i C^j>
    double pheat[3];            // ... of rho C^_i C^2
    double ttil;                // translational relaxation temperature
    double sigt[6];             // relaxation shear stress
    double lam[6];              // tau D_ij, less the 2nd order of
                                //   the ESFPM+ drift
    double chol[6];             // Cholesky factor of lam
    double ktrot;               // k T~_rot
    double qvib;                // exp(-theta_vib / T~_vib)
    double erotexp,levexp;      // expected means after the step
    double etrexp;              // expected translational energy after
                                //   the step, relative to vmix
    int nlflag;                 // 1 if chi and gam are used
    int lowflag;                // 1 if tau is lowered for cooling,
                                //   scheme first
    double taui;                // relaxation time of the internal
                                //   modes: tau before that lowering
    double arot,brot;           // decay factors a, b of rotation
    double b2vib;               // b^2 of the vibrational update
    double chi[6],gam[3];       // nonlinear drift coefficients
  };

  // layout of mcoef of a cell: the mixture velocity, then MS_N entries
  //   per mixture species, all sent to ghost cells (mghost in all), then
  //   MT_N per species for the cell itself

  enum{MH_VX,MH_VY,MH_VZ,MH_N};
  enum{MS_NP,                   // # of particles of the species
       MS_R1,MS_R1Y,MS_R1Z,     // u^_i = <C^_i>
       MS_UNEW,MS_UNEWY,MS_UNEWZ,  // u^_i after the step
       MS_C2,                   // <C^2>
       MS_A,MS_B,               // decay factor a of C^ - u^, b = sqrt(1-a^2)
       MS_FN,                   // weight of the nonlinear drift
       MS_AROT,MS_BROT,         // a and b of rotation
       MS_B2VIB,                // b^2 of vibration
       MS_CHOL,                 // Cholesky factor of tau D_ij, 6 entries
       MS_KTROT=MS_CHOL+6,      // k T~_rot
       MS_QVIB,                 // exp(-theta_vib / T~_vib)
       MS_NL,                   // 1 if chi and gam are used
       MS_CHI,                  // chi_ij, 6 entries
       MS_GAM=MS_CHI+6,         // gamma_i, 3 entries
       MS_LAM=MS_GAM+3,         // tau D_ij = L L^T of MS_CHOL, 6 entries,
                                //   for interp poly
       MS_N=MS_LAM+6};
  enum{MT_EROT,MT_LEV,          // expected rotational energy and level
       MT_LEVRAN,MT_LEVVAR,     // random part of the level, its variance
       MT_ERAN,                 // random part of the translational energy
       MT_URAN,                 // random part of unew, 3 entries
       MT_EM=MT_URAN+3,         // random strain and map, 9 entries
       MT_U=MT_EM+9,            // u^, 3 entries
       MT_GD=MT_U+3,            // drift of usp_drift(), 3 entries
       MT_C2=MT_GD+3,           // <C~^2>
       MT_ESTR=MT_C2+1,         // energy of the random strain and map
       MT_N};

  int nmix;                     // # of species in the collision mixture
  MixSpecies *msp;              // per mixture species, current cell

  struct MixPair {              // constants of a pair of species a,b
    double omega,tref;          // VSS parameters
    double nuref;               // collision rate per ndens_b at tref
    double pmu;                 // k / (2 viscosity) at tref
    double mt,muf,mufba;        // m_b/m_a, m_b/(m_a+m_b), m_a/(m_a+m_b)
    double mr1;                 // m_a/m_b - 1
    double fric,kheat;          // factors of the production terms, see
    double texch,tdmat;         //   mix_production()
    double s0,sa,sd;
    double h0,hb,hu;
    double dha,dhb,dua,dub;
    double dq,cqh,cqu;
  };
  MixPair **mixpair;
  double **nupair;              // collision frequencies nu(ab)
  double **fric;                // friction coefficients of P(C^_i)
  double **texch;               // temperature exchange coefficients
  double **tdmat;               // tdiff_a = sum_b tdmat(ab) u^_a.u^_b
  double **smat;                // stress production psig_a = -smat(ab) sig_b
  double **hmat,**wmat;         // heat flux production pheat_a =
                                //   -hmat(ab) hred_b - wmat(ab) u^_b
  double *fricmat;              // implicit friction matrix
  double *fricrhs,*fricsol;     // random part of a right-hand side and random
                                //   numbers for it
  double *ustep,*tstep;         // step matrices of u^ and T^
  double *multirhs;             // several right-hand sides, then solutions
  double vmix[3];               // mixture velocity of the cell
  double tmix;                  // mixture T^_tr of the cell

  void mix_init();
  void mix_sort(int, int);
  void mix_moments(int, int, double *);
  void mix_coeffs(int);
  void mix_pack(int);
  void mix_step(int);
  void mix_restore(int);
  void mix_update(int);
  void mix_production(int);
  void mix_coeffs_es(MixSpecies &);
  void mix_coeffs_usp(MixSpecies &);
  void mix_internal(MixSpecies &, double, double);
  double theta_trap(double **, double);
  void mix_stress_trap();
  void mix_heat_trap();
  void nl_solve(MixSpecies &, double *, double, double);
  int usp_trial(MixSpecies &, double, double *, double *, double, double,
                double &);
  int usp_map(MixSpecies &, double, double *, double *, double, double,
              double &, double *);
  void usp_drift(MixSpecies &, double, double, double *);
  void mix_nonlinear(MixSpecies &);
  void mix_advance(int, double *);
  void mix_drift(double *, double *, double *);
  void mix_correct(double *);
  void mix_correct_usp();
  void explicit_part(double **, double, int, double *);
  int solve_multi(int, int, double *, double *);
  int solve_linear(int, double *, double *, double *);

  // gas-phase reactions in FP cells, see collide_fp_react.cpp

  enum{NBIN=64};                // energy bins of the particles of a cell

  struct ChemList {             // particles of one mixture species
    int n,max;                  // length and allocated length of list
    int *list;                  // particle indices in order of their bins
    int start[NBIN+1];          // first entry of each bin in list
  };

  struct ChemPair {
    int a,b;                    // mixture species, a <= b
    int isp,jsp;                // their particle species indices
    double ethresh;             // least energy of a reacting pair
    int qmin[NBIN];             // lowest bin of b that can react with
                                //   each bin of a
    double npair;               // # of pairs that can react, for a = b
                                //   counted twice
    double w;                   // bound on P sigma g for this step,
                                //   -1 if not set
    double rate;                // rate of candidate pairs
  };

  // per cell and pair of species, kept between steps

  enum{CH_W,                    // bound on P sigma g, -1 if unknown
       CH_SUM,                  // reactions of the candidates below it
       CH_EXCESS,               // missing reactions of those above it
       CH_N};

  int nchan;                    // # of pairs of species with reactions
  ChemPair *chan;               // these pairs, with values of a cell
  double **chemw;               // CH_N values per cell and pair of species
  ChemList *chemlist;           // particles of a cell by mixture species
  int nmixchem;                 // # of lists
  int nfree;                    // # of particles that have not reacted
                                //   in the step
  double chemv[3];              // mean velocity of the cell
  double chemde;                // width of an energy bin
  double chemeth;               // current thermal translational energy of
                                //   the cell
  double chemepair,chemethird;  // that of the pair of an attempt, and of
                                //   the 3rd particle of a recombination

  struct ChemState {            // state of a particle that reacted
    int a;                      // mixture species
    double v[3],erot,evib;
  };

  int nused,maxused;            // # of states to refill, allocated length
  ChemState *chemused;
  double chemdesum,chemdeth;    // energy given to refilled states, in all
                                //   and relative to the cell
  double chemdp[3];             // momentum given to them

  void chem_init();
  void chem_free();
  void chem_reset(int);
  int chem_bin(int);
  void chem_add(int, int);
  void chem_remove(int, int);
  void chem_sort(int, int);
  double chem_pair(ChemPair &, int &, int &);
  int chem_random(int);
  double chem_etherm(int);
  int chem_attempt(ChemPair &, int, int, double, double, int, double, int &);
  void chem_rates(int, double *, double);
  void chem_store(int, int);
  void chem_refill();
  void chem_conserve(int);
  int chem_cell(int, int);

  class RanXoshiro *rng;        // fast random numbers of the FP update

  // ghost exchange for random and polynomial interpolation

  class Irregular *irregular;
  int maxsend,maxrecv;
  int *proclist;
  char *sbuf,*rbuf;

  // data that only depend on the grid, kept until Grid::nghostset changes

  int gridstamp;        // Grid::nghostset they belong to, -1 for none
  int nreply,maxreply;  // # of coefficient sets sent to ghost cells
  int nback;            // # received for the ghost cells of this proc
  int *replycell;       // owned cell of each, -1 if not known
  int *replyghost;      // local index of the ghost cell on its proc
  double *reply;
  int **nbr;            // interp random, per owned cell: cells at offsets
                        //   -1,0,1 in each dimension, x fastest
  int *stenfull;        // interp poly, per owned cell: 1 if its stencil is
                        //   that with all cells of its size available
  int stenmiss;         // 1 if poly_lookup() met a cell without coefficients

  // polynomial reconstruction, Kim, Kim and Jun (2024)

  int maxsten;          // (porder+1)^dimension, stencil cells per cell
  int **sten;           // per owned cell: local indices of the stencil
                        //   cells, x fastest
  int **stenwin;        // per owned cell and dimension: first offset
                        //   of the stencil in cell sizes plus its order,
                        //   the window index of pwt
  int **stenord;        // per owned cell and dimension: order of the
                        //   reconstruction, 0 for none (constant)
  double pwt[2][5][5][5]; // weights of order 2 (0) and 4 (1):
                          //   w_r(xi) = sum_k pwt[.][m][k][r] xi^k for the
                          //   window starting at offset m - order
  enum{NPOLYMAX=12};    // most values reconstructed
  double polyval[125*NPOLYMAX];  // values of the stencil cells of the current
                        //   cell, cell by cell
  double polywork[125*NPOLYMAX];
  double polyc[NPOLYMAX][125];   // coefficients of their polynomials
  double **pwr;         // per owned cell of an axisymmetric model: the
                        //   radial weights pwt of its stencil in y

  void grow_fp_percell(int);
  void grow_fp_perparticle(int);

  // model-independent properties of a single-species cell

  struct CellProps {
    double mass;                // particle mass
    int xirot,vibflag;          // rotational DOF, 1 for discrete vibration
    double thetav;              // vibrational temperature
    double np;                  // # of particles
    double rt;                  // k T_tr / m
    double ttr,trot,tvib;       // temperatures
    double tsafe;               // T_tr, at least SMALL
    double teq;                 // temperature of the internal modes in
                                //   equilibrium with T_tr, scheme USP
    double sexch;               // the exchange rate varies as T_tr^sexch
    double etr,erot,evib;       // mean energies per particle
    double erot_eq,evib_eq;     // their equilibrium values at teq
    double mu_p;                // VSS viscosity / pressure
    double tauc;                // mean collision time
    double prandtl;             // Prandtl number
    double taurot,tauvib;       // internal relaxation times
    double pi[6];               // Pi_ij = <C_i C_j>, xx,yy,zz,xy,xz,yz
  };

  // request the state of a particle from memory before it is read

  enum{NAHEAD=16};      // # of particles requested in advance

  static inline void prefetch_particle(const Particle::OnePart *p) {
#ifdef __GNUC__
    __builtin_prefetch(p,1);
    __builtin_prefetch(&p->evib,1);
#endif
  }

  void list_particles();
  int *cell_particles(int, int);
  int cell_gather(int, int);
  void cell_moments(int, int, double *);
  void cell_coeffs(CellProps &, double *, double *);
  void deferred_coeffs(int);
  void cell_props(int, double *, CellProps &);
  void coeffs_fpm(CellProps &, double *, double *);
  void exchange_noise(double, double, double, double, double, double, double,
                      double, double, double, double *);
  double vib_level_cell(double, double, double);
  void random_strain(double, double, double, double *, double *);
  double strain_decay(double, double, double, double, double &);
  double decay_factor(double, double, double, double);
  double prandtl_number(int, int, int, double, double);
  double positive_random(double, double, double);
  int limit_exchange(double, double &, double &);
  void fp_update_cell(int, int);
  int fp_velocities(int, int, double *, double *, int, FPKernels::Sums &);
  double fp_internal(int, int, int, int, int, double, double, double, double,
                     double);
  void fp_center(int, FPKernels::Sums &, double *, double *);
  int fix_quanta(int, int *, int, int);
  int target_cell(int, double *);
  void ghost_exchange();
  void poly_init();
  void poly_invert(int, int, double, double (*)[5]);
  void poly_stencils();
  void grid_reset();
  void ghost_plan();
  int offset_cell(int, int *);
  int poly_build(int, int);
  int poly_lookup(int, int *);
  void poly_transform(int, int);
  int poly_gather(int, int);
  int poly_gather_mix(int, int, double);
  void poly_setup(int, int, FPKernels::PolyUpdate &);

  double evib_level(double, double);
  double tvib_from_level(double, double);
  double cv_vib(double, double);
  int vib_sample(int, double, double);
  int sample_binomial(int, double);
  int sample_negbinomial(int, double);
  int cholesky3(double *, double *);
  double eigmax3(double *);
};

}

#endif
#endif

/* ERROR/WARNING messages:

E: Illegal collide command

Self-explanatory.  Check the input script syntax and compare to the
documentation for the command.

E: Collide fp single-species model used with several species

The FPM model is defined for one species; use esfpm or esfpm+ for a
mixture.

E: Collide fp mixture model used with a single species

The ESFPM and ESFPM+ models are the mixture models of collide fp; a
single species uses the FPM model.

E: Collide fp requires collide relax constant

The Fokker-Planck model uses constant rotational and vibrational
collision numbers.

E: Collide fp does not support vibrate smooth

Vibrational energy must be discrete (or not tracked) in the
Fokker-Planck model.

E: Collide fp supports only species with one vibrational mode

The Fokker-Planck-Master model treats a single harmonic oscillator.

E: Collide fp requires a positive vibrational temperature

A species with discrete vibration must have a vibrational temperature
in the species file, since its energy is counted in quanta.

E: Collision cell volume is zero

A grid cell that uses the Fokker-Planck model has zero volume.

E: Collide fp interp poly %d needs ghost cells up to %d cell sizes away

The stencil of the polynomial reconstruction reaches beyond the ghost
cells of a processor.  Increase the cutoff set by global gridcut.

E: Collide fp cell has no energy left after reactions

All particles of a grid cell have the same velocity after the reactions
of a timestep.  This should not happen.

W: Collide fp scheme first used with timesteps of up to %g mean collision
   times during this run

The first-order scheme is only accurate for timesteps well below the mean
collision time, and for mixtures it is unstable for timesteps of many mean
collision times.  Use scheme usp or a smaller timestep.

E: Collide fp does not support the ambipolar approximation

Self-explanatory.

*/
