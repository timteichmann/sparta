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

namespace SPARTA_NS {

class CollideFP : public CollideVSS {
 public:
  CollideFP(class SPARTA *, int, char **);
  virtual ~CollideFP();
  virtual void init();
  virtual void collisions();

  // per-cell results of the last collision step
  // allocated for owned cells

  int nmodecell;        // # of owned cells with valid fpmode values
  bigint ncollstep;     // # of collision steps performed
  int *fpmode;          // per cell: 1 = FP, 0 = DSMC, -1 = < 2 particles
  double *dt_tauc;      // per cell: dt / mean collision time
  double *dx_lambda;    // per cell: cell size / mean free path

 protected:
  int scheme;           // FIRST or USP time integration
  int scheme_set;       // 1 if the scheme keyword was used
  int model;            // ESFPM or ESFPMPLUS mixture model
  int hybrid;           // 1 if cells switch between FP and DSMC
  double ktau,klambda;  // switching thresholds
  int nmin;             // cells with fewer particles use DSMC
  int interp;           // 1 for random interpolation of cell coefficients

  int maxcell;          // allocated length of per-cell arrays
  double **coef;        // per-cell FP coefficients, owned + ghost cells
  int *coefvalid;       // 1 if coef of a cell is set, owned + ghost cells
  int *skipflag;        // 1 for owned cells skipped by DSMC

  int npmax_fp;         // allocated length of per-particle scratch
  double *erot_old,*evib_old;
  int *lev_old;
  int *fplist;          // particle indices of an FP cell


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
    double taurot,tauvib;       // internal relaxation times
    double erot_eq,lev_eq;      // equilibrium energy, level at T^_tr
    double prot,pvib;           // internal energy production
    double prandtl;             // Prandtl number
    double sumnu;               // sum of collision frequencies
    double beta0,beta,tau0,tau; // ES parameter, relaxation times
    double kheat[3];            // heat flux part of P(C^_i)/rho
    double kvel[3];             // relaxation velocity K_i
    double unew[3];             // diffusion velocity after the step
    double ptrmix;              // species exchange part of ptr
    double tdiff;               // dT^/dt from the diffusion velocities
    double dte;                 // step of the temperature exchange
    double smix[6];             // species exchange part of psig
    double ptr;                 // Boltzmann production of rho C^2
    double psig[6];             // ... of rho C^<i C^j>
    double pheat[3];            // ... of rho C^_i C^2
    double ttil;                // translational relaxation temperature
    double sigt[6];             // relaxation shear stress
    double lam[6];              // tau D_ij
    double chol[6];             // Cholesky factor of lam
    double ktrot;               // k T~_rot
    double qvib;                // exp(-theta_vib / T~_vib)
    double erotexp,levexp;      // expected means after the step
    int nlflag;                 // 1 if chi and gam are used
    double chi[6],gam[3];       // nonlinear drift coefficients
  };

  int nmix;                     // # of species in the collision mixture
  MixSpecies *msp;              // per mixture species, current cell
  double **nupair;              // collision frequencies nu(ab)
  double **fric;                // friction coefficients of P(C^_i)
  double **texch;               // temperature exchange coefficients
  double *fricmat,*fricwork;    // implicit friction matrix and copy
  double *fricrhs,*fricsol;     // its right-hand side and solution
  double vmix[3];               // mixture velocity of the cell
  double tmix;                  // mixture T^_tr of the cell

  void mix_moments(int, int, double *);
  void mix_update(int, int);
  void mix_nonlinear(MixSpecies &);
  int solve_linear(int, double *, double *, double *);

  // ghost exchange for random interpolation

  class Irregular *irregular;
  int maxsend,maxrecv;
  int *proclist;
  char *sbuf,*rbuf;

  void grow_fp_percell(int);
  void grow_fp_perparticle(int);
  int cell_moments(int, int, double *, int &);
  void cell_coeffs(int, double *, double *);
  void fp_update_cell(int, int);
  int target_cell(int, double *);
  void ghost_exchange();

  double evib_level(double, double);
  double tvib_from_level(double, double);
  double cv_vib(double, double);
  int vib_ssa(int, double, double, double);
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

E: Collide fp scheme usp requires a single species

The mixture model uses the first-order time integration of its
reference.

E: Collide fp interp random requires a single species

Random interpolation is not available for the mixture model.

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

E: Collide fp does not support the ambipolar approximation

Self-explanatory.

*/
