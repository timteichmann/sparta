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

E: Collide fp requires a single species

The mixture model is not available; the collision mixture must contain
one species.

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
