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

#ifndef SPARTA_COLLIDE_FP_KERNELS_H
#define SPARTA_COLLIDE_FP_KERNELS_H

// loops over the particles of a cell, or of one of its species, for
//   collide fp, and what they need for vectors of 4 numbers
// all arrays hold a multiple of NLANE entries, of which those from N on
//   are padding: the loops may write them, and they do not count in sums
// sums are taken in NLANE parts for any instruction set, so that it does
//   not change the results, unless the compiler fuses multiply and add

namespace SPARTA_NS {
namespace FPKernels {

enum{NLANE=4};

// N rounded up to a multiple of NLANE

static inline int padded(int n) {return (n+NLANE-1) & ~(NLANE-1);}

// sums of the decayed velocities v and the noise w and of their products

struct Sums {
  double v[3],w[3],vv,vw,ww;
};

// coefficients of the update of velocities C relative to a reference, with
//   Gaussian random numbers g and x = C - uref:
//   v = shift + map x + gd (x^2 - c2),  w = chol g

struct Update {
  double shift[3],uref[3];
  double map[9];
  double gd[3],c2;
  double chol[6];               // L00,L10,L11,L20,L21,L22
};

// the same with polynomials at the position of each particle:
//   v = d + map x + gd (x^2 - c2),  d = poly(U) + shift + a C,
//   w = b L g with L L^T = poly(Lambda)
// a particle whose Lambda is not positive definite uses d = ushift + a C and
//   chol of the cell

enum{NPU=3,NPL=6,NPKTR=9,NPLEV,NPQ};    // U, Lambda, k T_rot and level

struct PolyUpdate {
  Update u;
  double ushift[3];
  double a,b;
  int ord[3];                   // order in each dimension
  double mid[3],hinv[3];        // center and inverse size of the cell
  int nq;                       // # of polynomials used
  const double *poly[NPQ];      // their coefficients, power of x fastest
  double ktr,qvib;              // values of the cell, used if the polynomial
                                //   is negative or they are 0 and FIXED
  int fixed;
};

void sum3(int, const double * const *, double *);
void shift(int, double * const *, const double *);
void moments(int, const double * const *, const double *, double *);
void moments4(int, const double * const *, double *);
void sums(int, const double * const *, const double * const *, Sums &);
void update(int, double * const *, double * const *, const Update &, Sums &);
void update_poly(int, const double * const *, double * const *,
                 double * const *, const PolyUpdate &, double *, double *,
                 double &, double &, Sums &);
void combine(int, double * const *, const double * const *, const double *,
             double, double, double *);
double sum(int, const double *);
double rotation(int, int, const double *, const double *, double *,
                const double *, double, double, double);

}
}

#endif
