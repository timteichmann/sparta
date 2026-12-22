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

#ifndef SPARTA_REACT_H
#define SPARTA_REACT_H

#include "pointers.h"
#include "particle.h"

namespace SPARTA_NS {

class React : protected Pointers {
 public:
  char *style;
  int nlist;                 // # of reactions read from file

  int recombflag;            // 1 if any recombination reactions defined
  int recombflag_user;       // 0 if user has turned off recomb reactions
  int recomb_species;        // species of 3rd particle in recomb reaction
  int computeChemRates;      // 1 if only computing a TCE rate without
                             // actually doing reaction

  int partialEnergy;         // 1 if using rDOF model, 0 if using all energy
  double recomb_density;     // num density of particles in collision grid cell
  double recomb_boost;       // rate boost param for recombination reactions
  double recomb_boost_inverse;   // inverse of boost parameter
  Particle::OnePart *recomb_part3;  // ptr to 3rd particle in recomb reaction

  // selection of reacting pairs by collide fp, only used by ReactTCE

  double given_random;       // if >= 0, attempt() uses it instead of a
                             //   random number, no reaction if its
                             //   product with given_ratio is >= 1
  double given_ratio;        // factor of given_random, and the least
                             //   probability with which the pair would
                             //   have to react, see ReactTCE::attempt()
  double prob_sum;           // summed reaction probability of the pair of
                             //   the last attempt(), at most 1

  int copy,copymode;  // prevent deallocation of
                      //  base class when child copy is destroyed

  React(class SPARTA *, int, char **);
  React(class SPARTA *sparta) : Pointers(sparta) // needed for Kokkos
    { style = NULL; random = NULL; given_random = -1.0;
      given_ratio = 1.0; prob_sum = 0.0; }
  virtual ~React();
  virtual void init() {}
  virtual void end_of_run() {}  // called by all procs at end of each run
  virtual int recomb_exist(int, int) = 0;
  virtual double pair_threshold(int, int) {return -1.0;}
  virtual void ambi_check() = 0;
  virtual int attempt(Particle::OnePart *, Particle::OnePart *,
                      double, double, double, double &, int &) = 0;
  virtual char *reactionID(int) = 0;
  virtual double extract_tally(int) = 0;

  void modify_params(int, char **);

 protected:
  class RanKnuth *random;
};

}

#endif
