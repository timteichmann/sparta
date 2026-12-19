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

#ifdef COMPUTE_CLASS

ComputeStyle(fp/grid,ComputeFPGrid)

#else

#ifndef SPARTA_COMPUTE_FP_GRID_H
#define SPARTA_COMPUTE_FP_GRID_H

#include "compute.h"

namespace SPARTA_NS {

class ComputeFPGrid : public Compute {
 public:
  ComputeFPGrid(class SPARTA *, int, char **);
  ~ComputeFPGrid();
  void init();
  void compute_per_grid();
  void reallocate();
  bigint memory_usage();

 private:
  int groupbit;
  int nglocal;
  class CollideFP *cfp;
  bigint stalestep;     // collision step count of CollideFP when the
                        //   grid last changed, its values are stale
};

}

#endif
#endif

/* ERROR/WARNING messages:

E: Illegal ... command

Self-explanatory.  Check the input script syntax and compare to the
documentation for the command.

E: Compute fp/grid group ID does not exist

Self-explanatory.

E: Compute fp/grid requires collide fp

Self-explanatory.

*/
