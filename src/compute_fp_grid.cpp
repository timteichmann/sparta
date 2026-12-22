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

#include "string.h"
#include "compute_fp_grid.h"
#include "collide_fp.h"
#include "grid.h"
#include "update.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;

/* ---------------------------------------------------------------------- */

ComputeFPGrid::ComputeFPGrid(SPARTA *sparta, int narg, char **arg) :
  Compute(sparta, narg, arg)
{
  if (narg != 3) error->all(FLERR,"Illegal compute fp/grid command");

  int igroup = grid->find_group(arg[2]);
  if (igroup < 0) error->all(FLERR,"Compute fp/grid group ID does not exist");
  groupbit = grid->bitmask[igroup];

  per_grid_flag = 1;
  size_per_grid_cols = 3;

  nglocal = 0;
  array_grid = NULL;
  cfp = NULL;
  stalestep = -1;
}

/* ---------------------------------------------------------------------- */

ComputeFPGrid::~ComputeFPGrid()
{
  if (copymode) return;
  memory->destroy(array_grid);
}

/* ---------------------------------------------------------------------- */

void ComputeFPGrid::init()
{
  if (!collide || strcmp(collide->style,"fp") != 0)
    error->all(FLERR,"Compute fp/grid requires collide fp");
  cfp = (CollideFP *) collide;

  // values of earlier runs may belong to a different grid

  stalestep = cfp->ncollstep;
  reallocate();
}

/* ----------------------------------------------------------------------
   values of the last collision step of collide fp:
   1 = mode (1 = FP, 0 = DSMC, -1 = fewer than 2 particles,
     not in the group, or no collision step since the grid changed)
   2 = dt / mean collision time, 3 = cell size / mean free path
------------------------------------------------------------------------- */

void ComputeFPGrid::compute_per_grid()
{
  invoked_per_grid = update->ntimestep;

  Grid::ChildInfo *cinfo = grid->cinfo;

  // the values of CollideFP are indexed by the cells of its last
  //   collision step, stale if the grid changed since then

  int nmode = cfp->nmodecell;
  if (cfp->ncollstep == stalestep) nmode = 0;

  for (int icell = 0; icell < nglocal; icell++) {
    double *a = array_grid[icell];
    if (!(cinfo[icell].mask & groupbit) || icell >= nmode) {
      a[0] = -1.0;
      a[1] = a[2] = 0.0;
      continue;
    }
    a[0] = cfp->fpmode[icell];
    a[1] = cfp->dt_tauc[icell];
    a[2] = cfp->dx_lambda[icell];
  }
}

/* ----------------------------------------------------------------------
   reallocate arrays if nglocal has changed
------------------------------------------------------------------------- */

void ComputeFPGrid::reallocate()
{
  // called whenever the grid changes, also with the same nlocal

  if (cfp) stalestep = cfp->ncollstep;
  if (grid->nlocal == nglocal) return;

  memory->destroy(array_grid);
  nglocal = grid->nlocal;
  memory->create(array_grid,nglocal,3,"fp/grid:array_grid");
}

/* ---------------------------------------------------------------------- */

bigint ComputeFPGrid::memory_usage()
{
  bigint bytes = 3*((bigint) nglocal) * sizeof(double);
  return bytes;
}
