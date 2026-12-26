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

/* ----------------------------------------------------------------------
   Particle Fokker-Planck-Master (FPM) collision operator with optional
   per-cell switching to DSMC

   References, cited below by authors and year:
   Kim and Jun (2024a), doi:10.1016/j.jcp.2024.112940:
     S. Kim, E. Jun, J. Comput. Phys. 506, 112940 (2024),
     FPM model for a diatomic gas, first-order scheme, conservation
   Kim and Jun (2024b), doi:10.1016/j.compfluid.2024.106456:
     S. Kim, E. Jun, Comput. Fluids 285, 106456 (2024),
     hybrid FP-DSMC switching, random interpolation
   Kim and Jun (2025b), doi:10.48550/arXiv.2506.23142:
     J. Kim, E. Jun, arXiv:2506.23142v1 (2025),
     USP-FPM second-order time integration
   Kim and Jun (2025a), doi:10.1063/5.0258301:
     S. Kim, E. Jun, Phys. Fluids 37, 036111 (2025),
     ESFPM and ESFPM+ mixture models, see collide_fp_mixture.cpp,
     positivity fixes of the relaxation temperatures (Sec. V.E)
   Kim, Kim and Jun (2024), doi:10.1063/5.0247494:
     J. Kim, S. Kim, E. Jun, Phys. Fluids 36, 127171 (2024),
     polynomial reconstruction of the cell values (interp poly)
   for scheme usp, the coefficients and the conservative correction are
     extended to a finite number of particles per cell, SPARTA's own, see
     coeffs_fpm() and fp_update_cell()
------------------------------------------------------------------------- */

#include "mpi.h"
#include "math.h"
#include "stdio.h"
#include "string.h"
#include "stdlib.h"
#include "collide_fp.h"
#include "grid.h"
#include "domain.h"
#include "update.h"
#include "input.h"
#include "particle.h"
#include "mixture.h"
#include "comm.h"
#include "irregular.h"
#include "random_knuth.h"
#include "random_xoshiro.h"
#include "math_const.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;
using namespace MathConst;

enum{NONE,DISCRETE,SMOOTH};            // several files
enum{CONSTANT,VARIABLE};               // same as CollideVSS
enum{PERIODIC,OUTFLOW,REFLECT,SURFACE,AXISYM};  // same as Domain
enum{FIRST,USP};                       // same as collide_fp_mixture.cpp
enum{FPM,ESFPM,ESFPMPLUS};             // same as collide_fp_mixture.cpp
enum{NOINTERP,RANDOM,POLY};            // same as collide_fp_mixture.cpp
enum{EUCKEN,PRVSS};

// layout of the per-cell coefficient vector
// entries 0 to NGHOST-1 are communicated to ghost cells
// entries 0 to NPOLY-1 are the cell values interpolated by interp poly

enum{C_VX,C_VY,C_VZ,      // mean velocity
     C_RTREL,             // R T^rel of Lambda
     C_S0,                // Pi_ij - RT delta_ij = sigma_ij/rho, 6 entries
     C_KTROT=C_S0+6,      // k T_rot^rel (energy)
     C_QVIB,              // exp(-theta_vib / T_vib^rel)
     NPOLY,
     C_A=NPOLY,           // decay factor of thermal velocity per step
     C_B,                 // sqrt(1 - C_A^2)
     C_L00,C_L10,C_L11,C_L20,C_L21,C_L22,  // Cholesky factor of Lambda
     NGHOST,
     C_NOISE=NGHOST,      // Cholesky factor of the covariance of the random
                          //   part of the rotational and vibrational energy
                          //   after the step, 3 entries, scheme usp
     C_EROT=C_NOISE+3,    // expected mean rotational energy after step
     C_EVIB,              // expected mean vibrational energy after step
     C_NU,                // nu of Lambda
     C_RT,                // R T_tr
     C_STRAIN,            // rms of the random strain, scheme usp
     NCOEF};

// indices of cell moments

enum{M_N,M_VX,M_VY,M_VZ,M_PXX,M_PYY,M_PZZ,M_PXY,M_PXZ,M_PYZ,
     M_EROT,M_LEV,M_NDENS,NMOM};

#define DELTA 1024
#define SMALL 1.0e-12
#define TINY 1.0e-300
#define BIG 1.0e20
#define PDFRAC (1.0-1.0e-8)  // nu at most this fraction of its bound
#define NNEWTON 50      // iterations for the decay factor
#define ATOL 1.0e-3     // tolerance of 1 - a^2 where a is lowered
#define NSTRAIN 8       // iterations for the random strain
#define STRAINMAX 0.25  // most of its variance per noise energy
#define NNBR 27         // neighbors of a cell in nbr, with itself
#define NBR_UNKNOWN -1  // entry of nbr not yet looked up
#define NBR_OTHER -2    // no cell of the same size
#define QVIBMAX 0.999    // largest q_vib of an update, a level of 999
#define NFIXED 10    // fixed-point iterations for nu at its bound
#define NBISECT 40   // bisections after them if not converged

/* ---------------------------------------------------------------------- */

static int vss_nargs(int narg, char **arg)
{
  // CollideVSS parses args 3 to N-1, FP keywords follow its keywords

  int iarg = 3;
  while (iarg < narg) {
    if (strcmp(arg[iarg],"relax") == 0) iarg += 2;
    else break;
  }
  return MIN(iarg,narg);
}

/* ---------------------------------------------------------------------- */

CollideFP::CollideFP(SPARTA *sparta, int narg, char **arg) :
  CollideVSS(sparta, vss_nargs(narg,arg), arg)
{
  scheme = USP;
  dtmax_first = 0.0;
  model = FPM;
  model_set = 0;
  hybrid = 0;
  ktau = klambda = 0.0;
  nmin = 3;
  interp = NOINTERP;
  porder = 0;
  prstyle = PRVSS;

  int iarg = vss_nargs(narg,arg);
  while (iarg < narg) {
    if (strcmp(arg[iarg],"scheme") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide command");
      if (strcmp(arg[iarg+1],"first") == 0) scheme = FIRST;
      else if (strcmp(arg[iarg+1],"usp") == 0) scheme = USP;
      else error->all(FLERR,"Illegal collide command");
      iarg += 2;
    } else if (strcmp(arg[iarg],"model") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide command");
      if (strcmp(arg[iarg+1],"fpm") == 0) model = FPM;
      else if (strcmp(arg[iarg+1],"esfpm") == 0) model = ESFPM;
      else if (strcmp(arg[iarg+1],"esfpm+") == 0) model = ESFPMPLUS;
      else error->all(FLERR,"Illegal collide command");
      model_set = 1;
      iarg += 2;
    } else if (strcmp(arg[iarg],"hybrid") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide command");
      if (strcmp(arg[iarg+1],"no") == 0) {
        hybrid = 0;
        iarg += 2;
      } else {
        if (iarg+3 > narg) error->all(FLERR,"Illegal collide command");
        hybrid = 1;
        ktau = input->numeric(FLERR,arg[iarg+1]);
        klambda = input->numeric(FLERR,arg[iarg+2]);
        if (ktau <= 0.0 || klambda <= 0.0)
          error->all(FLERR,"Illegal collide command");
        iarg += 3;
      }
    } else if (strcmp(arg[iarg],"nmin") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide command");
      nmin = input->inumeric(FLERR,arg[iarg+1]);
      if (nmin < 2) error->all(FLERR,"Illegal collide command");
      iarg += 2;
    } else if (strcmp(arg[iarg],"interp") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide command");
      if (strcmp(arg[iarg+1],"no") == 0) interp = NOINTERP;
      else if (strcmp(arg[iarg+1],"random") == 0) interp = RANDOM;
      else if (strcmp(arg[iarg+1],"poly") == 0) {
        if (iarg+3 > narg) error->all(FLERR,"Illegal collide command");
        interp = POLY;
        porder = input->inumeric(FLERR,arg[iarg+2]);
        if (porder != 2 && porder != 4)
          error->all(FLERR,"Illegal collide command");
        iarg++;
      } else error->all(FLERR,"Illegal collide command");
      iarg += 2;
    } else if (strcmp(arg[iarg],"prandtl") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide command");
      if (strcmp(arg[iarg+1],"eucken") == 0) prstyle = EUCKEN;
      else if (strcmp(arg[iarg+1],"vss") == 0) prstyle = PRVSS;
      else error->all(FLERR,"Illegal collide command");
      iarg += 2;
    } else error->all(FLERR,"Illegal collide command");
  }

  // DSMC cells relax internal modes consistent with the Landau-Teller
  //   rates of the FP model, see collide_modify relax/select and
  //   relax/correct; Kim and Jun (2024a) Sec. 5 uses prohibiting double
  //   relaxation in its DSMC for the same reason

  relax_single = 1;
  relax_correct = 1;

  maxcell = 0;
  coef = NULL;
  mcoef = NULL;
  mghost = mncoef = 0;
  coefvalid = NULL;
  skipflag = NULL;
  fpmode = NULL;
  dt_tauc = dx_lambda = NULL;
  nmodecell = 0;

  npmax_fp = 0;
  erot_old = evib_old = NULL;
  lev_old = NULL;
  pblock = NULL;
  fplist = lev_new = NULL;
  celllist = NULL;
  maxlist = 0;
  partlist = listend = NULL;

  ncollstep = 0;

  nmix = 0;
  msp = NULL;
  mixpair = NULL;
  nupair = NULL;
  fric = texch = tdmat = smat = hmat = wmat = NULL;
  fricmat = fricwork = fricrhs = fricsol = multirhs = NULL;
  ustep = tstep = NULL;

  nchan = 0;
  chan = NULL;
  chemw = NULL;
  chemlist = NULL;
  nmixchem = 0;
  chemused = NULL;
  nused = maxused = 0;

  rng = NULL;

  irregular = NULL;
  gridstamp = -1;
  nreply = maxreply = nback = 0;
  replycell = replyghost = NULL;
  reply = NULL;
  nbr = NULL;
  stenfull = NULL;
  maxsend = maxrecv = 0;
  proclist = NULL;
  sbuf = rbuf = NULL;

  maxsten = 0;
  sten = stenwin = stenord = NULL;
  pwr = NULL;
}

/* ---------------------------------------------------------------------- */

CollideFP::~CollideFP()
{
  if (copymode) return;

  memory->destroy(coef);
  memory->destroy(mcoef);
  memory->destroy(coefvalid);
  memory->destroy(skipflag);
  memory->destroy(fpmode);
  memory->destroy(dt_tauc);
  memory->destroy(dx_lambda);
  memory->destroy(erot_old);
  memory->destroy(evib_old);
  memory->destroy(lev_old);
  memory->destroy(pblock);
  memory->destroy(lev_new);
  memory->destroy(fplist);
  memory->destroy(celllist);
  memory->destroy(partlist);
  memory->destroy(listend);
  memory->destroy(proclist);
  memory->destroy(sbuf);
  memory->destroy(rbuf);
  memory->destroy(sten);
  memory->destroy(stenwin);
  memory->destroy(stenord);
  memory->destroy(pwr);
  delete [] msp;
  memory->destroy(mixpair);
  memory->destroy(nupair);
  memory->destroy(fric);
  memory->destroy(texch);
  memory->destroy(tdmat);
  memory->destroy(smat);
  memory->destroy(hmat);
  memory->destroy(wmat);
  memory->destroy(fricmat);
  memory->destroy(fricwork);
  memory->destroy(fricrhs);
  memory->destroy(fricsol);
  memory->destroy(multirhs);
  memory->destroy(ustep);
  memory->destroy(tstep);
  chem_free();
  delete irregular;
  memory->destroy(replycell);
  memory->destroy(replyghost);
  memory->destroy(reply);
  memory->destroy(nbr);
  memory->destroy(stenfull);
  delete rng;
}

/* ---------------------------------------------------------------------- */

void CollideFP::init()
{
  CollideVSS::init();

  if (relaxflag != CONSTANT)
    error->all(FLERR,"Collide fp requires collide relax constant");
  if (ambiflag)
    error->all(FLERR,"Collide fp does not support the ambipolar approximation");

  Particle::Species *species = particle->species;
  for (int m = 0; m < mixture->nspecies; m++) {
    int isp = mixture->species[m];
    if (species[isp].vibdof && vibstyle == SMOOTH)
      error->all(FLERR,"Collide fp does not support vibrate smooth");
    if (species[isp].vibdof > 2 && vibstyle == DISCRETE)
      error->all(FLERR,"Collide fp supports only species with one "
                 "vibrational mode");
    if (species[isp].vibdof == 2 && vibstyle == DISCRETE &&
        species[isp].vibtemp[0] <= 0.0)
      error->all(FLERR,"Collide fp requires a positive vibrational "
                 "temperature");
  }

  // kinetic model: FPM of Kim and Jun (2024a) for a single species by default,
  //   ESFPM of Kim and Jun (2025a) for several species

  if (!model_set) model = (mixture->nspecies > 1) ? ESFPM : FPM;
  int mixmodel = (model == ESFPM || model == ESFPMPLUS);
  if (mixture->nspecies > 1 && !mixmodel)
    error->all(FLERR,"Collide fp single-species model used with "
               "several species");
  if (mixture->nspecies == 1 && mixmodel)
    error->all(FLERR,"Collide fp mixture model used with a single species");

  if (mixture->nspecies != nmix) {
    delete [] msp;
    memory->destroy(mixpair);
    memory->destroy(nupair);
    memory->destroy(fric);
    memory->destroy(texch);
    memory->destroy(tdmat);
    memory->destroy(smat);
    memory->destroy(hmat);
    memory->destroy(wmat);
    memory->destroy(fricmat);
    memory->destroy(fricwork);
    memory->destroy(fricrhs);
    memory->destroy(fricsol);
    memory->destroy(multirhs);
    memory->destroy(ustep);
    memory->destroy(tstep);
    nmix = mixture->nspecies;
    msp = new MixSpecies[nmix];
    memory->create(mixpair,nmix,nmix,"collide:mixpair");
    memory->create(nupair,nmix,nmix,"collide:nupair");
    memory->create(fric,nmix,nmix,"collide:fric");
    memory->create(texch,nmix,nmix,"collide:texch");
    memory->create(tdmat,nmix,nmix,"collide:tdmat");
    memory->create(smat,nmix,nmix,"collide:smat");
    memory->create(hmat,nmix,nmix,"collide:hmat");
    memory->create(wmat,nmix,nmix,"collide:wmat");
    memory->create(fricmat,nmix*nmix,"collide:fricmat");
    memory->create(fricwork,nmix*nmix,"collide:fricwork");
    memory->create(fricrhs,nmix,"collide:fricrhs");
    memory->create(fricsol,nmix,"collide:fricsol");
    memory->create(multirhs,nmix*(6+nmix),"collide:multirhs");
    memory->create(ustep,nmix*nmix,"collide:ustep");
    memory->create(tstep,nmix*nmix,"collide:tstep");
    memory->destroy(mcoef);
    mghost = MH_N + MS_N*nmix;
    mncoef = mghost + MT_N*nmix;
    if (nmix > 1) memory->create(mcoef,maxcell,mncoef,"collide:mcoef");
  }

  if (nmix > 1) mix_init();

  // fast generator for the velocities, seeded by that of CollideVSS

  if (!rng) {
    uint64_t seed = static_cast<uint64_t> (random->uniform()*4294967296.0);
    seed = (seed << 32) ^
      static_cast<uint64_t> (random->uniform()*4294967296.0);
    rng = new RanXoshiro(seed);
  }

  chem_init();

  if (interp && !irregular) irregular = new Irregular(sparta);
  if (interp == POLY) poly_init();
  gridstamp = -1;
}

/* ----------------------------------------------------------------------
   one step of collisions in all owned cells
   reactions and FP update in cells assigned to FP, then DSMC binary
     collisions in the other cells via the parent classes
------------------------------------------------------------------------- */

void CollideFP::collisions()
{
  int nlocal = grid->nlocal;
  int ntotal = nlocal + grid->nghost;
  grow_fp_percell(ntotal);

  Grid::ChildInfo *cinfo = grid->cinfo;
  Grid::ChildCell *cells = grid->cells;
  int dimension = domain->dimension;
  double dt = update->dt;
  double mom[NMOM];
  CellProps cp;

  // forget the bounds of the reaction rates when Collide resets vremax

  if (nchan && update->ntimestep == vre_next) chem_reset(0);
  bigint nreact_fp = 0;

  list_particles();

  // per-cell moments, FP coefficients and switching criterion
  // Kim and Jun (2024b) Sec. 3.2, Eq. (26): FP if dt/tau_c > k_tau or
  //   dx/lambda > k_lambda
  // dx = largest edge of the cell, which Kim and Jun (2024b) leaves
  //   unspecified for non-cubic cells

  for (int icell = 0; icell < nlocal; icell++) {
    fpmode[icell] = -1;
    coefvalid[icell] = 0;
    dt_tauc[icell] = dx_lambda[icell] = 0.0;

    int np = cinfo[icell].count;
    if (np < 2) continue;

    double criteria[2];
    if (nmix > 1) mix_moments(icell,np,criteria);
    else {
      int isp = cell_gather(icell,np);
      if (isp < 0) continue;
      cell_moments(icell,np,mom);
      cell_props(isp,mom,cp);

      // Kim and Jun (2024b) Eqs. (27)-(28)

      criteria[0] = 1.0/cp.tauc;
      criteria[1] = 1.0/(cp.tauc *
        sqrt(8.0*update->boltz*cp.tsafe/(MY_PI*cp.mass)));
    }

    double dx = cells[icell].hi[0] - cells[icell].lo[0];
    dx = MAX(dx,cells[icell].hi[1] - cells[icell].lo[1]);
    if (dimension == 3) dx = MAX(dx,cells[icell].hi[2] - cells[icell].lo[2]);

    dt_tauc[icell] = dt * criteria[0];
    dx_lambda[icell] = dx * criteria[1];

    if (np < nmin) {
      fpmode[icell] = 0;
      continue;
    }
    coefvalid[icell] = 1;

    if (!hybrid) fpmode[icell] = 1;
    else if (dt_tauc[icell] > ktau || dx_lambda[icell] > klambda)
      fpmode[icell] = 1;
    else fpmode[icell] = 0;

    if (scheme == FIRST && fpmode[icell] == 1)
      dtmax_first = MAX(dtmax_first,dt_tauc[icell]);

    // reactions of an FP cell, then the moments of its new composition
    // a cell left with too few particles for the FP update skips it

    if (nchan && fpmode[icell] == 1) {
      int nreaction = chem_cell(icell,np);
      if (nreaction) {
        nreact_fp += nreaction;
        np = cinfo[icell].count;
        listend[icell] = -1;
        if (np < nmin) {
          coefvalid[icell] = 0;
          continue;
        }
        double unused[2];
        mix_moments(icell,np,unused);
      }
    }

    // without interpolation the cells share no coefficients, so they are
    //   updated here with the particle data just gathered; with it, the
    //   coefficients of every cell with at least nmin particles are stored
    //   first
    // for interp poly, those of DSMC cells only once a stencil needs them

    if (fpmode[icell] == 0 && interp != RANDOM) {
      coefvalid[icell] = 2;
      continue;
    }
    if (nmix > 1) {
      if (interp) mix_coeffs(icell);
      else mix_update(icell);
    } else {
      cell_coeffs(cp,mom,coef[icell]);
      if (!interp) fp_update_cell(icell,np);
    }
  }

  nmodecell = nlocal;

  // random and polynomial interpolation find cells by their IDs in
  //   the grid hash

  if (interp) {
    if (!grid->hashfilled) grid->rehash();
    if (gridstamp != grid->nghostset) grid_reset();
    if (interp == POLY)
      for (int i = 0; i < nreply; i++)
        if (replycell[i] >= 0) deferred_coeffs(replycell[i]);
    ghost_exchange();
    if (interp == POLY) {
      poly_stencils();
      for (int icell = 0; icell < nlocal; icell++) {
        if (fpmode[icell] != 1) continue;
        int *ord = stenord[icell];
        int n = (ord[0]+1)*(ord[1]+1)*(ord[2]+1);
        if (n == 1) continue;
        for (int i = 0; i < n; i++) deferred_coeffs(sten[icell][i]);
      }
    }
  }

  // FP update

  if (interp) {
    for (int icell = 0; icell < nlocal; icell++) {
      if (fpmode[icell] != 1 || !coefvalid[icell]) continue;
      int np = cinfo[icell].count;
      if (nmix > 1) {
        mix_sort(icell,np);
        mix_restore(icell);
        mix_step(icell);
      } else {
        cell_gather(icell,np);
        fp_update_cell(icell,np);
      }
    }
  }
  ncollstep++;

  // DSMC in all other cells, cellskip = 1 for FP cells

  for (int icell = 0; icell < nlocal; icell++)
    skipflag[icell] = (fpmode[icell] == 1);
  cellskip = skipflag;
  Collide::collisions();
  cellskip = NULL;

  nreact_one += nreact_fp;
  nreact_running += nreact_fp;
}

/* ----------------------------------------------------------------------
   warn once, over all procs, if scheme first was used in FP cells with a
     timestep longer than the mean collision time during the run
   called by Finish on all procs at the end of each run
------------------------------------------------------------------------- */

void CollideFP::end_of_run()
{
  double dtmax;
  MPI_Allreduce(&dtmax_first,&dtmax,1,MPI_DOUBLE,MPI_MAX,world);
  dtmax_first = 0.0;

  if (dtmax > 1.0 && comm->me == 0) {
    char str[256];
    snprintf(str,256,"Collide fp scheme first used with timesteps of up to "
             "%g mean collision times during this run, it is inaccurate "
             "above 1%s, use scheme usp",dtmax,
             (nmix > 1) ? " and can be unstable for mixtures" : "");
    error->warning(FLERR,str);
  }
}

/* ----------------------------------------------------------------------
   indices of the particles of all owned cells in partlist, cell by cell,
     in the order of the linked lists that Particle::sort() has built
   following a linked list waits for the memory at every particle, since the
     next one is only known then; with the indices at hand, the particles
     are requested NAHEAD in advance
------------------------------------------------------------------------- */

void CollideFP::list_particles()
{
  Particle::OnePart *particles = particle->particles;
  Grid::ChildInfo *cinfo = grid->cinfo;
  int nglocal = grid->nlocal;
  int nplocal = particle->nlocal;

  if (nplocal+NAHEAD > maxlist) {
    maxlist = particle->maxlocal+NAHEAD;
    memory->destroy(partlist);
    memory->create(partlist,maxlist,"collide:partlist");
  }

  int n = 0;
  for (int icell = 0; icell < nglocal; icell++) {
    listend[icell] = n;
    n += cinfo[icell].count;
  }
  for (int i = 0; i < nplocal; i++) partlist[listend[particles[i].icell]++] = i;
  for (int i = 0; i < NAHEAD; i++) partlist[n+i] = 0;
}

/* ----------------------------------------------------------------------
   indices of the NP particles of owned cell Icell, followed by at least
     NAHEAD others to request in advance
------------------------------------------------------------------------- */

int *CollideFP::cell_particles(int icell, int np)
{
  if (listend[icell] >= 0) return &partlist[listend[icell]-np];

  // a cell whose particles were changed by reactions

  int *next = particle->next;
  int n = 0;
  for (int ip = grid->cinfo[icell].first; ip >= 0; ip = next[ip])
    celllist[n++] = ip;
  for (int i = 0; i < NAHEAD; i++) celllist[n+i] = celllist[0];
  return celllist;
}

/* ----------------------------------------------------------------------
   copy the particles of cell Icell of a single species to the per-particle
     arrays: indices to fplist, velocities to pv, rotational energies to
     erot_old and vibrational levels to lev_old
   the loops over these arrays are faster than those over the linked list,
     and each particle is read and written only once per step
   return the species, -1 if the cell cannot be treated
------------------------------------------------------------------------- */

int CollideFP::cell_gather(int icell, int np)
{
  Particle::OnePart *particles = particle->particles;
  Particle::Species *species = particle->species;

  // fplist, not plist of Collide, whose length npmax also sizes the
  //   subcell vectors

  grow_fp_perparticle(np);

  int n = np;
  int *list = cell_particles(icell,np);
  int isp = particles[list[0]].ispecies;
  int flag = 0;
  double *vx = pv[0], *vy = pv[1], *vz = pv[2];
  for (int i = 0; i < n; i++) {
    prefetch_particle(&particles[list[i+NAHEAD]]);
    Particle::OnePart *p = &particles[list[i]];
    fplist[i] = list[i];
    flag |= (p->ispecies != isp);
    vx[i] = p->v[0];
    vy[i] = p->v[1];
    vz[i] = p->v[2];
    erot_old[i] = p->erot;
    evib_old[i] = p->evib;
  }
  if (flag) return -1;

  if (vibstyle == DISCRETE) {
    double fac = 0.0;
    if (species[isp].vibdof)
      fac = 1.0 / (update->boltz*species[isp].vibtemp[0]);
    for (int i = 0; i < n; i++)
      lev_old[i] = static_cast<int> (evib_old[i]*fac + 0.5);
  }

  return isp;
}

/* ----------------------------------------------------------------------
   moments of the NP particles copied by cell_gather(), of cell Icell,
     see Kim and Jun (2024a) Eqs. (2)-(4)
   C_i = c_i - v_i thermal velocity, Pi_ij = <C_i C_j> per unit mass
   M_EROT = mean rotational energy, M_LEV = mean vibrational level
   the sums are taken relative to the velocity of the first particle, so
     that they lose no digits in a fast flow
------------------------------------------------------------------------- */

void CollideFP::cell_moments(int icell, int np, double *mom)
{
  double *vx = pv[0], *vy = pv[1], *vz = pv[2];
  double v0[3] = {vx[0],vy[0],vz[0]};

  double sx = 0.0, sy = 0.0, sz = 0.0, sxx = 0.0, syy = 0.0, szz = 0.0;
  double sxy = 0.0, sxz = 0.0, syz = 0.0;
  for (int i = 0; i < np; i++) {
    double x = vx[i]-v0[0], y = vy[i]-v0[1], z = vz[i]-v0[2];
    sx += x; sy += y; sz += z;
    sxx += x*x; syy += y*y; szz += z*z;
    sxy += x*y; sxz += x*z; syz += y*z;
  }

  double invn = 1.0/np;
  double s[9] = {sx*invn,sy*invn,sz*invn,sxx*invn,syy*invn,szz*invn,
                 sxy*invn,sxz*invn,syz*invn};

  double serot = 0.0;
  bigint slev = 0;
  if (rotstyle != NONE)
    for (int i = 0; i < np; i++) serot += erot_old[i];
  if (vibstyle == DISCRETE)
    for (int i = 0; i < np; i++) slev += lev_old[i];

  mom[M_N] = np;
  mom[M_VX] = v0[0] + s[0];
  mom[M_VY] = v0[1] + s[1];
  mom[M_VZ] = v0[2] + s[2];
  mom[M_PXX] = s[3] - s[0]*s[0];
  mom[M_PYY] = s[4] - s[1]*s[1];
  mom[M_PZZ] = s[5] - s[2]*s[2];
  mom[M_PXY] = s[6] - s[0]*s[1];
  mom[M_PXZ] = s[7] - s[0]*s[2];
  mom[M_PYZ] = s[8] - s[1]*s[2];
  mom[M_EROT] = serot*invn;
  mom[M_LEV] = slev*invn;

  double volume = grid->cinfo[icell].volume / grid->cinfo[icell].weight;
  if (volume == 0.0) error->one(FLERR,"Collision cell volume is zero");
  mom[M_NDENS] = np * update->fnum / volume;
}

/* ----------------------------------------------------------------------
   FP coefficients C of a cell, see enum above, from its moments and the gas
     properties of cell_props(), with the model function
------------------------------------------------------------------------- */

void CollideFP::cell_coeffs(CellProps &cp, double *mom, double *c)
{
  switch (model) {
  case FPM:
    coeffs_fpm(cp,mom,c);
    break;
  }
}

/* ----------------------------------------------------------------------
   coefficients of cell Icell, for a DSMC cell in the stencil of a
     Fokker-Planck cell, if they are not known yet
------------------------------------------------------------------------- */

void CollideFP::deferred_coeffs(int icell)
{
  if (coefvalid[icell] != 2) return;
  coefvalid[icell] = 1;

  int np = grid->cinfo[icell].count;
  if (nmix > 1) {
    double unused[2];
    mix_moments(icell,np,unused);
    mix_coeffs(icell);
  } else {
    double mom[NMOM];
    CellProps cp;
    int isp = cell_gather(icell,np);
    cell_moments(icell,np,mom);
    cell_props(isp,mom,cp);
    cell_coeffs(cp,mom,coef[icell]);
  }
}

/* ----------------------------------------------------------------------
   model-independent properties of a cell from its moments, for
     species Isp: temperatures, energies, VSS viscosity and collision
     time, Prandtl number, internal relaxation times
------------------------------------------------------------------------- */

void CollideFP::cell_props(int isp, double *mom, CellProps &cp)
{
  Particle::Species *species = particle->species;
  double boltz = update->boltz;
  double mass = species[isp].mass;

  int xirot = (rotstyle == NONE) ? 0 : species[isp].rotdof;
  int vibflag = (vibstyle == DISCRETE && species[isp].vibdof == 2);
  double thetav = vibflag ? species[isp].vibtemp[0] : 0.0;

  // temperatures, Kim and Jun (2024a) Eqs. (6)-(7)
  // RT = k T_tr / m, T_vib from the mean level

  // MAX: roundoff if all particles have the same velocity

  double rt = MAX((mom[M_PXX] + mom[M_PYY] + mom[M_PZZ]) / 3.0,0.0);
  double ttr = rt * mass / boltz;
  double trot = xirot ? 2.0*mom[M_EROT] / (xirot*boltz) : 0.0;
  double tvib = vibflag ? tvib_from_level(mom[M_LEV],thetav) : 0.0;

  // the N particles of a cell hold d = 3 (N-1) translational degrees of
  //   freedom about their mean velocity, and N (N-1)/2 pairs collide, so
  //   that the relaxation times are those at the density of N-1
  //   particles, as in DSMC
  // T_tr of the cell has the Gamma distribution of d/2 in equilibrium; since
  //   the exchange rate varies as T_tr^s, s = 1 - omega, the mean exchange
  //   is zero for the driving temperature teq = T_tr N/(N-1) / (1 + 2s/d)
  // not for the first-order scheme, which is that of the paper

  Params &pp = params[isp][isp];
  double fn = 1.0;
  double teq = ttr;
  if (scheme == USP) {
    fn = 1.0 - 1.0/mom[M_N];
    teq = ttr / (fn + 2.0*(1.0-pp.omega)/(3.0*mom[M_N]));
  }

  double etr = 1.5*boltz*ttr;
  double erot = mom[M_EROT];
  double erot_eq = 0.5*xirot*boltz*teq;
  double evib = vibflag ? mom[M_LEV]*boltz*thetav : 0.0;
  double evib_eq = vibflag ? evib_level(teq,thetav)*boltz*thetav : 0.0;

  // VSS viscosity and mean collision time, Kim and Jun (2024a) Eqs. (98)-(100)

  double muref = 5.0*(pp.alpha+1.0)*(pp.alpha+2.0) *
    sqrt(mass*boltz*pp.tref/MY_PI) /
    (4.0*pp.alpha*(5.0-2.0*pp.omega)*(7.0-2.0*pp.omega)*pp.diam*pp.diam);
  double tsafe = MAX(ttr,SMALL);
  double mu = muref * pow(tsafe/pp.tref,pp.omega);
  double press = mom[M_NDENS]*boltz*tsafe;
  double mu_p = mu/press;
  double tauc = pp.alpha*(5.0-2.0*pp.omega)*(7.0-2.0*pp.omega) /
    (5.0*(pp.alpha+1.0)*(pp.alpha+2.0)) * mu_p;

  double prandtl = prandtl_number(isp,xirot,vibflag,thetav,tsafe);

  // relaxation times tau_rot = Z_rot tau_c, tau_vib = Z_vib tau_c,
  //   Kim and Jun (2024a) Eqs. (13)-(15), Z = 1/rotrel, 1/vibrel of the
  //   species file

  double taurot = 0.0, tauvib = 0.0;
  if (xirot) taurot = tauc / (fn*species[isp].rotrel);
  if (vibflag) tauvib = tauc / (fn*species[isp].vibrel[0]);

  double pi6[6] = {mom[M_PXX],mom[M_PYY],mom[M_PZZ],
                   mom[M_PXY],mom[M_PXZ],mom[M_PYZ]};

  cp.mass = mass;
  cp.xirot = xirot;
  cp.vibflag = vibflag;
  cp.thetav = thetav;
  cp.np = mom[M_N];
  cp.rt = rt;
  cp.ttr = ttr;
  cp.teq = teq;
  cp.sexch = 1.0 - pp.omega;
  cp.trot = trot;
  cp.tvib = tvib;
  cp.tsafe = tsafe;
  cp.etr = etr;
  cp.erot = erot;
  cp.erot_eq = erot_eq;
  cp.evib = evib;
  cp.evib_eq = evib_eq;
  cp.mu_p = mu_p;
  cp.tauc = tauc;
  cp.prandtl = prandtl;
  cp.taurot = taurot;
  cp.tauvib = tauvib;
  for (int k = 0; k < 6; k++) cp.pi[k] = pi6[k];
}

/* ----------------------------------------------------------------------
   Prandtl number of species ISP at the temperature T
   prandtl eucken: the Eucken formula, Kim and Jun (2024a) Eq. (101), with
     xi_vib of Kim and Jun (2024a) Eq. (7)
   prandtl vss: that of the heat conductivity of a gas of VSS molecules,
     as DSMC simulates, Pr = c_p mu / kappa
   the internal energy c_j of a mode, in units of k, is carried by the
     self-diffusion of the molecules, r = rho D / mu, and its exchange with
     the translational energy lowers the conductivity, Mason and Monchick
     (1962):
     kappa m / (k mu) = 15/4 + sum_j c_j (r - 2/pi A^2/B_j), A = 5/2 - r,
     B_j = Z_j + 2/pi (5/3 c_j + r), Z_j = 4/pi tau_j p/mu
   r = 3 alpha (7 - 2 omega) / (5 (alpha + 2)) of the VSS model, Koura and
     Matsumoto (1991)
   the coupling of rotation and vibration through the translational heat
     flux is neglected, below 1% in Pr for Z_rot and Z_vib of 5 and above
   both give 2/3 for a monatomic gas; SPARTA's own choice
------------------------------------------------------------------------- */

double CollideFP::prandtl_number(int isp, int xirot, int vibflag,
                                 double thetav, double t)
{
  if (!xirot && !vibflag) return 2.0/3.0;

  if (prstyle == EUCKEN) {
    double xivib = 0.0;
    if (vibflag) {
      double x = thetav/t;
      xivib = (x < 700.0) ? 2.0*x/expm1(x) : 0.0;
    }
    return 2.0*(5.0+xirot+xivib) / (15.0+2.0*(xirot+xivib));
  }

  Particle::Species &sp = particle->species[isp];
  Params &pp = params[isp][isp];
  double r = 3.0*pp.alpha*(7.0-2.0*pp.omega) / (5.0*(pp.alpha+2.0));
  double zfac = 4.0/MY_PI * pp.alpha*(5.0-2.0*pp.omega)*(7.0-2.0*pp.omega) /
    (5.0*(pp.alpha+1.0)*(pp.alpha+2.0));
  double kappa = 3.75, cp = 2.5;
  for (int j = 0; j < 2; j++) {
    if ((j == 0 && !xirot) || (j == 1 && !vibflag)) continue;
    double cj = (j == 0) ? 0.5*xirot : cv_vib(t,thetav)/update->boltz;
    double rel = (j == 0) ? sp.rotrel : sp.vibrel[0];
    cp += cj;
    kappa += cj*r;
    if (rel > 0.0)
      kappa -= cj*2.0/MY_PI*(2.5-r)*(2.5-r) /
        (zfac/rel + 2.0/MY_PI*(5.0/3.0*cj + r));
  }
  return cp/kappa;
}

/* ----------------------------------------------------------------------
   coefficients of the FPM model, Kim and Jun (2024a), from the cell properties
     Cp and the moments Mom, with the first-order scheme of Kim and Jun (2024a)
     Sec. 4 or the USP scheme of Kim and Jun (2025b) Sec. 3
------------------------------------------------------------------------- */

void CollideFP::coeffs_fpm(CellProps &cp, double *mom, double *c)
{
  double boltz = update->boltz;
  double dt = update->dt;
  double mass = cp.mass;
  int xirot = cp.xirot;
  int vibflag = cp.vibflag;
  double thetav = cp.thetav;
  double np = cp.np;
  double rt = cp.rt, ttr = cp.ttr, trot = cp.trot, tvib = cp.tvib;
  double teq = cp.teq;
  double etr = cp.etr, erot = cp.erot, erot_eq = cp.erot_eq;
  double evib = cp.evib, evib_eq = cp.evib_eq;
  double mu_p = cp.mu_p, prandtl = cp.prandtl;
  double taurot = cp.taurot, tauvib = cp.tauvib;
  double *pi6 = cp.pi;

  // energy changes of the modes over the step (per particle)
  // and the decay factor a of the thermal velocity

  double a,b2,nu,tau;
  double strain = 0.0;
  double noise[3] = {0.0,0.0,0.0};
  double derot = 0.0, devib = 0.0;

  if (scheme == FIRST) {

    // first-order scheme, Kim and Jun (2024a) Sec. 4
    // nu from the Prandtl number, raised for the positivity of D_ij,
    //   iteration of Kim and Jun (2024a) Eq. (118) since tau, nu, T_tr^rel
    //   depend on each other
    // if internal modes hotter than T_tr make it converge slowly, from
    //   below the bound, bisect up to nu = 0, which is always admissible,
    //   and keep the admissible end; SPARTA's own choice

    double lmax = eigmax3(pi6);
    double nu0 = 1.0 - 1.5/prandtl;
    double nulo = nu0, nuhi = 0.0;
    double fr = 0.0, fv = 0.0;
    for (int iter = 0; iter <= NFIXED+NBISECT; iter++) {
      tau = 2.0*mu_p*(1.0-nu0);
      fr = xirot ? tau/(2.0*taurot) : 0.0;
      fv = vibflag ? tau/(2.0*tauvib) : 0.0;

      // relaxation energies, Kim and Jun (2024a) Eqs. (22)-(24)
      // a negative relaxation energy drops the exchange term of that
      //   mode, Kim and Jun (2025a) Sec. V.E, but a negative translational
      //   one only limits the exchange, see limit_exchange()

      if (erot + fr*(erot_eq-erot) < 0.0) fr = 0.0;
      if (evib + fv*(evib_eq-evib) < 0.0) fv = 0.0;
      derot = fr*(erot_eq-erot);
      devib = fv*(evib_eq-evib);
      int limited = limit_exchange(etr,derot,devib);

      double rt_rel = (etr - (derot+devib)) / (1.5*mass);
      if (lmax - rt <= SMALL*rt) break;
      double nub = -PDFRAC*rt_rel/(lmax-rt);
      if (nub > nu0 + SMALL) nulo = nu0;
      else if (iter <= NFIXED) break;
      else nuhi = nu0;
      if (limited && iter < NFIXED) iter = NFIXED;
      if (iter < NFIXED) nu0 = nub;
      else if (iter < NFIXED+NBISECT) nu0 = 0.5*(nulo+nuhi);
      else nu0 = nuhi;
    }
    nu = nu0;
    tau = 2.0*mu_p*(1.0-nu);
    fr = xirot ? tau/(2.0*taurot) : 0.0;
    fv = vibflag ? tau/(2.0*tauvib) : 0.0;
    if (erot + fr*(erot_eq-erot) < 0.0) fr = 0.0;
    if (evib + fv*(evib_eq-evib) < 0.0) fv = 0.0;
    derot = fr*(erot_eq-erot);
    devib = fv*(evib_eq-evib);
    limit_exchange(etr,derot,devib);

    // exact OU decay over dt, Kim and Jun (2024a) Eq. (106)
    // expected energies after the step, Kim and Jun (2024a) Eqs. (109)-(111)

    a = exp(-dt/tau);
    b2 = -expm1(-2.0*dt/tau);
    derot *= b2;
    devib *= b2;

  } else {

    // USP scheme, Kim and Jun (2025b) Sec. 3.1
    // rr and aq are the factors by which the shear stress and the heat
    //   flux of the cell change over the step, for N >> 1 those of
    //   Kim and Jun (2025b) Eqs. (15)-(16)
    // for N particles, SPARTA's own: the pairs of the cell collide at
    //   the density of N-1 particles, and the part of the stress and heat
    //   flux of the gas that the mean velocity of the cell carries, h =
    //   1/N and about 3/N, does not relax, so the rest has to relax faster
    //   for the gas to have the viscosity and heat conductivity at the
    //   density of N-1 particles, whose mean over the fluctuations of N is
    //   that of the gas; the factors are concave functions of the
    //   collision rate r, which fluctuates with N, with a variance of h r^2,
    //   so that r is raised for their mean to be that of the mean rate;
    //   for h r > 1/2 the factors approach -1 at half the
    //   rate of those of the paper, so that both stay above -1

    double r0 = 2.0*mu_p;
    double h = 1.0/np;
    double r = dt/r0;
    double rq = prandtl*r;
    r *= 1.0 + h*r/(1.0+r);
    rq *= 1.0 + h*rq/(1.0+rq);
    double rr = (1.0-r)/(1.0+r);
    double aq = (1.0-rq)/(1.0+rq);
    double rrn = 1.0 - 2.0*r/(1.0+r*(1.0-h));
    rr = MAX(rrn,0.5*(rr-1.0));
    if (np > 2.5) {
      double gq = (1.0-rq*(1.0-h)) / (1.0+rq*(1.0-h));
      double aqn = ((gq-h*h)/(1.0-h) - h*(5.0+4.0*rr)/3.0) / (1.0-2.0*h);
      aq = MAX(aqn,0.5*(aq-1.0));
    }

    // second-order energy exchange coefficients, Kim and Jun (2025b)
    //   Eqs. (18)-(21), (24)
    // w = dt/(dt + 2 tau) is capped at 1/2, its value at dt = 2 tau:
    //   for longer steps the trapezoidal rule moves a mode past
    //   equilibrium, by up to twice its distance from it for dt >> tau,
    //   so that it ends as far past it and oscillates without decaying;
    //   with the cap, one mode alone with constant heat capacity ends a
    //   step at most r/(2+r) of its distance past equilibrium,
    //   r = c_v,mode / c_v,trn, and the deviation alternates in sign and
    //   decays geometrically
    // c_v,vib(T_1) is the secant heat capacity of Kim and Jun (2025b)
    //   Eq. (20), with the auxiliary energy of Kim and Jun (2025b)
    //   Eq. (21) as printed, for the step dt/(2 tau_vib) = w/(1-w) of the
    //   capped w and kept non-negative, so that c_v,vib stays bounded

    double cvtr = 1.5*boltz*(1.0-h);
    double cvrot = 0.5*xirot*boltz;
    double cvvib = 0.0;
    double wr = xirot ? MIN(dt/(dt+2.0*taurot),0.5) : 0.0;
    double wv = vibflag ? MIN(dt/(dt+2.0*tauvib),0.5) : 0.0;

    // for few particles, the equilibrium is that of vib_level_cell(), of the
    //   temperature teqv, and T_vib is shifted by the difference

    if (vibflag) {
      double lev_eq =
        vib_level_cell(teq,thetav,1.5*(np-1.0) + cp.sexch);
      double teqv = tvib_from_level(lev_eq,thetav);
      evib_eq = lev_eq*boltz*thetav;
      double evt = evib - wv/(1.0-wv)*(evib_eq - evib);
      evt = MAX(evt,0.0);
      double tvt = tvib_from_level(evt/(boltz*thetav),thetav);
      double tsafe = MAX(teqv,SMALL);
      if (fabs(teqv - tvt) > SMALL*tsafe)
        cvvib = (evib_eq - evt) / (teqv - tvt);
      else cvvib = cv_vib(tsafe,thetav);
      if (cvvib < 0.0) cvvib = cv_vib(tsafe,thetav);
      tvib += teq - teqv;
    }
    double ssum = cvtr + wr*cvrot + wv*cvvib;
    double gtr_rot = 2.0*wr*cvtr*cvrot/ssum;
    double gtr_vib = 2.0*wv*cvtr*cvvib/ssum;
    double grot_vib = 2.0*wr*wv*cvrot*cvvib/ssum;

    // expected energy changes over the step, Kim and Jun (2025b)
    //   Eqs. (38)-(40)

    derot = gtr_rot*(teq-trot) - grot_vib*(trot-tvib);
    devib = gtr_vib*(teq-tvib) + grot_vib*(trot-tvib);

    exchange_noise(np,cvtr,cvrot,cvvib,gtr_rot,gtr_vib,grot_vib,
                   teq,trot,tvib,noise);

    // decay factor a = alpha of the thermal velocity, nu, and the variance
    //   e2 of the random strain, for which the update multiplies the heat
    //   flux by aq and the shear stress by rr
    // for N particles, SPARTA's own: the noise of the velocities is
    //   orthogonal to the thermal velocities and has a fixed energy, see
    //   fp_update_cell(); to first order in the deviation from
    //   equilibrium, its mean over the 3N-4 remaining degrees of freedom
    //   changes the factors a^3 and a^2 + b^2 nu of the paper to
    //   a^3 + 6 a e2 - 3 a bn / (3N-4)  and
    //   a^2 - 7/3 e2 + (3N-5)/(3N-2) gn - bn/(3N-4),
    //   with the noise covariance bn RT delta_ij + gn (Pi_ij - RT delta_ij),
    //   bn = b^2 - dq - 10/3 e2, and the fraction dq of the translational
    //   energy that goes to the internal modes
    // nu < 0 opposes the shear stress of the cell, also that which N
    //   particles have by chance, whose variance would be too small and the
    //   velocity distribution in equilibrium not Maxwellian, with too small
    //   an energy flux to a wall; the random strain, a traceless
    //   symmetric matrix E for which the thermal velocities decay with
    //   a + E, restores that variance, 3 (RT)^2 / (3N-1): e2 is the
    //   variance of its off-diagonal entries
    // as in Kim and Jun (2025b) Eqs. (27)-(31), a is lowered if
    //   the noise covariance is not positive definite, or if it leaves
    //   no energy for the exchange with the internal modes, which
    //   limit_exchange() then limits; rr is kept as far as possible

    // gmin = least gn/bn for which the covariance is positive definite, from
    //   the largest eigenvalue of Pi_ij - RT delta_ij; its upper bound
    //   sqrt(2/3) times the norm is sufficient for most cells

    double s2 = 2.0*(pi6[3]*pi6[3] + pi6[4]*pi6[4] + pi6[5]*pi6[5]);
    for (int k = 0; k < 3; k++) s2 += (pi6[k]-rt)*(pi6[k]-rt);
    double smax = sqrt(2.0/3.0*s2);
    int exact = 0;
    double gmin = (smax > SMALL*rt) ? -PDFRAC*rt/smax : -BIG;
    double e2 = 0.0;
    double bn,gn;

    // the random part of the exchange scales the thermal velocities by a
    //   random factor, whose cube has the mean 1 + 3/8 of the variance of
    //   its square

    double dq = (etr > 0.0) ? (derot+devib)/etr : 0.0;
    if (etr > 0.0) {
      double evar = (noise[0]+noise[1])*(noise[0]+noise[1]) +
        noise[2]*noise[2];
      aq /= 1.0 + 0.375*evar/(etr*etr);
    }
    double aabs = strain_decay(aq,rr*rr,np,dq,e2);

    // for few particles, the heating by hot internal modes can raise a to
    //   its limit 1, which would stop their exchange: a is lowered to that
    //   of the paper if they lose more than the fraction b^2 of their energy

    if (dq < 0.0 && erot+evib > 0.0) {
      double amin = MAX(1.0 + dq*etr/(erot+evib),pow(fabs(aq),2.0/3.0));
      if (amin < aabs*aabs) aabs = sqrt(MAX(amin,SMALL));
    }
    double a2 = aabs*aabs;
    double a2lo = 0.0, a2hi = a2;
    double e2max = e2;
    for (int iter = 0; iter <= NBISECT; iter++) {
      b2 = 1.0 - a2;
      double derot_i = derot, devib_i = devib;
      if (erot + derot_i/b2 < 0.0) derot_i = -b2*erot;
      if (evib + devib_i/b2 < 0.0) devib_i = -b2*evib;
      limit_exchange(b2*etr,derot_i,devib_i);
      dq = (etr > 0.0) ? (derot_i+devib_i)/etr : 0.0;
      e2 = MIN(e2max,STRAINMAX*(b2-dq));
      bn = b2 - dq - 10.0/3.0*e2;
      gn = (rr - a2 + 7.0/3.0*e2 + bn/(3.0*np-4.0)) *
        (3.0*np-2.0)/(3.0*np-5.0);
      if (gn < gmin*bn && !exact) {
        double lmax = eigmax3(pi6);
        gmin = (lmax-rt > SMALL*rt) ? -PDFRAC*rt/(lmax-rt) : -BIG;
        exact = 1;
      }
      if (gn >= gmin*bn) {
        if (iter == 0) break;
        a2lo = a2;
      } else a2hi = a2;
      if (a2 == a2lo && a2hi-a2lo < ATOL*(1.0-a2lo)) break;
      if (iter == NBISECT) break;
      a2 = (iter == NBISECT-1 || a2hi-a2lo < ATOL*(1.0-a2lo)) ?
        a2lo : 0.5*(a2lo+a2hi);
    }
    gn = MAX(gn,gmin*bn);
    gn = MIN(gn,PDFRAC*bn);                    // only for 2 particles

    a = (aq < 0.0) ? -sqrt(a2) : sqrt(a2);
    strain = sqrt(e2);

    // Lambda_ij = RT^rel delta_ij + nu (Pi_ij - RT delta_ij) of this noise,
    //   with RT^rel = RT (1 - dq/b^2); fp_update_cell() scales the noise to
    //   its energy

    nu = gn/bn * (1.0-dq/b2);

    tau = r0*(1.0-nu);
  }

  // relaxation energies e(T^rel) = e + de/b2 must not be negative,
  //   Kim and Jun (2025a) Sec. V.E; instead of the removal of the exchange
  //   proposed there, a negative internal one limits that exchange to
  //   -b2 e, for which e(T^rel) = 0, since the removal would stop a hot
  //   mode from relaxing while its step exceeds b2 e (the first-order
  //   scheme already removes it there); for a negative translational one
  //   limit_exchange() scales the energy gained by the internal modes
  // so no more than about b2 of a hot mode's energy is exchanged per step;
  //   for dt >> tau_c the USP alpha tends to -1 and b2 to 0, and the
  //   relaxation is slower than the Landau-Teller rate; for cold modes,
  //   the iteration above has raised nu and b2 to allow the exchange,
  //   except in a cell without anisotropy

  if (b2 > SMALL) {
    if (erot + derot/b2 < 0.0) derot = -b2*erot;
    if (evib + devib/b2 < 0.0) devib = -b2*evib;
    limit_exchange(b2*etr,derot,devib);
  } else derot = devib = 0.0;

  double etr_rel = etr, erot_rel = erot, evib_rel = evib;
  if (b2 > SMALL) {
    etr_rel = etr - (derot+devib)/b2;
    erot_rel = MAX(erot + derot/b2,0.0);       // MAX: roundoff of -b2 e
    evib_rel = MAX(evib + devib/b2,0.0);
  }
  double rt_rel = etr_rel / (1.5*mass);

  // Lambda_ij = tau D_ij = RT^rel delta_ij + nu (Pi_ij - RT delta_ij),
  //   Kim and Jun (2024a) Eqs. (17), (106); Cholesky factor L
  // nu stays within PDFRAC of its bound, where Lambda is singular and
  //   roundoff would decide whether it can be factorized
  // if Lambda is still not positive definite, as for RT^rel = 0,
  //   fall back to the isotropic nu = 0, also for interp poly

  double lam[6];
  lam[0] = rt_rel + nu*(pi6[0]-rt);
  lam[1] = rt_rel + nu*(pi6[1]-rt);
  lam[2] = rt_rel + nu*(pi6[2]-rt);
  lam[3] = nu*pi6[3];
  lam[4] = nu*pi6[4];
  lam[5] = nu*pi6[5];
  if (!cholesky3(lam,&c[C_L00])) {
    c[C_L00] = c[C_L11] = c[C_L22] = sqrt(MAX(rt_rel,0.0));
    c[C_L10] = c[C_L20] = c[C_L21] = 0.0;
    nu = 0.0;
    if (scheme == USP) tau = 2.0*mu_p;
  }

  c[C_VX] = mom[M_VX];
  c[C_VY] = mom[M_VY];
  c[C_VZ] = mom[M_VZ];
  c[C_RTREL] = rt_rel;
  c[C_RT] = rt;
  for (int k = 0; k < 6; k++) c[C_S0+k] = pi6[k] - ((k < 3) ? rt : 0.0);
  c[C_NU] = nu;
  c[C_A] = a;
  c[C_B] = sqrt(MAX(b2,0.0));
  c[C_KTROT] = xirot ? 2.0*erot_rel/xirot : 0.0;
  c[C_QVIB] = 0.0;
  if (vibflag && evib_rel > 0.0) {
    double lev = evib_rel/(boltz*thetav);
    c[C_QVIB] = lev/(1.0+lev);
  }
  c[C_STRAIN] = strain;
  for (int k = 0; k < 3; k++) c[C_NOISE+k] = noise[k];
  c[C_EROT] = erot + derot;
  c[C_EVIB] = evib + devib;
}

/* ----------------------------------------------------------------------
   mean vibrational level toward which a mode relaxes in a cell of the
     translational energy E = H k T, scheme usp
   E fluctuates with the Gamma distribution of shape 3 (N-1)/2, weighted
     with the exchange rate, which varies as T^s, that of the shape
     H = 3 (N-1)/2 + s
   l(T) of evib_level() is convex, so that its mean over the cells is larger
     than l at the mean temperature, by a factor for few particles and T
     well below THETAV
   since the mean of (1 - e/E)^(H-1) for E > e, else 0, is exp(-e/kT0) for
     the mean energy H k T0, the sum of these terms for e = 1,2,... quanta
     has exactly the mean l(T0); SPARTA's own
   for T > 2 THETAV, where l(T) is almost linear, l / (1 + T^2 l'' / (2 H l))
     replaces the sum, which has many terms there
------------------------------------------------------------------------- */

double CollideFP::vib_level_cell(double t, double thetav, double h)
{
  if (t <= 0.0) return 0.0;
  double x = thetav/t;
  if (x >= h) return 0.0;
  if (x < 0.5) {
    double lev = 1.0/expm1(x);
    double curv = x*(1.0+lev)*(x*(1.0+2.0*lev) - 2.0);     // T^2 l'' / l
    return lev/MAX(1.0+0.5*curv/h,0.5);
  }

  // once the terms are small, the rest is that of a geometric series

  double sum = 0.0, last = 0.0;
  for (int k = 1; k*x < h; k++) {
    double term = exp((h-1.0)*log1p(-k*x/h));
    sum += term;
    if (term < 1.0e-3*sum) {
      sum += term*term/(last-term);
      break;
    }
    last = term;
  }
  return sum;
}

/* ----------------------------------------------------------------------
   random part of the energy exchange between the modes over a step, for
     NP particles, the heat capacities CT, CR, CV per particle of the
     translational, rotational and vibrational modes, the exchange
     coefficients GTR, GTV, GRV and the temperatures TT, TR, TV
   in equilibrium, the mean energies e_rot and e_vib of a cell of given
     total energy fluctuate with the covariance
     S = k T^2 / N (diag(CR,CV) - (CR,CV)(CR,CV)^T / C), C = CT + CR + CV
   the exchange multiplies a deviation by the matrix A, so that it keeps S
     if a random part of covariance S - A S A^T is added
   without it, T_tr of a cell would fluctuate too little and the velocity
     distribution of the gas would not be Maxwellian; SPARTA's own
   L = Cholesky factor of that covariance, L00, L10, L11
------------------------------------------------------------------------- */

void CollideFP::exchange_noise(double np, double ct, double cr, double cv,
                               double gtr, double gtv, double grv,
                               double tt, double tr, double tv, double *l)
{
  double c = ct + cr + cv;
  if (cr + cv <= 0.0) return;
  double t = (ct*tt + cr*tr + cv*tv) / c;
  double skt = update->boltz*t*t/np;

  double srr = skt*cr*(ct+cv)/c;
  double svv = skt*cv*(ct+cr)/c;
  double srv = -skt*cr*cv/c;

  double arr = 1.0, arv = 0.0, avr = 0.0, avv = 1.0;
  if (cr > 0.0) {
    arr -= gtr*(1.0/ct+1.0/cr) + grv/cr;
    avr = -gtv/ct + grv/cr;
  }
  if (cv > 0.0) {
    avv -= gtv*(1.0/ct+1.0/cv) + grv/cv;
    arv = -gtr/ct + grv/cv;
  }

  double qrr = srr - (arr*arr*srr + 2.0*arr*arv*srv + arv*arv*svv);
  double qvv = svv - (avr*avr*srr + 2.0*avr*avv*srv + avv*avv*svv);
  double qrv = srv - (arr*avr*srr + (arr*avv+arv*avr)*srv + arv*avv*svv);

  l[0] = sqrt(MAX(qrr,0.0));
  if (l[0] > 0.0) l[1] = qrv/l[0];
  l[2] = sqrt(MAX(qvv-l[1]*l[1],0.0));
}

/* ----------------------------------------------------------------------
   decay factor |a| of the thermal velocities of NP particles and variance
     E2 of the random strain, for the factor AQ of the third moment and the
     fraction DQ of the thermal energy that the noise gives away, see
     coeffs_fpm()
   RVAR = variance of the shear stress left over the step from the old
     stresses, relative to that in equilibrium
   E2 is limited to STRAINMAX of the energy of the noise, which grows with
     E2 since a decreases, so that the limit applies to the solution only
------------------------------------------------------------------------- */

double CollideFP::strain_decay(double aq, double rvar, double np, double dq,
                               double &e2)
{
  double pn = 1.0/(3.0*np-4.0);
  double ka = 3.0/(3.0*np-4.0);
  double kd = 6.0+10.0/3.0*ka;
  aq = fabs(aq);

  double amax = sqrt(1.0-SMALL);

  // a reaches its limit 1 if the thermal velocities gain energy, dq < 0:
  //   e2 is then the smaller root of f2 below at a = 1, a quadratic
  //   equation, unless f1 at this e2 has a root a < 1

  double emax = (aq - 1.0 - ka*dq)/kd;
  if (emax >= 0.0) {
    double h = 1.0 + dq*pn;
    double p = 10.0/3.0*pn;
    double c = h*h - rvar;
    double b = 4.0/3.0*(3.0*np-1.0) - 2.0*h*p;
    double disc = b*b - 4.0*p*p*c;
    e2 = 0.0;
    if (c > 0.0) {
      e2 = -STRAINMAX*dq;
      if (disc >= 0.0) e2 = MIN(e2,2.0*c/(b+sqrt(disc)));
    }
    if (e2 <= emax) return amax;
  }

  // Newton iteration for the two relations
  //   f1 = (1+ka) a^3 - (ka (1-dq) - kd e2) a - aq = 0
  //   f2 = d e2 - g0^2 + rvar = 0, d = 4/3 (3N-1) a^2, for e2 > 0
  // until the last step, whose error is of the order of its square, is a
  //   small fraction of 1 - a, i.e. of the energy of the noise
  // a stays on the outer root of f1, a^2 >= kb / (1+ka), where f1a > 0

  double a = sqrt(MIN(MAX((cbrt(aq*aq) + ka*(1.0-dq))/(1.0+ka),SMALL),
                      1.0-SMALL));
  e2 = 0.0;
  int converged = 0;
  for (int iter = 0; iter < NSTRAIN; iter++) {
    double a2 = a*a;
    double kb = ka*(1.0-dq) - kd*e2;
    double g0 = a2 - (1.0-a2-dq-10.0/3.0*e2)*pn;
    double d = 4.0/3.0*(3.0*np-1.0)*a2;
    double f1 = ((1.0+ka)*a2-kb)*a - aq;
    double f1a = 3.0*(1.0+ka)*a2 - kb;
    double f1e = kd*a;
    double f2 = d*e2 - g0*g0 + rvar;
    double f2a = 2.0*(d*e2/a - 2.0*g0*a*(1.0+pn));
    double f2e = d - 20.0/3.0*g0*pn;
    double det = f1a*f2e - f1e*f2a;
    double de = (det > 0.0) ? (f1a*f2-f2a*f1)/det : e2;
    de = MIN(de,e2);
    double da = (f1-f1e*de)/f1a;
    a -= da;
    e2 -= de;
    if (fabs(da)+fabs(de) < ATOL*(1.0-a)) {
      converged = 1;
      break;
    }
    if (a >= amax) break;
    a = MAX(a,sqrt(MAX((ka*(1.0-dq)-kd*e2)/(1.0+ka),SMALL)));
  }
  a = MIN(MAX(a,sqrt(SMALL)),amax);

  // no convergence: e2 = that of f2 for the root a of f1 at e2, by
  //   substitution while e2 grows, then by bisection

  if (!converged) {
    double lo = 0.0, hi = -1.0;
    e2 = 0.0;
    for (int iter = 0; iter < NBISECT; iter++) {
      a = decay_factor(aq,ka,ka*(1.0-dq)-kd*e2,1.0);
      double g0 = a*a - (1.0-a*a-dq-10.0/3.0*e2)*pn;
      double e2new = MAX(0.75*(g0*g0-rvar)/((3.0*np-1.0)*a*a),0.0);
      e2new = MIN(e2new,STRAINMAX*MAX(1.0-dq,0.0));
      if (fabs(e2new-e2) <= ATOL*e2new) break;
      if (e2new > e2) lo = e2;
      else hi = e2;
      e2 = (hi < 0.0) ? e2new : 0.5*(lo+hi);
    }
  }

  for (int iter = 0; iter < NBISECT; iter++) {
    double e2max = MAX(STRAINMAX*(1.0-a*a-dq),0.0);
    if (e2 <= (1.0+ATOL)*e2max) break;
    e2 = e2max;
    a = decay_factor(aq,ka,ka*(1.0-dq)-e2*kd,1.0);
  }
  return a;
}

/* ----------------------------------------------------------------------
   random traceless symmetric matrix E for the decay of the thermal
     velocities with A + E, see coeffs_fpm(), with off-diagonal entries of
     rms STRAIN
   A + E is scaled by f so that the energy of the decayed velocities is
     its mean over E, A^2 + 10/3 STRAIN^2 of the old one, for their second
     moments RT delta_ij + S0_ij; otherwise it changes by the order of E,
     i.e. sqrt(dt), and leaves no energy for that of the noise, of the order
     of dt
   returns ES = f (A + E) - A
------------------------------------------------------------------------- */

void CollideFP::random_strain(double a, double strain, double rt, double *s0,
                              double *es)
{
  for (int k = 0; k < 3; k++) {
    es[k] = sqrt(2.0)*strain*rng->gaussian();
    es[k+3] = strain*rng->gaussian();
  }
  double tr = (es[0]+es[1]+es[2])/3.0;
  for (int k = 0; k < 3; k++) es[k] -= tr;

  double h[6] = {a+es[0],a+es[1],a+es[2],es[3],es[4],es[5]};
  double hh[6];                                    // H H
  hh[0] = h[0]*h[0] + h[3]*h[3] + h[4]*h[4];
  hh[1] = h[3]*h[3] + h[1]*h[1] + h[5]*h[5];
  hh[2] = h[4]*h[4] + h[5]*h[5] + h[2]*h[2];
  hh[3] = h[0]*h[3] + h[3]*h[1] + h[4]*h[5];
  hh[4] = h[0]*h[4] + h[3]*h[5] + h[4]*h[2];
  hh[5] = h[3]*h[4] + h[1]*h[5] + h[5]*h[2];
  double e = rt*(hh[0]+hh[1]+hh[2]) + hh[0]*s0[0] + hh[1]*s0[1] +
    hh[2]*s0[2] + 2.0*(hh[3]*s0[3] + hh[4]*s0[4] + hh[5]*s0[5]);
  double f = (rt > 0.0 && e > 0.0) ?
    sqrt(3.0*rt*(a*a + 10.0/3.0*strain*strain)/e) : 0.0;
  for (int k = 0; k < 6; k++) es[k] = f*h[k] - ((k < 3) ? a : 0.0);
}

/* ----------------------------------------------------------------------
   outer root a >= 0 of (1+KA) a^3 - KB a = AQ for AQ >= 0, by Newton
     iteration from ASTART, an upper bound or close to the root
   from above, and after one step from a point close below, it converges
     monotonically
------------------------------------------------------------------------- */

double CollideFP::decay_factor(double aq, double ka, double kb, double astart)
{
  double a = MAX(astart,sqrt(MAX(kb,0.0)/(1.0+ka)));
  for (int iter = 0; iter < NNEWTON; iter++) {
    double a2 = a*a;
    double da = (((1.0+ka)*a2-kb)*a - aq) / (3.0*(1.0+ka)*a2 - kb);
    a -= da;
    if (fabs(da) < 1.0e-9*(1.0-a)) break;
  }
  a = MAX(a,sqrt(SMALL));
  return MIN(a,sqrt(1.0-SMALL));
}

/* ----------------------------------------------------------------------
   MEAN plus the Gaussian deviation DEV of variance VAR, for an energy that
     must not be negative
   a mode with little energy, as vibration at a low temperature, has a
     deviation larger than its mean, and cutting it off at zero would heat
     the mode: a lognormal variable of the same mean and variance, a
     function of the same DEV, replaces the sum then
   SPARTA's own
------------------------------------------------------------------------- */

double CollideFP::positive_random(double mean, double dev, double var)
{
  if (var <= 0.0) return mean;
  if (mean <= 0.0) return 0.0;
  if (var < 0.0625*mean*mean && mean+dev >= 0.0) return mean+dev;
  double s2 = log1p(var/(mean*mean));
  return mean*exp(dev*sqrt(s2/var) - 0.5*s2);
}

/* ----------------------------------------------------------------------
   limit the energy DEROT + DEVIB that the internal modes take from the
     translational mode over a step to ETMAX, for which e_tr(T^rel) >= 0
   only the gains are scaled, by a common factor, a loss of the other mode
     stays; without any exchange, cold internal modes would never relax,
     since the state of the cell then stays the same; SPARTA's own choice
   return 1 if limited, else 0
------------------------------------------------------------------------- */

int CollideFP::limit_exchange(double etmax, double &derot, double &devib)
{
  etmax *= PDFRAC;
  if (derot + devib <= etmax) return 0;
  double gain = MAX(derot,0.0) + MAX(devib,0.0);
  double loss = MIN(derot,0.0) + MIN(devib,0.0);
  double f = (etmax - loss)/gain;
  if (derot > 0.0) derot *= f;
  if (devib > 0.0) devib *= f;
  return 1;
}

/* ----------------------------------------------------------------------
   FP update of all particles in cell Icell, then the conservative
     correction of Kim and Jun (2024a) Sec. 4.4 with this cell's own moments
   works on the arrays of cell_gather(), and writes the particles at its end
------------------------------------------------------------------------- */

void CollideFP::fp_update_cell(int icell, int np)
{
  Particle::OnePart *particles = particle->particles;
  Particle::Species *species = particle->species;
  double boltz = update->boltz;

  int isp = particles[fplist[0]].ispecies;
  double mass = species[isp].mass;
  int xirot = (rotstyle == NONE) ? 0 : species[isp].rotdof;
  int vibflag = (vibstyle == DISCRETE && species[isp].vibdof == 2);
  int internal = (xirot || vibflag);
  double kthetav = vibflag ? boltz*species[isp].vibtemp[0] : 0.0;

  // pre-step cell state for the conservative correction

  double *c = coef[icell];
  double vold[3] = {c[C_VX],c[C_VY],c[C_VZ]};
  double rt = c[C_RT];
  double etrold = 1.5*mass*np*rt;

  // random strain of the USP scheme, traceless symmetric, see coeffs_fpm()

  double es[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
  if (c[C_STRAIN] > 0.0)
    random_strain(c[C_A],c[C_STRAIN],rt,&c[C_S0],es);

  // stochastic update of each particle
  // decayed velocities relative to vold in pv, their noise in pw, which is
  //   added after the internal modes, whose energy sets that of the noise

  fp_velocities(icell,np,vold,es,internal);
  double derot = 0.0, devib = 0.0;
  if (internal)
    fp_internal(0,np,xirot,vibflag,interp,c[C_KTROT],c[C_QVIB],c[C_A],c[C_B],
                c[C_B]*c[C_B]);

  // conservative correction, Kim and Jun (2024a) Sec. 4.4, with this cell's
  //   expected energies

  // for the USP scheme, plus their random part, see exchange_noise()

  double erotexp = c[C_EROT];
  double evibexp = c[C_EVIB];
  if (c[C_NOISE] > 0.0 || c[C_NOISE+2] > 0.0) {
    double g0 = rng->gaussian();
    double g1 = rng->gaussian();
    erotexp = positive_random(erotexp,c[C_NOISE]*g0,c[C_NOISE]*c[C_NOISE]);

    // the rounding to whole quanta below adds a variance of f (1-f) quanta
    //   for a fractional part f, which is taken from the random part

    if (vibflag) {
      double evar = c[C_NOISE+1]*c[C_NOISE+1] + c[C_NOISE+2]*c[C_NOISE+2];
      double f = np*evibexp/kthetav;
      f -= floor(f);
      double fvar = f*(1.0-f)*kthetav*kthetav/(static_cast<double> (np)*np);
      if (evar > fvar)
        evibexp = positive_random(evibexp,sqrt(1.0-fvar/evar) *
                                  (c[C_NOISE+1]*g0 + c[C_NOISE+2]*g1),
                                  evar-fvar);
    }
  }

  // rotation: scale to the expected energy, Kim and Jun (2024a) Eq. (112)
  // derot, devib = energy that the modes take

  double frot = 1.0;
  double erandom = 0.0;
  if (xirot) {
    double esum = 0.0, eold = 0.0;
    for (int i = 0; i < np; i++) {
      esum += erot_new[i];
      eold += erot_old[i];
    }
    double erotnew = esum;
    if (esum > 0.0) {
      erotnew = np*erotexp;
      frot = erotnew/esum;
    }
    derot = erotnew - eold;
    erandom += erotnew - np*c[C_EROT];
  }

  // vibration: add or remove quanta at random particles until the
  //   total level equals the expected one, Kim and Jun (2024a)
  //   Eqs. (113)-(115)

  if (vibflag) {
    int itotal = 0;
    double eold = 0.0;
    for (int i = 0; i < np; i++) {
      itotal += lev_new[i];
      eold += evib_old[i];
    }
    int itarget = static_cast<int>
      (np*evibexp/kthetav + rng->uniform());
    itotal = fix_quanta(np,lev_new,itotal,itarget);
    double evibnew = itotal*kthetav;
    devib = evibnew - eold;
    erandom += evibnew - np*c[C_EVIB];
  }

  // sums over the decayed velocities v and the noise w, about their means

  double sv[3],sw[3],svv,svw,sww;
  fp_sums(np,pv,pw,sv,sw,svv,svw,sww);

  // velocity: restore the old mean velocity and set the thermal
  //   energy so that the total energy is conserved
  // if the internal modes took more energy than the translational mode
  //   holds, or there is no thermal motion to take their change, undo
  //   their change in this cell

  double etrtarget = etrold - derot - devib;
  double etrstar = 0.5*mass*(svv + 2.0*svw + sww);

  if (etrtarget < 0.0 || etrstar <= 0.0) {
    erandom = 0.0;
    internal = 0;
    etrtarget = etrold;
  }

  // first-order scheme: scale all thermal velocities, Kim and Jun (2024a)
  //   Eq. (116)

  double chi = (etrstar > 0.0) ? sqrt(etrtarget/etrstar) : 0.0;
  double fv = chi, fw = chi;

  // USP scheme: v = decayed thermal velocities, w = noise
  // remove from the noise its part along v, w' = w - (v.w / v.v) v with
  //   sums over all particles, and scale w' to the missing energy
  // this conserves the energy without a change of the decayed velocities;
  //   scaling all velocities, as in Kim and Jun (2024a) Eq. (116), couples
  //   the scaling factor to the noise of the stress and heat flux, which
  //   makes them relax too slowly by the order of 1/N; SPARTA's own choice
  // the decayed velocities supply the random part of the energy that the
  //   internal modes take, by a scaling with fr, since it is of the order
  //   of sqrt(dt), but the energy of the noise of the order of dt
  // if the decayed velocities alone have more than the new energy, scale
  //   all velocities

  if (scheme == USP) {
    double c2 = 2.0*etrtarget/mass;
    double fr = 1.0;
    if (erandom != 0.0) {
      double f2 = (svv > 0.0) ? 1.0 - 2.0*erandom/(mass*svv) : 1.0;
      if (f2 > 0.25) {
        fr = sqrt(f2);
        svv *= f2;
        svw *= fr;
      }
    }
    double kap = (svv > SMALL*c2) ? svw/svv : 0.0;
    double wperp = sww - kap*svw;
    if (c2 > svv && wperp > SMALL*sww) {
      fw = sqrt((c2-svv)/wperp);
      fv = 1.0 - fw*kap;
      if (kap == 0.0) {
        // no part along v removed: energy of v + fw w with their product
        double disc = svw*svw + sww*(c2-svv);
        fw = (sqrt(disc)-svw)/sww;
      }
      fv *= fr;
    }
  }

  // new state of the particles

  double v0[3];
  for (int d = 0; d < 3; d++) v0[d] = vold[d] - fv*sv[d] - fw*sw[d];
  for (int i = 0; i < np; i++) {
    double *v = particles[fplist[i]].v;
    v[0] = v0[0] + fv*pv[0][i] + fw*pw[0][i];
    v[1] = v0[1] + fv*pv[1][i] + fw*pw[1][i];
    v[2] = v0[2] + fv*pv[2][i] + fw*pw[2][i];
  }

  if (internal && xirot)
    for (int i = 0; i < np; i++)
      particles[fplist[i]].erot = frot*erot_new[i];

  if (internal && vibflag) {
    for (int i = 0; i < np; i++)
      particles[fplist[i]].evib = lev_new[i]*kthetav;
    if (index_vibmode >= 0) {
      int **vibmode = particle->eiarray[particle->ewhich[index_vibmode]];
      for (int i = 0; i < np; i++) vibmode[fplist[i]][0] = lev_new[i];
    }
  }
}

/* ----------------------------------------------------------------------
   decayed velocities relative to VOLD in pv, and their noise in pw, of the
     NP particles of cell Icell, Kim and Jun (2024a) Eq. (106) or
     Kim and Jun (2025b) Eq. (14), with the random strain ES of the USP
     scheme
   with interpolation and INTERNAL = 1, also the coefficients of the
     internal modes of each particle in pint
   with random interpolation, coefficients of the cell containing
     the pseudo-moved position, Kim and Jun (2024b) Eqs. (20)-(21)
------------------------------------------------------------------------- */

void CollideFP::fp_velocities(int icell, int np, double *vold, double *es,
                              int internal)
{
  double *vx = pv[0], *vy = pv[1], *vz = pv[2];
  double *wx = pw[0], *wy = pw[1], *wz = pw[2];
  double *c = coef[icell];

  if (interp == RANDOM) {
    Particle::OnePart *particles = particle->particles;
    for (int i = 0; i < np; i++) {
      int jcell = target_cell(icell,particles[fplist[i]].x);
      if (jcell < 0 || !coefvalid[jcell]) jcell = icell;
      double *cj = coef[jcell];
      double a = cj[C_A], b = cj[C_B];
      double *l = &cj[C_L00];
      double d0 = vx[i]-vold[0], d1 = vy[i]-vold[1], d2 = vz[i]-vold[2];
      double u0 = cj[C_VX]-vold[0], u1 = cj[C_VY]-vold[1],
        u2 = cj[C_VZ]-vold[2];
      vx[i] = u0 + a*(d0-u0) + (es[0]*d0 + es[3]*d1 + es[4]*d2);
      vy[i] = u1 + a*(d1-u1) + (es[3]*d0 + es[1]*d1 + es[5]*d2);
      vz[i] = u2 + a*(d2-u2) + (es[4]*d0 + es[5]*d1 + es[2]*d2);
      double g0 = rng->gaussian();
      double g1 = rng->gaussian();
      double g2 = rng->gaussian();
      wx[i] = b*(l[0]*g0);
      wy[i] = b*(l[1]*g0 + l[2]*g1);
      wz[i] = b*(l[3]*g0 + l[4]*g1 + l[5]*g2);
      if (internal) {
        pint[0][i] = cj[C_KTROT];
        pint[1][i] = cj[C_QVIB];
        pint[2][i] = a;
        pint[3][i] = b;
        pint[4][i] = b*b;
      }
    }
    return;
  }

  // decay with the matrix h = a + es

  double a = c[C_A], b = c[C_B];
  double h0 = a+es[0], h1 = a+es[1], h2 = a+es[2];
  double h3 = es[3], h4 = es[4], h5 = es[5];
  for (int i = 0; i < np; i++) {
    double d0 = vx[i]-vold[0], d1 = vy[i]-vold[1], d2 = vz[i]-vold[2];
    vx[i] = h0*d0 + h3*d1 + h4*d2;
    vy[i] = h3*d0 + h1*d1 + h5*d2;
    vz[i] = h4*d0 + h5*d1 + h2*d2;
  }

  rng->gaussian(np,wx);
  rng->gaussian(np,wy);
  rng->gaussian(np,wz);

  if (interp == POLY && poly_gather(icell,internal)) {
    poly_velocities(icell,np,vold,internal);
    return;
  }

  double l[6];
  for (int k = 0; k < 6; k++) l[k] = b*c[C_L00+k];
  for (int i = 0; i < np; i++) {
    double g0 = wx[i], g1 = wy[i], g2 = wz[i];
    wx[i] = l[0]*g0;
    wy[i] = l[1]*g0 + l[2]*g1;
    wz[i] = l[3]*g0 + l[4]*g1 + l[5]*g2;
  }

  if (interp && internal)
    for (int i = 0; i < np; i++) {
      pint[0][i] = c[C_KTROT];
      pint[1][i] = c[C_QVIB];
      pint[2][i] = a;
      pint[3][i] = b;
      pint[4][i] = b*b;
    }
}

/* ----------------------------------------------------------------------
   velocities and noise of fp_velocities() with polynomial interpolation:
     U, R T^rel and sigma/rho at the particle position from the
     reconstruction, and Lambda from them with nu of the own cell; a and b
     stay those of the own cell, Kim, Kim and Jun (2024) Sec. III C
   pv holds the velocities relative to VOLD decayed toward 0, pw Gaussian
     random numbers
   the relaxation targets k T_rot^rel and q_vib of the internal modes
     are reconstructed the same way, as the relaxation toward the
     value of the own cell acts as a numerical heat conduction of
     first order in the cell size; Kim, Kim and Jun (2024) treats a
     monatomic gas, so this is SPARTA's own extension
   a particle whose Lambda is not positive definite, which the
     reconstruction does not guarantee, keeps U and Lambda of the own
     cell, and one whose reconstructed k T_rot^rel or target level is
     negative keeps that of the own cell; SPARTA's own choices
------------------------------------------------------------------------- */

void CollideFP::poly_velocities(int icell, int np, double *vold, int internal)
{
  Particle::OnePart *particles = particle->particles;
  double *c = coef[icell];
  double a = c[C_A], b = c[C_B], nu = c[C_NU];
  double *lown = &c[C_L00];

  int nq = internal ? NPOLY : C_KTROT;
  double *x[NBLOCK];
  double val[NPOLY][NBLOCK];
  double l[6][NBLOCK];
  int bad[NBLOCK];

  for (int m = 0; m < np; m += NBLOCK) {
    int n = MIN(NBLOCK,np-m);
    for (int i = 0; i < n; i++) x[i] = particles[fplist[m+i]].x;
    poly_eval(icell,n,x,nq,val);

    // Cholesky factors of Lambda, as cholesky3()

    int nbad = 0;
    for (int i = 0; i < n; i++) {
      double rt = val[C_RTREL][i];
      double d0 = rt + nu*val[C_S0][i];
      double l0 = sqrt(MAX(d0,TINY));
      double linv = 1.0/l0;
      double l1 = nu*val[C_S0+3][i]*linv;
      double d1 = rt + nu*val[C_S0+1][i] - l1*l1;
      double l2 = sqrt(MAX(d1,TINY));
      double l3 = nu*val[C_S0+4][i]*linv;
      double l4 = (nu*val[C_S0+5][i] - l3*l1)/l2;
      double d2 = rt + nu*val[C_S0+2][i] - l3*l3 - l4*l4;
      double l5 = sqrt(MAX(d2,TINY));
      l[0][i] = l0; l[1][i] = l1; l[2][i] = l2;
      l[3][i] = l3; l[4][i] = l4; l[5][i] = l5;
      bad[i] = !(rt > 0.0 && d0 > 0.0 && d1 > 0.0 && d2 > 0.0);
      nbad += bad[i];
    }
    if (nbad)
      for (int i = 0; i < n; i++) {
        if (!bad[i]) continue;
        for (int k = 0; k < 3; k++) val[C_VX+k][i] = vold[k];
        for (int k = 0; k < 6; k++) l[k][i] = lown[k];
      }

    double *vx = &pv[0][m], *vy = &pv[1][m], *vz = &pv[2][m];
    double *wx = &pw[0][m], *wy = &pw[1][m], *wz = &pw[2][m];
    for (int i = 0; i < n; i++) {
      vx[i] += (1.0-a)*(val[C_VX][i]-vold[0]);
      vy[i] += (1.0-a)*(val[C_VY][i]-vold[1]);
      vz[i] += (1.0-a)*(val[C_VZ][i]-vold[2]);
      double g0 = b*wx[i], g1 = b*wy[i], g2 = b*wz[i];
      wx[i] = l[0][i]*g0;
      wy[i] = l[1][i]*g0 + l[2][i]*g1;
      wz[i] = l[3][i]*g0 + l[4][i]*g1 + l[5][i]*g2;
    }

    if (internal)
      for (int i = 0; i < n; i++) {
        double q = qvib_from_level(val[C_QVIB][i]);
        pint[0][m+i] = (val[C_KTROT][i] >= 0.0) ? val[C_KTROT][i] : c[C_KTROT];
        pint[1][m+i] = (q >= 0.0) ? q : c[C_QVIB];
        pint[2][m+i] = a;
        pint[3][m+i] = b;
        pint[4][m+i] = b*b;
      }
  }
}

/* ----------------------------------------------------------------------
   new rotational energies erot_new and vibrational levels lev_new of the N
     particles from index FIRST on, from erot_old and lev_old
   coefficients: those of pint if PERPART = 1, else the temperature KTR of
     rotation in energy units, its decay factor A and noise factor B, q_vib
     Q and relaxed fraction B2VIB of vibration
   rotation: the energy is the sum of the squares of one Ornstein-Uhlenbeck
     variable per degree of freedom; its new distribution depends only on
     the old sum, so the first variable can start with all of the energy
   Kim and Jun (2024a) Eq. (107), Kim and Jun (2025a) Eq. (110) and
     Kim and Jun (2025b) Eq. (22) use the Milstein scheme, which replaces
     the noise of all but one variable by its mean, 0.5 k T b^2 each
   sampling the noise of every variable is SPARTA's own: the mean energy is
     the same, but the scheme of the papers gives too few particles of
     high energy
------------------------------------------------------------------------- */

void CollideFP::fp_internal(int first, int n, int xirot, int vibflag,
                            int perpart, double ktr, double q, double a,
                            double b, double b2vib)
{
  if (xirot) {
    double *eold = &erot_old[first];
    double *enew = &erot_new[first];
    double sigma = sqrt(0.5*MAX(ktr,0.0))*b;

    rng->gaussian(n,gran);
    if (perpart) {
      double *pktr = &pint[0][first];
      double *pa = &pint[2][first];
      double *pb = &pint[3][first];
      for (int i = 0; i < n; i++) {
        double r = sqrt(MAX(eold[i],0.0))*pa[i] +
          sqrt(0.5*MAX(pktr[i],0.0))*pb[i]*gran[i];
        enew[i] = r*r;
      }
      for (int k = 1; k < xirot; k++) {
        rng->gaussian(n,gran);
        for (int i = 0; i < n; i++)
          enew[i] += 0.5*MAX(pktr[i],0.0)*pb[i]*pb[i]*gran[i]*gran[i];
      }
    } else {
      for (int i = 0; i < n; i++) {
        double r = sqrt(MAX(eold[i],0.0))*a + sigma*gran[i];
        enew[i] = r*r;
      }
      for (int k = 1; k < xirot; k++) {
        rng->gaussian(n,gran);
        for (int i = 0; i < n; i++)
          enew[i] += sigma*sigma*gran[i]*gran[i];
      }
    }
  }

  // vibration, with the relaxed fraction b^2 of the step

  if (!vibflag) return;
  for (int m = first; m < first+n; m++) {
    if (perpart) {
      q = pint[1][m];
      b2vib = pint[4][m];
    }
    lev_new[m] = vib_sample(lev_old[m],q,b2vib);
  }
}

/* ----------------------------------------------------------------------
   add or remove quanta at random ones of the N levels LEV until their sum,
     ITOTAL, is ITARGET
   return the new sum
------------------------------------------------------------------------- */

int CollideFP::fix_quanta(int n, int *lev, int itotal, int itarget)
{
  itarget = MAX(itarget,0);
  while (itotal != itarget) {
    int i = static_cast<int> (n*rng->uniform());
    if (i >= n) i = n-1;
    if (itotal < itarget) {
      lev[i]++;
      itotal++;
    } else if (lev[i] > 0) {
      lev[i]--;
      itotal--;
    }
  }
  return itotal;
}

/* ----------------------------------------------------------------------
   means SV, SW of the N vectors V and W and sums SVV, SVW, SWW of their
     products about these means
------------------------------------------------------------------------- */

void CollideFP::fp_sums(int n, double **v, double **w, double *sv, double *sw,
                        double &svv, double &svw, double &sww)
{
  double *vx = v[0], *vy = v[1], *vz = v[2];
  double *wx = w[0], *wy = w[1], *wz = w[2];

  double v0 = 0.0, v1 = 0.0, v2 = 0.0, w0 = 0.0, w1 = 0.0, w2 = 0.0;
  double vv = 0.0, vw = 0.0, ww = 0.0;
  for (int i = 0; i < n; i++) {
    double a = vx[i], b = vy[i], c = vz[i];
    double d = wx[i], e = wy[i], f = wz[i];
    v0 += a; v1 += b; v2 += c;
    w0 += d; w1 += e; w2 += f;
    vv += a*a + b*b + c*c;
    vw += a*d + b*e + c*f;
    ww += d*d + e*e + f*f;
  }

  double s[6] = {v0,v1,v2,w0,w1,w2};
  svv = vv; svw = vw; sww = ww;
  for (int d = 0; d < 3; d++) {
    sv[d] = s[d]/n;
    sw[d] = s[3+d]/n;
    svv -= n*sv[d]*sv[d];
    svw -= n*sv[d]*sw[d];
    sww -= n*sw[d]*sw[d];
  }
}

/* ----------------------------------------------------------------------
   local index of the cell containing the pseudo-moved position
     x* = x + dx (U - 1/2) of a particle in cell Icell, Kim and Jun (2024b)
     Eq. (21)
   return Icell if Icell is cut by surfaces, or if x* is in Icell,
     is in a cut or split cell, or in no cell this proc holds
   a displacement across a non-periodic box boundary is dropped in
     that dimension only, so the particle still interpolates in the
     others
   Kim and Jun (2024b) uses wall values when x* hits a surface; here the
     particle keeps the values of its own cell
------------------------------------------------------------------------- */

int CollideFP::target_cell(int icell, double *x)
{
  Grid::ChildCell *cells = grid->cells;
  double *lo = cells[icell].lo;
  double *hi = cells[icell].hi;
  int dimension = domain->dimension;

  // no interpolation in or from cells cut by surfaces, whose
  //   neighbors can be on the other side of a surface

  if (cells[icell].nsurf > 0) return icell;

  double xs[3];
  int off[3] = {0,0,0};
  for (int d = 0; d < dimension; d++) {
    xs[d] = x[d] + (hi[d]-lo[d])*(rng->uniform()-0.5);
    if (xs[d] < lo[d]) off[d] = -1;
    else if (xs[d] >= hi[d]) off[d] = 1;
  }
  if (dimension == 2) xs[2] = x[2];
  if (!off[0] && !off[1] && !off[2]) return icell;

  for (int d = 0; d < dimension; d++) {
    if (xs[d] < domain->boxlo[d]) {
      if (domain->bflag[2*d] == PERIODIC) xs[d] += domain->prd[d];
      else {
        xs[d] = x[d];
        off[d] = 0;
      }
    } else if (xs[d] >= domain->boxhi[d]) {
      if (domain->bflag[2*d+1] == PERIODIC) xs[d] -= domain->prd[d];
      else {
        xs[d] = x[d];
        off[d] = 0;
      }
    }
  }

  // a neighbor of the same size is looked up once and then kept in nbr
  // one of another size depends on xs

  int &jnbr = nbr[icell][13 + off[0] + 3*off[1] + 9*off[2]];
  if (jnbr == NBR_UNKNOWN) {
    int j = offset_cell(icell,off);
    if (j < 0) jnbr = NBR_OTHER;
    else if (cells[j].nsplit != 1 || cells[j].nsurf > 0) jnbr = icell;
    else jnbr = j;
  }
  if (jnbr != NBR_OTHER) return jnbr;

  int jcell = grid->id_find_child(0,0,domain->boxlo,domain->boxhi,xs);
  if (jcell < 0) return icell;
  if (cells[jcell].nsplit != 1 || cells[jcell].nsurf > 0) return icell;
  return jcell;
}

/* ----------------------------------------------------------------------
   forget all data that depend on the grid and set up the ghost exchange
   called in the first step of a run and after each change of the grid, on
     all procs in the same step
------------------------------------------------------------------------- */

void CollideFP::grid_reset()
{
  int nlocal = grid->nlocal;
  if (interp == POLY)
    for (int icell = 0; icell < nlocal; icell++) stenfull[icell] = 0;
  else
    for (int icell = 0; icell < nlocal; icell++)
      for (int k = 0; k < NNBR; k++) nbr[icell][k] = NBR_UNKNOWN;

  ghost_plan();
  gridstamp = grid->nghostset;
}

/* ----------------------------------------------------------------------
   set up the communication of ghost_exchange()
   each proc requests from their owners the ghost cells within the reach of
     the pseudo-move, for random interpolation, or of a stencil, for
     polynomial interpolation
   irregular is left with the plan of the replies
------------------------------------------------------------------------- */

void CollideFP::ghost_plan()
{
  Grid::ChildCell *cells = grid->cells;
  int nlocal = grid->nlocal;
  int nghost = grid->nghost;
  int dimension = domain->dimension;

  // bounding box of owned cells

  double bblo[3],bbhi[3];
  bblo[0] = bblo[1] = bblo[2] = BIG;
  bbhi[0] = bbhi[1] = bbhi[2] = -BIG;
  double reach[3] = {0.0,0.0,0.0};
  for (int icell = 0; icell < nlocal; icell++)
    for (int d = 0; d < 3; d++) {
      if (interp == RANDOM)
        reach[d] = MAX(reach[d],0.5*(cells[icell].hi[d]-cells[icell].lo[d]));
      bblo[d] = MIN(bblo[d],cells[icell].lo[d]);
      bbhi[d] = MAX(bbhi[d],cells[icell].hi[d]);
    }

  // requests for unsplit ghost cells within reach of the bounding box,
  //   also across periodic boundaries: half the size of the largest owned
  //   cell, the reach of target_cell(), or for interp poly porder of
  //   their own sizes, the reach of a stencil
  // a ghost cell that only touches the owned cells has nsurf = -1, its
  //   surfaces are not known here, so the owner checks for surfaces

  struct Request {int ighost,ilocal;};

  int nsend = 0;
  for (int g = nlocal; g < nlocal+nghost; g++) {
    coefvalid[g] = 0;
    if (cells[g].nsurf > 0 || cells[g].nsplit != 1) continue;
    int touch = 0;
    for (int sx = -1; sx <= 1 && !touch; sx++)
      for (int sy = -1; sy <= 1 && !touch; sy++)
        for (int sz = -1; sz <= 1 && !touch; sz++) {
          int shift[3] = {sx,sy,sz};
          int ok = 1;
          for (int d = 0; d < 3; d++) {
            if (shift[d] && (d == 2 && dimension == 2)) {ok = 0; break;}
            if (shift[d] && domain->bflag[2*d] != PERIODIC) {ok = 0; break;}
            double glo = cells[g].lo[d] + shift[d]*domain->prd[d];
            double ghi = cells[g].hi[d] + shift[d]*domain->prd[d];
            double eps = SMALL*domain->prd[d] + reach[d];
            if (interp == POLY) eps += porder*(ghi-glo);
            if (ghi < bblo[d]-eps || glo > bbhi[d]+eps) {ok = 0; break;}
          }
          if (ok) touch = 1;
        }
    if (!touch) continue;

    if (nsend == maxsend) {
      maxsend += DELTA;
      memory->grow(proclist,maxsend,"collide:proclist");
      memory->grow(sbuf,maxsend*sizeof(Request),"collide:sbuf");
    }
    Request *req = (Request *) sbuf;
    req[nsend].ighost = g;
    req[nsend].ilocal = cells[g].ilocal;
    proclist[nsend] = cells[g].proc;
    nsend++;
  }

  int nrecv = irregular->create_data_uniform(nsend,proclist,comm->commsortflag);
  int need = nrecv*(int) sizeof(Request);
  if (need > maxrecv) {
    maxrecv = need;
    memory->destroy(rbuf);
    memory->create(rbuf,maxrecv,"collide:rbuf");
  }
  irregular->exchange_uniform(sbuf,sizeof(Request),rbuf);

  nreply = nrecv;
  int ng = (nmix > 1) ? mghost : NGHOST;
  if (nreply > maxreply || !reply) {
    maxreply = MAX(nreply,1);
    memory->destroy(replycell);
    memory->destroy(replyghost);
    memory->create(replycell,maxreply,"collide:replycell");
    memory->create(replyghost,maxreply,"collide:replyghost");
  }
  memory->destroy(reply);
  memory->create(reply,maxreply*(ng+2),"collide:reply");

  Request *rreq = (Request *) rbuf;
  for (int i = 0; i < nreply; i++) {
    int il = rreq[i].ilocal;
    replycell[i] = (il >= 0 && il < nlocal) ? il : -1;
    replyghost[i] = rreq[i].ighost;
  }

  int *rproc;
  memory->create(rproc,maxreply,"collide:rproc");
  irregular->reverse(nreply,rproc);
  nback = irregular->create_data_uniform(nreply,rproc,comm->commsortflag);
  memory->destroy(rproc);

  need = nback*(int) sizeof(double)*(ng+2);
  if (need > maxrecv) {
    maxrecv = need;
    memory->destroy(rbuf);
    memory->create(rbuf,maxrecv,"collide:rbuf");
  }
}

/* ----------------------------------------------------------------------
   copy the coefficients of owned cells to the ghost cells of other procs
     found by ghost_plan()
   the first NGHOST entries of coef, or the first mghost of mcoef for
     the mixture model
------------------------------------------------------------------------- */

void CollideFP::ghost_exchange()
{
  Grid::ChildCell *cells = grid->cells;
  double **gc = (nmix > 1) ? mcoef : coef;
  int ng = (nmix > 1) ? mghost : NGHOST;

  // reply = ighost, valid flag, ng coefficients, as doubles

  for (int i = 0; i < nreply; i++) {
    int il = replycell[i];
    double *r = &reply[i*(ng+2)];
    r[0] = replyghost[i];
    int valid = il >= 0 && coefvalid[il] && cells[il].nsurf == 0 &&
      cells[il].nsplit == 1;
    r[1] = valid;
    for (int m = 0; m < ng; m++) r[2+m] = valid ? gc[il][m] : 0.0;
  }

  irregular->exchange_uniform((char *) reply,sizeof(double)*(ng+2),rbuf);

  double *back = (double *) rbuf;
  for (int i = 0; i < nback; i++) {
    double *r = &back[i*(ng+2)];
    int g = static_cast<int> (r[0]);
    coefvalid[g] = static_cast<int> (r[1]);
    for (int m = 0; m < ng; m++) gc[g][m] = r[2+m];
  }
}

/* ----------------------------------------------------------------------
   weights of the polynomial reconstruction of Kim, Kim and Jun (2024)
     Sec. III A, Eqs. (17)-(20), for orders 2 and 4 and every stencil
     window [m, m+n] of offsets that contains the own cell, m = -n..0:
     the polynomial sum_k C_k xi^k, xi = (x - x_i)/dx, whose means over
     the stencil cells equal their values Phi_r, has C = L^-1 Phi with
     L_rk = ((o_r+1/2)^(k+1) - (o_r-1/2)^(k+1)) / (k+1), o_r = m + r,
     so its value at xi is sum_r w_r(xi) Phi_r, w_r = sum_k (L^-1)_kr xi^k
   in several dimensions the tensor product of these weights gives the
     tensor-product reconstruction of Kim, Kim and Jun (2024) Sec. III B,
     Eqs. (21)-(24)
------------------------------------------------------------------------- */

void CollideFP::poly_init()
{
  int dimension = domain->dimension;
  maxsten = 1;
  for (int d = 0; d < dimension; d++) maxsten *= porder+1;

  memory->destroy(sten);
  memory->destroy(stenwin);
  memory->destroy(stenord);
  memory->destroy(stenfull);
  sten = stenwin = stenord = NULL;
  stenfull = NULL;
  if (maxcell) {
    memory->create(sten,maxcell,maxsten,"collide:sten");
    memory->create(stenwin,maxcell,3,"collide:stenwin");
    memory->create(stenord,maxcell,3,"collide:stenord");
    memory->create(stenfull,maxcell,"collide:stenfull");
  }

  memory->destroy(pwr);
  pwr = NULL;
  if (domain->axisymmetric && maxcell)
    memory->create(pwr,maxcell,25,"collide:pwr");

  for (int ip = 0; ip < 2; ip++) {
    int n = (ip == 0) ? 2 : 4;
    for (int mi = 0; mi <= n; mi++) poly_invert(n,mi-n,-1.0,pwt[ip][mi]);
  }
}

/* ----------------------------------------------------------------------
   weights W of the one-dimensional reconstruction of order N on the
     window [M, M+N] of offsets: W[k][r] = (L^-1)_kr
   planar, Eta < 0: Kim, Kim and Jun (2024) Eqs. (17)-(20),
     L_rk = ((o_r+1/2)^(k+1) - (o_r-1/2)^(k+1)) / (k+1), o_r = M + r,
     the mean of xi^k over cell r
   radial, Eta >= 0: the mean of xi^k over cell r weighted by the
     radius r = h (Eta + xi), Eta = radius of the own cell centre in
     cell sizes h, as the volume of an axisymmetric cell grows with r,
     L_rk = int xi^k (Eta + xi) dxi / int (Eta + xi) dxi;
     SPARTA's own extension of Kim, Kim and Jun (2024)
   Gauss-Jordan elimination with partial pivoting
------------------------------------------------------------------------- */

void CollideFP::poly_invert(int n, int m, double eta, double (*w)[5])
{
  double lmat[5][10];
  for (int r = 0; r <= n; r++) {
    double o = m + r;
    for (int k = 0; k <= n; k++) {
      double i1 = (pow(o+0.5,k+1) - pow(o-0.5,k+1)) / (k+1);
      if (eta < 0.0) lmat[r][k] = i1;
      else {
        double i2 = (pow(o+0.5,k+2) - pow(o-0.5,k+2)) / (k+2);
        lmat[r][k] = (eta*i1 + i2) / (eta + o);
      }
      lmat[r][n+1+k] = (r == k) ? 1.0 : 0.0;
    }
  }

  for (int col = 0; col <= n; col++) {
    int piv = col;
    for (int r = col+1; r <= n; r++)
      if (fabs(lmat[r][col]) > fabs(lmat[piv][col])) piv = r;
    if (piv != col)
      for (int k = 0; k < 2*(n+1); k++) {
        double tmp = lmat[col][k];
        lmat[col][k] = lmat[piv][k];
        lmat[piv][k] = tmp;
      }
    double inv = 1.0/lmat[col][col];
    for (int k = 0; k < 2*(n+1); k++) lmat[col][k] *= inv;
    for (int r = 0; r <= n; r++) {
      if (r == col) continue;
      double f = lmat[r][col];
      for (int k = 0; k < 2*(n+1); k++) lmat[r][k] -= f*lmat[col][k];
    }
  }

  for (int k = 0; k <= n; k++)
    for (int r = 0; r <= n; r++)
      w[k][r] = lmat[k][n+1+r];
}

/* ----------------------------------------------------------------------
   stencils of the polynomial reconstruction for all owned FP cells
   a cell cut by surfaces or split, or one for which no stencil of order
     porder or 2 is found by poly_build(), uses its own values
   the stencil of a cell is kept while the grid does not change and all of
     its cells have valid coefficients, as Kim, Kim and Jun (2024) choose
     the stencils once for a fixed grid
   it is built again in every step in which a cell in its reach has fewer
     than nmin particles; SPARTA's own choice
   error if a stencil cell inside the box is not known to this proc
------------------------------------------------------------------------- */

void CollideFP::poly_stencils()
{
  Grid::ChildCell *cells = grid->cells;
  int nlocal = grid->nlocal;
  int nmissing = 0;

  for (int icell = 0; icell < nlocal; icell++) {
    if (fpmode[icell] != 1) continue;
    if (stenfull[icell]) {
      int *ord = stenord[icell];
      int n = (ord[0]+1)*(ord[1]+1)*(ord[2]+1);
      int valid = 1;
      for (int i = 0; i < n; i++) valid &= (coefvalid[sten[icell][i]] != 0);
      if (valid) continue;
    }

    stenfull[icell] = 0;
    stenord[icell][0] = stenord[icell][1] = stenord[icell][2] = 0;
    if (cells[icell].nsurf > 0 || cells[icell].nsplit != 1) continue;
    stenmiss = 0;
    int flag = poly_build(icell,porder);
    if (flag == 1 && !stenmiss) stenfull[icell] = 1;
    if (flag == 0 && porder == 4) {
      stenord[icell][0] = stenord[icell][1] = stenord[icell][2] = 0;
      flag = poly_build(icell,2);
    }
    if (flag == 0)
      stenord[icell][0] = stenord[icell][1] = stenord[icell][2] = 0;
    if (flag < 0) nmissing++;
  }

  int nall;
  MPI_Allreduce(&nmissing,&nall,1,MPI_INT,MPI_SUM,world);
  if (nall) {
    char str[128];
    sprintf(str,"Collide fp interp poly %d needs ghost cells up to %d "
            "cell sizes away: increase the global gridcut",porder,porder);
    error->all(FLERR,str);
  }
}

/* ----------------------------------------------------------------------
   stencil of order at most Nmax for owned cell Icell, Kim, Kim and Jun
     (2024) Secs. III A-B: in each dimension the window of N+1 cells
     that contains Icell and is as symmetric about it as the available
     cells along that axis allow, the interior-biased stencil of Kim,
     Kim and Jun (2024) near boundaries; in several dimensions the tensor
     product of these windows, all of whose cells must be available
   a cell is available if poly_lookup() returns it
   Kim, Kim and Jun (2024) applies the interior-biased stencil at the
     walls of a uniform grid with the same order in every dimension;
     here a stencil cell can also be missing inside the box, in a cell
     of another size, a cell cut by surfaces or split, or one with fewer
     than nmin particles, which shifts the window in the same way, and a
     dimension without a window of order Nmax takes order 2, or none,
     with the cell value constant along it, as in a box only a few cells
     wide; the tensor product of such one-dimensional reconstructions
     keeps the cell mean as well; SPARTA's own choices
   return 1 if built, 0 if no dimension has a window or a tensor-product
     cell is unavailable, -1 if a cell is not known to this proc
------------------------------------------------------------------------- */

int CollideFP::poly_build(int icell, int nmax)
{
  int dimension = domain->dimension;
  int win[3] = {0,0,0};
  int ord[3] = {0,0,0};
  int off[3];
  int any = 0;

  for (int d = 0; d < dimension; d++) {
    int avail[9];
    for (int o = -nmax; o <= nmax; o++) {
      if (o == 0) {
        avail[o+nmax] = 1;
        continue;
      }
      off[0] = off[1] = off[2] = 0;
      off[d] = o;
      int j = poly_lookup(icell,off);
      if (j == -2) return -1;
      avail[o+nmax] = (j >= 0);
    }

    // windows [m, m+n] in the order of increasing asymmetry,
    //   m = -n/2, -n/2+1, -n/2-1, ..., first of order nmax, then 2

    for (int n = nmax; n >= 2 && !ord[d]; n -= 2) {
      for (int s = 0; s <= n; s++) {
        int m = -n/2 + ((s % 2) ? (s+1)/2 : -(s/2));
        int ok = 1;
        for (int o = m; o <= m+n; o++)
          if (!avail[o+nmax]) {ok = 0; break;}
        if (ok) {
          win[d] = m;
          ord[d] = n;
          any = 1;
          break;
        }
      }
    }
  }
  if (!any) return 0;

  int idx = 0;
  for (int rz = 0; rz <= ord[2]; rz++)
    for (int ry = 0; ry <= ord[1]; ry++)
      for (int rx = 0; rx <= ord[0]; rx++) {
        off[0] = win[0] + rx;
        off[1] = win[1] + ry;
        off[2] = win[2] + rz;
        int j = icell;
        if (off[0] || off[1] || off[2]) {
          j = poly_lookup(icell,off);
          if (j == -2) return -1;
          if (j < 0) return 0;
        }
        sten[icell][idx++] = j;
      }

  for (int d = 0; d < 3; d++) {
    stenwin[icell][d] = win[d] + ord[d];
    stenord[icell][d] = ord[d];
  }

  // radial weights of an axisymmetric cell, see poly_invert()

  if (domain->axisymmetric && ord[1]) {
    double *lo = grid->cells[icell].lo;
    double *hi = grid->cells[icell].hi;
    double eta = 0.5*(lo[1]+hi[1]) / (hi[1]-lo[1]);
    poly_invert(ord[1],win[1],eta,(double (*)[5]) pwr[icell]);
  }
  return 1;
}

/* ----------------------------------------------------------------------
   local index of the cell of the size of owned cell Icell at offset Off (in
     cell sizes) from it, wrapped across periodic boundaries as often as
     needed
   return -1 if it lies outside the box across a non-periodic boundary or
     the cell there differs from Icell in size or position
   return -2 if the cell inside the box is not known to this proc
------------------------------------------------------------------------- */

int CollideFP::offset_cell(int icell, int *off)
{
  Grid::ChildCell *cells = grid->cells;
  int dimension = domain->dimension;
  double *lo = cells[icell].lo;
  double *hi = cells[icell].hi;

  double x[3];
  for (int d = 0; d < 3; d++) {
    x[d] = 0.5*(lo[d]+hi[d]);
    if (d == 2 && dimension == 2) continue;
    x[d] += off[d]*(hi[d]-lo[d]);
    if (x[d] < domain->boxlo[d]) {
      if (domain->bflag[2*d] != PERIODIC) return -1;
      while (x[d] < domain->boxlo[d]) x[d] += domain->prd[d];
    } else if (x[d] >= domain->boxhi[d]) {
      if (domain->bflag[2*d+1] != PERIODIC) return -1;
      while (x[d] >= domain->boxhi[d]) x[d] -= domain->prd[d];
    }
  }

  int j = grid->id_find_child(0,0,domain->boxlo,domain->boxhi,x);
  if (j < 0) return -2;
  for (int d = 0; d < dimension; d++) {
    double h = hi[d] - lo[d];
    double hj = cells[j].hi[d] - cells[j].lo[d];
    double xj = 0.5*(cells[j].lo[d] + cells[j].hi[d]);
    if (fabs(hj-h) > SMALL*domain->prd[d] ||
        fabs(xj-x[d]) > SMALL*domain->prd[d]) return -1;
  }
  return j;
}

/* ----------------------------------------------------------------------
   the cell found by offset_cell() if it can be part of a stencil
   return -1 also if it is split or cut by surfaces, or has no valid
     coefficients (fewer than nmin particles, or a ghost cell its owner
     found cut by surfaces), the latter with stenmiss set
------------------------------------------------------------------------- */

int CollideFP::poly_lookup(int icell, int *off)
{
  Grid::ChildCell *cells = grid->cells;
  int j = offset_cell(icell,off);
  if (j < 0) return j;
  if (cells[j].nsplit != 1 || cells[j].nsurf > 0) return -1;
  if (!coefvalid[j]) {
    stenmiss = 1;
    return -1;
  }
  return j;
}

/* ----------------------------------------------------------------------
   apply the (M+1)x(M+1) weights W along one dimension of a stencil of N
     cells with NQ values each, from IN to OUT
   cells that differ only in this dimension are STRIDE apart
------------------------------------------------------------------------- */

template<int M>
static void poly_line(int n, int stride, int nq, double (*w)[5],
                      const double * __restrict in, double * __restrict out)
{
  int step = stride*nq;
  for (int base = 0; base < n; base += (M+1)*stride)
    for (int i = base; i < base+stride; i++) {
      const double *v0 = &in[i*nq], *v1 = v0+step, *v2 = v1+step;
      const double *v3 = (M == 4) ? v2+step : v0;
      const double *v4 = (M == 4) ? v3+step : v0;
      for (int k = 0; k <= M; k++) {
        double *o = &out[i*nq+k*step];
        double *wk = w[k];
        double w0 = wk[0], w1 = wk[1], w2 = wk[2];
        if (M == 4) {
          double w3 = wk[3], w4 = wk[4];
          for (int q = 0; q < nq; q++)
            o[q] = w0*v0[q] + w1*v1[q] + w2*v2[q] + w3*v3[q] + w4*v4[q];
        } else
          for (int q = 0; q < nq; q++)
            o[q] = w0*v0[q] + w1*v1[q] + w2*v2[q];
      }
    }
}

/* ----------------------------------------------------------------------
   coefficients polyc of the polynomials of the NQ cell values in polyval of
     cell Icell: sum_k polyc[q][k] xi^kx eta^ky zeta^kz, k with kx fastest,
     from the values at its stencil cells, which the weights of
     poly_invert() take to those of the polynomials one dimension after the
     other
------------------------------------------------------------------------- */

void CollideFP::poly_transform(int icell, int nq)
{
  int *ord = stenord[icell];
  int nd[3] = {ord[0]+1,ord[1]+1,ord[2]+1};
  int n = nd[0]*nd[1]*nd[2];

  double *in = polyval, *out = polywork;
  int stride = 1;
  for (int d = 0; d < 3; d++) {
    if (!ord[d]) continue;
    double (*w)[5] = pwt[ord[d] == 4][stenwin[icell][d]];
    if (d == 1 && domain->axisymmetric) w = (double (*)[5]) pwr[icell];
    if (ord[d] == 4) poly_line<4>(n,stride,nq,w,in,out);
    else poly_line<2>(n,stride,nq,w,in,out);
    double *tmp = in; in = out; out = tmp;
    stride *= nd[d];
  }

  for (int i = 0; i < n; i++)
    for (int q = 0; q < nq; q++) polyc[q][i] = in[i*nq+q];
}

/* ----------------------------------------------------------------------
   copy the cell values of the stencil of cell Icell to polyval, cell by
     cell, with the target level q/(1-q) in place of q_vib, and transform
     them with poly_transform()
   without INTERNAL energies only the values up to C_KTROT
   return 0 for no reconstruction, else 1
------------------------------------------------------------------------- */

int CollideFP::poly_gather(int icell, int internal)
{
  int *ord = stenord[icell];
  if (!ord[0] && !ord[1] && !ord[2]) return 0;

  int n = (ord[0]+1)*(ord[1]+1)*(ord[2]+1);
  int nq = internal ? NPOLY : C_KTROT;
  int *st = sten[icell];
  for (int k = 0; k < n; k++) {
    double *c = coef[st[k]];
    double *val = &polyval[k*nq];
    for (int q = 0; q < nq; q++) val[q] = c[q];
    if (internal) val[C_QVIB] = c[C_QVIB]/(1.0-c[C_QVIB]);
  }
  poly_transform(icell,nq);
  return 1;
}

/* ----------------------------------------------------------------------
   values Val of the first NQ polynomials of poly_transform() at the N <=
     NBLOCK positions X in cell Icell, Kim, Kim and Jun (2024)
     Eqs. (17)-(24)
------------------------------------------------------------------------- */

void CollideFP::poly_eval(int icell, int n, double **x, int nq,
                          double (*val)[NBLOCK])
{
  int *ord = stenord[icell];
  double *lo = grid->cells[icell].lo;
  double *hi = grid->cells[icell].hi;

  double xi[3][NBLOCK];
  for (int d = 0; d < 3; d++) {
    if (!ord[d]) continue;
    double mid = 0.5*(lo[d]+hi[d]);
    double hinv = 1.0/(hi[d]-lo[d]);
    for (int i = 0; i < n; i++) xi[d][i] = (x[i][d]-mid)*hinv;
  }

  // yz[m] = eta^ky zeta^kz of row m of the coefficients, kx = 0 to ord[0]

  int ny = ord[1]+1, nz = ord[2]+1;
  double yz[25][NBLOCK];
  for (int i = 0; i < n; i++) yz[0][i] = 1.0;
  for (int ky = 1; ky < ny; ky++)
    for (int i = 0; i < n; i++) yz[ky][i] = yz[ky-1][i]*xi[1][i];
  for (int m = ny; m < ny*nz; m++)
    for (int i = 0; i < n; i++) yz[m][i] = yz[m-ny][i]*xi[2][i];

  for (int q = 0; q < nq; q++) {
    double *f = val[q];
    double *c = polyc[q];
    for (int i = 0; i < n; i++) f[i] = 0.0;
    for (int m = 0; m < ny*nz; m++) {
      double *g = yz[m];
      if (ord[0] == 2)
        for (int i = 0; i < n; i++)
          f[i] += g[i]*(c[0] + xi[0][i]*(c[1] + xi[0][i]*c[2]));
      else if (ord[0] == 4)
        for (int i = 0; i < n; i++)
          f[i] += g[i]*(c[0] + xi[0][i]*(c[1] + xi[0][i] *
                        (c[2] + xi[0][i]*(c[3] + xi[0][i]*c[4]))));
      else
        for (int i = 0; i < n; i++) f[i] += g[i]*c[0];
      c += ord[0]+1;
    }
  }
}

/* ----------------------------------------------------------------------
   polynomials of the values of mixture species block Boff of mcoef for owned
     cell Icell: the mean velocity of the species before the step, vmix +
     u^, after it, vmix + u^new, tau D_ij, k T~_rot and the target level
     q/(1-q) of vibration, 3 + 3 + 6 + 2 values
   return 0 if there is no reconstruction or a stencil cell has fewer than
     Npmin particles of the species
   Kim, Kim and Jun (2024) treats a single monatomic gas, whose
     reconstructed U, T and sigma/rho give tau D_ij with nu of the own
     cell; for a mixture, tau D_ij of Kim and Jun (2025a) Eq. (66)
     depends on the production terms of all species, so tau D_ij itself
     is reconstructed; SPARTA's own choice, as the reconstruction of the
     relaxation targets of the internal modes
------------------------------------------------------------------------- */

int CollideFP::poly_gather_mix(int icell, int boff, double npmin)
{
  int *ord = stenord[icell];
  if (!ord[0] && !ord[1] && !ord[2]) return 0;

  int n = (ord[0]+1)*(ord[1]+1)*(ord[2]+1);
  int *st = sten[icell];
  for (int k = 0; k < n; k++) {
    double *c = mcoef[st[k]];
    double *b = &c[boff];
    if (b[MS_NP] < npmin) return 0;
    double *val = &polyval[k*NPOLYMAX];
    for (int i = 0; i < 3; i++) {
      val[i] = c[MH_VX+i] + b[MS_R1+i];
      val[3+i] = c[MH_VX+i] + b[MS_UNEW+i];
    }
    for (int q = 0; q < 6; q++) val[6+q] = b[MS_LAM+q];
    val[12] = b[MS_KTROT];
    val[13] = b[MS_QVIB]/(1.0-b[MS_QVIB]);
  }
  poly_transform(icell,NPOLYMAX);
  return 1;
}

/* ----------------------------------------------------------------------
   q_vib = l/(1+l) of a reconstructed mean target level L, -1 if L < 0
   q_vib is reconstructed through l = q_vib/(1-q_vib), the target
     vibrational energy in quanta, so that the cell means of the target
     energy are kept and q_vib < 1; SPARTA's own choice
------------------------------------------------------------------------- */

double CollideFP::qvib_from_level(double l)
{
  if (l < 0.0) return -1.0;
  return l/(1.0+l);
}

/* ----------------------------------------------------------------------
   mean vibrational level of a harmonic oscillator at temperature T,
     e_vib(T) / (k theta_vib) of Kim and Jun (2024a) Eq. (6)
------------------------------------------------------------------------- */

double CollideFP::evib_level(double t, double thetav)
{
  if (t <= 0.0) return 0.0;
  double x = thetav/t;
  if (x > 700.0) return 0.0;
  return 1.0/expm1(x);
}

/* ----------------------------------------------------------------------
   vibrational temperature from a mean level,
     T_vib = theta_vib / ln(1 + 1/level), inverse of Kim and Jun (2024a)
     Eq. (6)
------------------------------------------------------------------------- */

double CollideFP::tvib_from_level(double lev, double thetav)
{
  if (lev <= 0.0) return 0.0;
  return thetav / log1p(1.0/lev);
}

/* ----------------------------------------------------------------------
   vibrational heat capacity per particle, Kim and Jun (2024a) Eq. (8)
------------------------------------------------------------------------- */

double CollideFP::cv_vib(double t, double thetav)
{
  double x = 0.5*thetav/t;
  if (x > 350.0) return 0.0;
  double s = x/sinh(x);
  return update->boltz*s*s;
}

/* ----------------------------------------------------------------------
   new vibrational level from level LEV after a step that relaxes the mean
     level by the fraction B2 toward that of the ratio Q = exp(-theta_v/T^rel)
   sampled from the exact solution of the harmonic-oscillator master
     equation of Kim and Jun (2024a) Eqs. (19)-(21), with transitions
     n -> n+1 at the rate (n+1) w Q and n -> n-1 at the rate n w, over the
     time t with exp(-w (1-Q) t) = 1 - B2
   each quantum survives with the probability 1 - u, u = B2/(1-Q (1-B2)), and
     the K survivors and the ground state each lead to a geometric number
     of new quanta of the ratio Q u, for B2 = 1 the distribution
     P(n) = (1-Q) Q^n of equilibrium
   Kim and Jun (2024a) Eq. (108) simulates the transitions one by one, whose
     number grows with the step and as the square of the level, and Kim
     and Jun (2025b) Eq. (25) uses tau-leaping, whose probability of a
     downward transition exceeds 1 for large steps; SPARTA's own
   Q is limited to QVIBMAX, which only an extrapolated or strongly relaxed
     cell value exceeds; the correction of the cell sets the energy
------------------------------------------------------------------------- */

int CollideFP::vib_sample(int lev, double q, double b2)
{
  if (b2 <= 0.0) return lev;
  q = MIN(q,QVIBMAX);
  double u = b2/(1.0 - q*(1.0-b2));
  int k = lev ? sample_binomial(lev,1.0-u) : 0;
  return (q > 0.0) ? k + sample_negbinomial(k+1,q*u) : k;
}

/* ----------------------------------------------------------------------
   number of successes in N trials of probability P
------------------------------------------------------------------------- */

int CollideFP::sample_binomial(int n, double p)
{
  if (p >= 1.0) return n;
  if (p <= 0.0) return 0;
  int k = 0;
  for (int i = 0; i < n; i++)
    if (rng->uniform() < p) k++;
  return k;
}

/* ----------------------------------------------------------------------
   sum of R geometric variates of the ratio X, P(k) = (1-X) X^k
------------------------------------------------------------------------- */

int CollideFP::sample_negbinomial(int r, double x)
{
  int k = 0;
  for (int i = 0; i < r; i++) {
    double u = 1.0-rng->uniform();
    if (u < x) k += static_cast<int> (log(u)/log(x));
  }
  return k;
}

/* ----------------------------------------------------------------------
   Cholesky factor of a symmetric 3x3 matrix
   m = xx,yy,zz,xy,xz,yz
   L = L00,L10,L11,L20,L21,L22
   return 0 if the matrix is not positive definite
------------------------------------------------------------------------- */

int CollideFP::cholesky3(double *m, double *l)
{
  if (m[0] <= 0.0) return 0;
  l[0] = sqrt(m[0]);
  double linv = 1.0/l[0];
  l[1] = m[3]*linv;
  double d = m[1] - l[1]*l[1];
  if (d <= 0.0) return 0;
  l[2] = sqrt(d);
  l[3] = m[4]*linv;
  l[4] = (m[5] - l[3]*l[1])/l[2];
  d = m[2] - l[3]*l[3] - l[4]*l[4];
  if (d <= 0.0) return 0;
  l[5] = sqrt(d);
  return 1;
}

/* ----------------------------------------------------------------------
   largest eigenvalue of a symmetric 3x3 matrix
   m = xx,yy,zz,xy,xz,yz
   trigonometric solution of the characteristic cubic
------------------------------------------------------------------------- */

double CollideFP::eigmax3(double *m)
{
  double p1 = m[3]*m[3] + m[4]*m[4] + m[5]*m[5];
  double q = (m[0]+m[1]+m[2])/3.0;
  if (p1 <= SMALL*q*q) return MAX(m[0],MAX(m[1],m[2]));

  double p2 = (m[0]-q)*(m[0]-q) + (m[1]-q)*(m[1]-q) + (m[2]-q)*(m[2]-q) +
    2.0*p1;
  double p = sqrt(p2/6.0);
  double b0 = (m[0]-q)/p, b1 = (m[1]-q)/p, b2 = (m[2]-q)/p;
  double b3 = m[3]/p, b4 = m[4]/p, b5 = m[5]/p;
  double detb = b0*(b1*b2 - b5*b5) - b3*(b3*b2 - b5*b4) + b4*(b3*b5 - b1*b4);
  double r = 0.5*detb;
  double phi;
  if (r <= -1.0) phi = MY_PI/3.0;
  else if (r >= 1.0) phi = 0.0;
  else phi = acos(r)/3.0;
  return q + 2.0*p*cos(phi);
}

/* ---------------------------------------------------------------------- */

void CollideFP::grow_fp_percell(int n)
{
  if (n <= maxcell) return;
  int old = maxcell;
  while (maxcell < n) maxcell += DELTA;
  memory->grow(coef,maxcell,NCOEF,"collide:coef");
  if (nmix > 1) memory->grow(mcoef,maxcell,mncoef,"collide:mcoef");
  memory->grow(coefvalid,maxcell,"collide:coefvalid");
  memory->grow(skipflag,maxcell,"collide:skipflag");
  memory->grow(listend,maxcell,"collide:listend");
  memory->grow(fpmode,maxcell,"collide:fpmode");
  memory->grow(dt_tauc,maxcell,"collide:dt_tauc");
  memory->grow(dx_lambda,maxcell,"collide:dx_lambda");
  if (interp == POLY) {
    memory->grow(sten,maxcell,maxsten,"collide:sten");
    memory->grow(stenwin,maxcell,3,"collide:stenwin");
    memory->grow(stenord,maxcell,3,"collide:stenord");
    memory->grow(stenfull,maxcell,"collide:stenfull");
    if (domain->axisymmetric) memory->grow(pwr,maxcell,25,"collide:pwr");
  }
  if (interp == RANDOM)
    memory->grow(nbr,maxcell,NNBR,"collide:nbr");
  if (nchan) {
    memory->grow(chemw,maxcell,nchan*CH_N,"collide:chemw");
    chem_reset(old);
  }
  for (int i = old; i < maxcell; i++) {
    fpmode[i] = -1;
    dt_tauc[i] = dx_lambda[i] = 0.0;
  }
}

/* ---------------------------------------------------------------------- */

void CollideFP::grow_fp_perparticle(int n)
{
  if (n <= npmax_fp) return;
  while (npmax_fp < n) npmax_fp += DELTAPART;
  memory->destroy(erot_old);
  memory->destroy(evib_old);
  memory->destroy(lev_old);
  memory->destroy(lev_new);
  memory->destroy(pblock);
  memory->destroy(fplist);
  memory->destroy(celllist);
  memory->create(erot_old,npmax_fp,"collide:erot_old");
  memory->create(evib_old,npmax_fp,"collide:evib_old");
  memory->create(lev_old,npmax_fp,"collide:lev_old");
  memory->create(lev_new,npmax_fp,"collide:lev_new");
  memory->create(fplist,npmax_fp,"collide:fplist");
  memory->create(celllist,npmax_fp+NAHEAD,"collide:celllist");

  // arrays of the update, in one block

  memory->create(pblock,NPARRAY*npmax_fp,"collide:pblock");
  double *next = pblock;
  for (int d = 0; d < 3; d++, next += npmax_fp) pv[d] = next;
  for (int d = 0; d < 3; d++, next += npmax_fp) pw[d] = next;
  erot_new = next; next += npmax_fp;
  gran = next; next += npmax_fp;
  for (int d = 0; d < 3; d++, next += npmax_fp) pd[d] = next;
  for (int m = 0; m < 5; m++, next += npmax_fp) pint[m] = next;
}
