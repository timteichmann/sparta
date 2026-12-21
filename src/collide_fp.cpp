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
------------------------------------------------------------------------- */

#include "math.h"
#include "string.h"
#include "stdlib.h"
#include "collide_fp.h"
#include "grid.h"
#include "domain.h"
#include "update.h"
#include "particle.h"
#include "mixture.h"
#include "comm.h"
#include "irregular.h"
#include "random_knuth.h"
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

// layout of the per-cell coefficient vector
// entries 0 to NGHOST-1 are communicated to ghost cells

enum{C_VX,C_VY,C_VZ,      // mean velocity
     C_A,                 // decay factor of thermal velocity per step
     C_B,                 // sqrt(1 - C_A^2)
     C_L00,C_L10,C_L11,C_L20,C_L21,C_L22,  // Cholesky factor of Lambda
     C_KTROT,             // k T_rot^rel (energy)
     C_QVIB,              // exp(-theta_vib / T_vib^rel)
     C_TAU,               // model relaxation time tau
     NGHOST,
     C_EROT=NGHOST,       // expected mean rotational energy after step
     C_EVIB,              // expected mean vibrational energy after step
     NCOEF};

// indices of cell moments

enum{M_N,M_VX,M_VY,M_VZ,M_PXX,M_PYY,M_PZZ,M_PXY,M_PXZ,M_PYZ,
     M_EROT,M_LEV,M_NDENS,NMOM};

#define DELTA 1024
#define SMALL 1.0e-12
#define BIG 1.0e20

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
  scheme_set = 0;
  model = FPM;
  model_set = 0;
  hybrid = 0;
  ktau = klambda = 0.0;
  nmin = 3;
  interp = 0;

  int iarg = vss_nargs(narg,arg);
  while (iarg < narg) {
    if (strcmp(arg[iarg],"scheme") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide command");
      if (strcmp(arg[iarg+1],"first") == 0) scheme = FIRST;
      else if (strcmp(arg[iarg+1],"usp") == 0) scheme = USP;
      else error->all(FLERR,"Illegal collide command");
      scheme_set = 1;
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
        ktau = atof(arg[iarg+1]);
        klambda = atof(arg[iarg+2]);
        if (ktau <= 0.0 || klambda <= 0.0)
          error->all(FLERR,"Illegal collide command");
        iarg += 3;
      }
    } else if (strcmp(arg[iarg],"nmin") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide command");
      nmin = atoi(arg[iarg+1]);
      if (nmin < 2) error->all(FLERR,"Illegal collide command");
      iarg += 2;
    } else if (strcmp(arg[iarg],"interp") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide command");
      if (strcmp(arg[iarg+1],"no") == 0) interp = 0;
      else if (strcmp(arg[iarg+1],"random") == 0) interp = 1;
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
  fplist = NULL;

  ncollstep = 0;

  nmix = 0;
  msp = NULL;
  nupair = NULL;
  fric = texch = tdmat = smat = hmat = wmat = NULL;
  fricmat = fricwork = fricrhs = fricsol = NULL;

  irregular = NULL;
  maxsend = maxrecv = 0;
  proclist = NULL;
  sbuf = rbuf = NULL;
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
  memory->destroy(fplist);
  memory->destroy(proclist);
  memory->destroy(sbuf);
  memory->destroy(rbuf);
  delete [] msp;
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
  delete irregular;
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
  // the mixture models use the first-order time integration of
  //   Kim and Jun (2025a) Sec. V.A by default

  if (!model_set) model = (mixture->nspecies > 1) ? ESFPM : FPM;
  int mixmodel = (model == ESFPM || model == ESFPMPLUS);
  if (mixture->nspecies > 1 && !mixmodel)
    error->all(FLERR,"Collide fp single-species model used with "
               "several species");
  if (mixture->nspecies == 1 && mixmodel)
    error->all(FLERR,"Collide fp mixture model used with a single species");

  // default scheme: usp for a single species, first for a mixture

  if (!scheme_set) scheme = (mixture->nspecies > 1) ? FIRST : USP;

  if (mixture->nspecies != nmix) {
    delete [] msp;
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
    nmix = mixture->nspecies;
    msp = new MixSpecies[nmix];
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
    memory->destroy(mcoef);
    mghost = MH_N + MS_N*nmix;
    mncoef = mghost + 2*nmix;
    if (nmix > 1) memory->create(mcoef,maxcell,mncoef,"collide:mcoef");
  }

  if (interp && !irregular) irregular = new Irregular(sparta);
}

/* ----------------------------------------------------------------------
   one step of collisions in all owned cells
   FP update in cells assigned to FP, then DSMC binary collisions
     in the other cells via the parent classes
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
      int isp;
      if (!cell_moments(icell,np,mom,isp)) continue;
      cell_coeffs(isp,mom,coef[icell]);
      criteria[0] = coef[icell][NCOEF];
      criteria[1] = coef[icell][NCOEF+1];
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

    // without random interpolation the mixture model shares no
    //   coefficients between cells, so its cells are updated here with
    //   the moments just computed; with it, the coefficients of every
    //   cell with at least nmin particles are stored first, as for a
    //   single species

    if (nmix > 1) {
      if (interp) mix_coeffs(icell);
      else if (fpmode[icell] == 1) mix_update(icell,np);
    }
  }

  nmodecell = nlocal;

  // random interpolation finds cells by their IDs in the grid hash

  if (interp) {
    if (!grid->hashfilled) grid->rehash();
    ghost_exchange();
  }

  // FP update

  if (nmix == 1) {
    for (int icell = 0; icell < nlocal; icell++) {
      if (fpmode[icell] != 1) continue;
      fp_update_cell(icell,cinfo[icell].count);
    }
  } else if (interp) {
    for (int icell = 0; icell < nlocal; icell++) {
      if (fpmode[icell] != 1) continue;
      int np = cinfo[icell].count;
      mix_sort(icell,np);
      mix_restore(icell);
      mix_step(icell,np);
    }
  }
  ncollstep++;

  // DSMC in all other cells, cellskip = 1 for FP cells

  for (int icell = 0; icell < nlocal; icell++)
    skipflag[icell] = (fpmode[icell] == 1);
  cellskip = skipflag;
  Collide::collisions();
  cellskip = NULL;
}

/* ----------------------------------------------------------------------
   moments of the particles in cell Icell, see Kim and Jun (2024a) Eqs. (2)-(4)
   C_i = c_i - v_i thermal velocity, Pi_ij = <C_i C_j> per unit mass
   M_EROT = mean rotational energy, M_LEV = mean vibrational level
   return 0 if the cell cannot be treated
------------------------------------------------------------------------- */

int CollideFP::cell_moments(int icell, int np, double *mom, int &isp)
{
  Particle::OnePart *particles = particle->particles;
  Particle::Species *species = particle->species;
  int *next = particle->next;
  double boltz = update->boltz;

  for (int m = 0; m < NMOM; m++) mom[m] = 0.0;

  int ip = grid->cinfo[icell].first;
  isp = particles[ip].ispecies;
  double kthetav = 0.0;
  if (species[isp].vibdof) kthetav = boltz * species[isp].vibtemp[0];

  double sv[3] = {0.0,0.0,0.0}, svv[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
  double serot = 0.0, slev = 0.0;
  int n = 0;

  while (ip >= 0) {
    Particle::OnePart *p = &particles[ip];
    if (p->ispecies != isp) return 0;
    double *v = p->v;
    sv[0] += v[0]; sv[1] += v[1]; sv[2] += v[2];
    svv[0] += v[0]*v[0]; svv[1] += v[1]*v[1]; svv[2] += v[2]*v[2];
    svv[3] += v[0]*v[1]; svv[4] += v[0]*v[2]; svv[5] += v[1]*v[2];
    serot += p->erot;
    if (kthetav > 0.0) slev += floor(p->evib/kthetav + 0.5);
    n++;
    ip = next[ip];
  }

  double invn = 1.0/n;
  mom[M_N] = n;
  mom[M_VX] = sv[0]*invn;
  mom[M_VY] = sv[1]*invn;
  mom[M_VZ] = sv[2]*invn;
  mom[M_PXX] = svv[0]*invn - mom[M_VX]*mom[M_VX];
  mom[M_PYY] = svv[1]*invn - mom[M_VY]*mom[M_VY];
  mom[M_PZZ] = svv[2]*invn - mom[M_VZ]*mom[M_VZ];
  mom[M_PXY] = svv[3]*invn - mom[M_VX]*mom[M_VY];
  mom[M_PXZ] = svv[4]*invn - mom[M_VX]*mom[M_VZ];
  mom[M_PYZ] = svv[5]*invn - mom[M_VY]*mom[M_VZ];
  mom[M_EROT] = serot*invn;
  mom[M_LEV] = slev*invn;

  double volume = grid->cinfo[icell].volume / grid->cinfo[icell].weight;
  if (volume == 0.0) error->one(FLERR,"Collision cell volume is zero");
  mom[M_NDENS] = n * update->fnum / volume;

  return 1;
}

/* ----------------------------------------------------------------------
   FP coefficients of a cell from its moments, for species Isp
   cell_props() gives the gas properties of the cell, the model
     function turns them into the coefficients
   c[0:NCOEF-1] = coefficients, see enum above
   c[NCOEF] = 1/tau_c, c[NCOEF+1] = 1/lambda for the switching criterion
------------------------------------------------------------------------- */

void CollideFP::cell_coeffs(int isp, double *mom, double *c)
{
  CellProps cp;
  cell_props(isp,mom,cp);

  // switching criterion values, Kim and Jun (2024b) Eqs. (27)-(28)

  c[NCOEF] = 1.0/cp.tauc;
  c[NCOEF+1] = 1.0/(cp.tauc*sqrt(8.0*update->boltz*cp.tsafe/(MY_PI*cp.mass)));

  switch (model) {
  case FPM:
    coeffs_fpm(cp,mom,c);
    break;
  }
}

/* ----------------------------------------------------------------------
   model-independent properties of a cell from its moments, for
     species Isp: temperatures, energies, VSS viscosity and collision
     time, Eucken Prandtl number, internal relaxation times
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

  double rt = (mom[M_PXX] + mom[M_PYY] + mom[M_PZZ]) / 3.0;
  double ttr = rt * mass / boltz;
  double trot = xirot ? 2.0*mom[M_EROT] / (xirot*boltz) : 0.0;
  double tvib = vibflag ? tvib_from_level(mom[M_LEV],thetav) : 0.0;

  double etr = 1.5*boltz*ttr;
  double erot = mom[M_EROT];
  double erot_eq = 0.5*xirot*boltz*ttr;
  double evib = vibflag ? mom[M_LEV]*boltz*thetav : 0.0;
  double evib_eq = vibflag ? evib_level(ttr,thetav)*boltz*thetav : 0.0;

  // VSS viscosity and mean collision time, Kim and Jun (2024a) Eqs. (98)-(100)

  Params &pp = params[isp][isp];
  double muref = 5.0*(pp.alpha+1.0)*(pp.alpha+2.0) *
    sqrt(mass*boltz*pp.tref/MY_PI) /
    (4.0*pp.alpha*(5.0-2.0*pp.omega)*(7.0-2.0*pp.omega)*pp.diam*pp.diam);
  double tsafe = MAX(ttr,SMALL);
  double mu = muref * pow(tsafe/pp.tref,pp.omega);
  double press = mom[M_NDENS]*boltz*tsafe;
  double mu_p = mu/press;
  double tauc = pp.alpha*(5.0-2.0*pp.omega)*(7.0-2.0*pp.omega) /
    (5.0*(pp.alpha+1.0)*(pp.alpha+2.0)) * mu_p;

  // Prandtl number from the Eucken formula, Kim and Jun (2024a) Eq. (101),
  //   with xi_vib of Kim and Jun (2024a) Eq. (7) at T_tr

  double xivib = 0.0;
  if (vibflag) {
    double x = thetav/tsafe;
    xivib = (x < 700.0) ? 2.0*x/expm1(x) : 0.0;
  }
  double prandtl = 2.0*(5.0+xirot+xivib) / (15.0+2.0*(xirot+xivib));

  // relaxation times tau_rot = Z_rot tau_c, tau_vib = Z_vib tau_c,
  //   Kim and Jun (2024a) Eqs. (13)-(15), Z = 1/rotrel, 1/vibrel of the
  //   species file

  double taurot = 0.0, tauvib = 0.0;
  if (xirot) taurot = tauc / species[isp].rotrel;
  if (vibflag) tauvib = tauc / species[isp].vibrel[0];

  // largest eigenvalue of Pi_ij, for the positivity of D_ij

  double pi6[6] = {mom[M_PXX],mom[M_PYY],mom[M_PZZ],
                   mom[M_PXY],mom[M_PXZ],mom[M_PYZ]};
  double lmax = eigmax3(pi6);

  cp.mass = mass;
  cp.xirot = xirot;
  cp.vibflag = vibflag;
  cp.thetav = thetav;
  cp.rt = rt;
  cp.ttr = ttr;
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
  cp.lmax = lmax;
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
  double rt = cp.rt, ttr = cp.ttr, trot = cp.trot, tvib = cp.tvib;
  double tsafe = cp.tsafe;
  double etr = cp.etr, erot = cp.erot, erot_eq = cp.erot_eq;
  double evib = cp.evib, evib_eq = cp.evib_eq;
  double mu_p = cp.mu_p, prandtl = cp.prandtl;
  double taurot = cp.taurot, tauvib = cp.tauvib;
  double *pi6 = cp.pi;
  double lmax = cp.lmax;

  // energy changes of the modes over the step (per particle)
  // and the decay factor a of the thermal velocity

  double a,b2,nu,tau;
  double derot = 0.0, devib = 0.0;

  if (scheme == FIRST) {

    // first-order scheme, Kim and Jun (2024a) Sec. 4
    // nu from Eucken Pr, raised for the positivity of D_ij,
    //   iteration of Kim and Jun (2024a) Eq. (118) since tau, nu, T_tr^rel
    //   depend on each other

    double nu0 = 1.0 - 1.5/prandtl;
    double fr = 0.0, fv = 0.0;
    for (int iter = 0; iter < 10; iter++) {
      tau = 2.0*mu_p*(1.0-nu0);
      fr = xirot ? tau/(2.0*taurot) : 0.0;
      fv = vibflag ? tau/(2.0*tauvib) : 0.0;

      // relaxation energies, Kim and Jun (2024a) Eqs. (22)-(24)
      // a negative relaxation energy drops the exchange term of that
      //   mode, Kim and Jun (2025a) Sec. V.E

      if (erot + fr*(erot_eq-erot) < 0.0) fr = 0.0;
      if (evib + fv*(evib_eq-evib) < 0.0) fv = 0.0;
      double etr_rel = etr + fr*(erot-erot_eq) + fv*(evib-evib_eq);
      if (etr_rel <= 0.0) {
        fr = fv = 0.0;
        etr_rel = etr;
      }

      double rt_rel = etr_rel / (1.5*mass);
      if (lmax - rt <= SMALL*rt) break;
      double nub = -rt_rel/(lmax-rt);
      if (nub > nu0 + SMALL) nu0 = nub;
      else break;
    }
    nu = nu0;
    tau = 2.0*mu_p*(1.0-nu);
    fr = xirot ? tau/(2.0*taurot) : 0.0;
    fv = vibflag ? tau/(2.0*tauvib) : 0.0;
    if (erot + fr*(erot_eq-erot) < 0.0) fr = 0.0;
    if (evib + fv*(evib_eq-evib) < 0.0) fv = 0.0;
    if (etr + fr*(erot-erot_eq) + fv*(evib-evib_eq) <= 0.0) fr = fv = 0.0;

    // exact OU decay over dt, Kim and Jun (2024a) Eq. (106)
    // expected energies after the step, Kim and Jun (2024a) Eqs. (109)-(111)

    a = exp(-dt/tau);
    b2 = -expm1(-2.0*dt/tau);
    derot = fr*b2*(erot_eq-erot);
    devib = fv*b2*(evib_eq-evib);

  } else {

    // USP scheme, Kim and Jun (2025b) Sec. 3.1
    // alpha and nu, Kim and Jun (2025b) Eqs. (15)-(16)

    double r0 = 2.0*mu_p;
    double alpha = cbrt((r0-prandtl*dt)/(r0+prandtl*dt));
    double rr = (r0-dt)/(r0+dt);
    a = alpha;
    b2 = 1.0 - alpha*alpha;
    if (b2 > SMALL) nu = (rr - alpha*alpha)/b2;
    else nu = 1.0 - 1.5/prandtl;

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

    double cvtr = 1.5*boltz;
    double cvrot = 0.5*xirot*boltz;
    double cvvib = 0.0;
    double wr = xirot ? MIN(dt/(dt+2.0*taurot),0.5) : 0.0;
    double wv = vibflag ? MIN(dt/(dt+2.0*tauvib),0.5) : 0.0;
    if (vibflag) {
      double evt = evib - wv/(1.0-wv)*(evib_eq - evib);
      evt = MAX(evt,0.0);
      double tvt = tvib_from_level(evt/(boltz*thetav),thetav);
      if (fabs(ttr - tvt) > SMALL*tsafe)
        cvvib = (evib_eq - evt) / (ttr - tvt);
      else cvvib = cv_vib(tsafe,thetav);
      if (cvvib < 0.0) cvvib = cv_vib(tsafe,thetav);
    }
    double ssum = cvtr + wr*cvrot + wv*cvvib;
    double gtr_rot = 2.0*wr*cvtr*cvrot/ssum;
    double gtr_vib = 2.0*wv*cvtr*cvvib/ssum;
    double grot_vib = 2.0*wr*wv*cvrot*cvvib/ssum;

    // expected energy changes over the step, Kim and Jun (2025b)
    //   Eqs. (38)-(40)

    derot = gtr_rot*(ttr-trot) - grot_vib*(trot-tvib);
    devib = gtr_vib*(ttr-tvib) + grot_vib*(trot-tvib);

    // positivity of nu, Kim and Jun (2025b) Eqs. (27)-(31)
    // a clipped nu changes alpha, which changes T^rel, so iterate

    for (int iter = 0; iter < 10; iter++) {
      double derot_i = derot, devib_i = devib;
      if (b2 > SMALL) {
        if (erot + derot_i/b2 < 0.0) derot_i = -b2*erot;
        if (evib + devib_i/b2 < 0.0) devib_i = -b2*evib;
        if (etr - (derot_i+devib_i)/b2 <= 0.0) derot_i = devib_i = 0.0;
      }
      double rt_rel = rt;
      if (b2 > SMALL) rt_rel = (etr - (derot_i+devib_i)/b2) / (1.5*mass);
      if (lmax - rt <= SMALL*rt) break;
      double nub = -rt_rel/(lmax-rt);
      if (nu >= nub - SMALL) break;
      nu = nub;
      double alpha2 = (nu - rr)/(nu - 1.0);
      alpha2 = MAX(alpha2,0.0);
      alpha2 = MIN(alpha2,1.0-SMALL);
      double a1 = sqrt(alpha2), a2 = -a1;
      double pr1 = r0*(1.0-a1*a1*a1) / (dt*(1.0+a1*a1*a1));
      double pr2 = r0*(1.0-a2*a2*a2) / (dt*(1.0+a2*a2*a2));
      a = (fabs(pr1-prandtl) <= fabs(pr2-prandtl)) ? a1 : a2;
      b2 = 1.0 - alpha2;
    }

    tau = r0*(1.0-nu);
  }

  // relaxation energies e(T^rel) = e + de/b2 must not be negative,
  //   Kim and Jun (2025a) Sec. V.E; instead of the removal of the exchange
  //   proposed there, a negative internal one limits that exchange to
  //   -b2 e, for which e(T^rel) = 0, since the removal would stop a hot
  //   mode from relaxing while its step exceeds b2 e (the first-order
  //   scheme already removes it there); a negative translational one
  //   drops both exchanges
  // so no more than about b2 of a mode's energy is exchanged per step;
  //   for dt >> tau_c the USP alpha tends to -1 and b2 to 0, and the
  //   relaxation is slower than the Landau-Teller rate

  if (b2 > SMALL) {
    if (erot + derot/b2 < 0.0) derot = -b2*erot;
    if (evib + devib/b2 < 0.0) devib = -b2*evib;
    if (etr - (derot+devib)/b2 <= 0.0) derot = devib = 0.0;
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
  // if Lambda is not positive definite (nu at its bound),
  //   fall back to the isotropic nu = 0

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
  }

  c[C_VX] = mom[M_VX];
  c[C_VY] = mom[M_VY];
  c[C_VZ] = mom[M_VZ];
  c[C_A] = a;
  c[C_B] = sqrt(MAX(b2,0.0));
  c[C_KTROT] = xirot ? 2.0*erot_rel/xirot : 0.0;
  c[C_QVIB] = 0.0;
  if (vibflag && evib_rel > 0.0) {
    double lev = evib_rel/(boltz*thetav);
    c[C_QVIB] = lev/(1.0+lev);
  }
  c[C_TAU] = tau;
  c[C_EROT] = erot + derot;
  c[C_EVIB] = evib + devib;
}

/* ----------------------------------------------------------------------
   FP update of all particles in cell Icell, then the conservative
   correction of Kim and Jun (2024a) Sec. 4.4 with this cell's own moments
------------------------------------------------------------------------- */

void CollideFP::fp_update_cell(int icell, int np)
{
  Particle::OnePart *particles = particle->particles;
  Particle::Species *species = particle->species;
  int *next = particle->next;
  double boltz = update->boltz;
  double dt = update->dt;

  // fplist, not plist of Collide, whose length npmax also sizes the
  //   subcell vectors

  grow_fp_perparticle(np);

  int n = 0;
  int ip = grid->cinfo[icell].first;
  while (ip >= 0) {
    fplist[n++] = ip;
    ip = next[ip];
  }

  int isp = particles[fplist[0]].ispecies;
  double mass = species[isp].mass;
  int xirot = (rotstyle == NONE) ? 0 : species[isp].rotdof;
  int vibflag = (vibstyle == DISCRETE && species[isp].vibdof == 2);
  double kthetav = vibflag ? boltz*species[isp].vibtemp[0] : 0.0;
  int **vibmode = NULL;
  if (vibflag && index_vibmode >= 0)
    vibmode = particle->eiarray[particle->ewhich[index_vibmode]];

  // pre-step cell state for the conservative correction

  double vold[3] = {0.0,0.0,0.0};
  double etrold = 0.0, erotold = 0.0, evibold = 0.0;
  for (int i = 0; i < np; i++) {
    double *v = particles[fplist[i]].v;
    vold[0] += v[0]; vold[1] += v[1]; vold[2] += v[2];
  }
  vold[0] /= np; vold[1] /= np; vold[2] /= np;
  for (int i = 0; i < np; i++) {
    Particle::OnePart *p = &particles[fplist[i]];
    double dx = p->v[0]-vold[0], dy = p->v[1]-vold[1], dz = p->v[2]-vold[2];
    etrold += dx*dx + dy*dy + dz*dz;
    erot_old[i] = p->erot;
    evib_old[i] = p->evib;
    lev_old[i] = vibflag ? static_cast<int> (floor(p->evib/kthetav + 0.5)) : 0;
    erotold += p->erot;
    evibold += p->evib;
  }
  etrold *= 0.5*mass;

  // stochastic update of each particle
  // with random interpolation, coefficients of the cell containing
  //   the pseudo-moved position, Kim and Jun (2024b) Eqs. (20)-(21)

  for (int i = 0; i < np; i++) {
    Particle::OnePart *p = &particles[fplist[i]];
    int jcell = icell;
    if (interp) {
      jcell = target_cell(icell,p->x);
      if (jcell < 0 || !coefvalid[jcell]) jcell = icell;
    }
    double *c = coef[jcell];
    double a = c[C_A];
    double b = c[C_B];

    // velocity, Kim and Jun (2024a) Eq. (106) or Kim and Jun (2025b) Eq. (14)

    double g0 = random->gaussian();
    double g1 = random->gaussian();
    double g2 = random->gaussian();
    double *v = p->v;
    v[0] = c[C_VX] + a*(v[0]-c[C_VX]) + b*(c[C_L00]*g0);
    v[1] = c[C_VY] + a*(v[1]-c[C_VY]) + b*(c[C_L10]*g0 + c[C_L11]*g1);
    v[2] = c[C_VZ] + a*(v[2]-c[C_VZ]) +
      b*(c[C_L20]*g0 + c[C_L21]*g1 + c[C_L22]*g2);

    // rotational energy, Milstein scheme of Kim and Jun (2024a) Eq. (107) /
    //   Kim and Jun (2025b) Eq. (22)

    if (xirot) {
      double ktr = MAX(c[C_KTROT],0.0);
      double g = random->gaussian();
      double s = sqrt(MAX(p->erot,0.0))*a + sqrt(0.5*ktr)*b*g;
      p->erot = 0.5*(xirot-1)*ktr*b*b + s*s;
    }

    // vibrational level

    if (vibflag) {
      int lev = lev_old[i];
      double q = c[C_QVIB];

      if (scheme == FIRST) {

        // Gillespie direct method with the rates of Kim and Jun (2024a)
        //   Eqs. (19)-(21), Kim and Jun (2024a) Eq. (108)

        lev = vib_ssa(lev,q,c[C_TAU],dt);

      } else {

        // tau-leaping of Kim and Jun (2025b) Eq. (25) with the relaxed
        //   fraction b^2 = 1 - alpha^2 of the step

        lev = vib_tauleap(lev,q,b*b,c[C_TAU]);
      }

      p->evib = lev*kthetav;
      if (vibmode) vibmode[fplist[i]][0] = lev;
    }
  }

  // conservative correction, Kim and Jun (2024a) Sec. 4.4, with this cell's
  //   expected energies

  double *c = coef[icell];

  // rotation: scale to the expected energy, Kim and Jun (2024a) Eq. (112)

  double erotnew = 0.0;
  if (xirot) {
    double esum = 0.0;
    for (int i = 0; i < np; i++) esum += particles[fplist[i]].erot;
    double target = np*c[C_EROT];
    if (esum > 0.0) {
      double chi = target/esum;
      for (int i = 0; i < np; i++) particles[fplist[i]].erot *= chi;
      erotnew = target;
    } else erotnew = esum;
  } else {
    for (int i = 0; i < np; i++) erotnew += particles[fplist[i]].erot;
  }

  // vibration: add or remove quanta at random particles until the
  //   total level equals the expected one, Kim and Jun (2024a)
  //   Eqs. (113)-(115)

  double evibnew = 0.0;
  if (vibflag) {
    int itotal = 0;
    for (int i = 0; i < np; i++)
      itotal += static_cast<int>
        (floor(particles[fplist[i]].evib/kthetav + 0.5));
    int itarget = static_cast<int>
      (np*c[C_EVIB]/kthetav + random->uniform());
    int idelta = itarget - itotal;
    while (idelta != 0) {
      if (idelta < 0 && itotal == 0) break;
      int i = static_cast<int> (np*random->uniform());
      if (i >= np) i = np-1;
      Particle::OnePart *p = &particles[fplist[i]];
      int lev = static_cast<int> (floor(p->evib/kthetav + 0.5));
      if (idelta > 0) {
        lev++;
        idelta--;
        itotal++;
      } else {
        if (lev == 0) continue;
        lev--;
        idelta++;
        itotal--;
      }
      p->evib = lev*kthetav;
      if (vibmode) vibmode[fplist[i]][0] = lev;
    }
    evibnew = itotal*kthetav;
  } else {
    for (int i = 0; i < np; i++) evibnew += particles[fplist[i]].evib;
  }

  // velocity: restore the old mean velocity and scale the thermal
  //   velocities so that the total energy is conserved, Kim and Jun (2024a)
  //   Eq. (116)
  // if the internal modes took more energy than the translational mode
  //   holds, or there is no thermal motion to take their change, undo
  //   their change in this cell

  double vnew[3] = {0.0,0.0,0.0};
  for (int i = 0; i < np; i++) {
    double *v = particles[fplist[i]].v;
    vnew[0] += v[0]; vnew[1] += v[1]; vnew[2] += v[2];
  }
  vnew[0] /= np; vnew[1] /= np; vnew[2] /= np;
  double etrstar = 0.0;
  for (int i = 0; i < np; i++) {
    double *v = particles[fplist[i]].v;
    double dx = v[0]-vnew[0], dy = v[1]-vnew[1], dz = v[2]-vnew[2];
    etrstar += dx*dx + dy*dy + dz*dz;
  }
  etrstar *= 0.5*mass;

  double etrtarget = etrold + erotold + evibold - erotnew - evibnew;
  if (etrtarget < 0.0 || etrstar <= 0.0) {
    for (int i = 0; i < np; i++) {
      Particle::OnePart *p = &particles[fplist[i]];
      p->erot = erot_old[i];
      p->evib = evib_old[i];
      if (vibmode) vibmode[fplist[i]][0] = lev_old[i];
    }
    etrtarget = etrold;
  }

  double chi = (etrstar > 0.0) ? sqrt(etrtarget/etrstar) : 0.0;
  for (int i = 0; i < np; i++) {
    double *v = particles[fplist[i]].v;
    v[0] = vold[0] + chi*(v[0]-vnew[0]);
    v[1] = vold[1] + chi*(v[1]-vnew[1]);
    v[2] = vold[2] + chi*(v[2]-vnew[2]);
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
  int inside = 1;
  for (int d = 0; d < 3; d++) {
    if (d == 2 && dimension == 2) {
      xs[d] = x[d];
      continue;
    }
    xs[d] = x[d] + (hi[d]-lo[d])*(random->uniform()-0.5);
    if (xs[d] < lo[d] || xs[d] >= hi[d]) inside = 0;
  }
  if (inside) return icell;

  for (int d = 0; d < dimension; d++) {
    if (xs[d] < domain->boxlo[d]) {
      if (domain->bflag[2*d] != PERIODIC) xs[d] = x[d];
      else xs[d] += domain->prd[d];
    } else if (xs[d] >= domain->boxhi[d]) {
      if (domain->bflag[2*d+1] != PERIODIC) xs[d] = x[d];
      else xs[d] -= domain->prd[d];
    }
  }

  int jcell = grid->id_find_child(0,0,domain->boxlo,domain->boxhi,xs);
  if (jcell < 0) return icell;
  if (cells[jcell].nsplit != 1 || cells[jcell].nsurf > 0) return icell;
  return jcell;
}

/* ----------------------------------------------------------------------
   copy the coefficients of owned cells to the ghost cells of other procs
     that touch this proc's owned cells, for random interpolation
   the first NGHOST entries of coef, or the first mghost of mcoef for
     the mixture model
   each proc requests its ghost cells from their owners, which reply
------------------------------------------------------------------------- */

void CollideFP::ghost_exchange()
{
  Grid::ChildCell *cells = grid->cells;
  int nlocal = grid->nlocal;
  int nghost = grid->nghost;
  int dimension = domain->dimension;

  // bounding box of owned cells

  double bblo[3],bbhi[3];
  bblo[0] = bblo[1] = bblo[2] = BIG;
  bbhi[0] = bbhi[1] = bbhi[2] = -BIG;
  for (int icell = 0; icell < nlocal; icell++)
    for (int d = 0; d < 3; d++) {
      bblo[d] = MIN(bblo[d],cells[icell].lo[d]);
      bbhi[d] = MAX(bbhi[d],cells[icell].hi[d]);
    }

  // requests for unsplit ghost cells that touch the bounding box,
  //   also across periodic boundaries
  // a ghost cell that only touches the owned cells has nsurf = -1, its
  //   surfaces are not known here, so the owner checks for surfaces

  struct Request {int ighost,ilocal;};

  double **gc = (nmix > 1) ? mcoef : coef;
  int ng = (nmix > 1) ? mghost : NGHOST;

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
            double eps = SMALL*domain->prd[d];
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
  int nreplybytes = sizeof(double)*(ng+2);
  int need = MAX(nrecv*(int)sizeof(Request),nrecv*nreplybytes);
  if (need > maxrecv) {
    maxrecv = need;
    memory->destroy(rbuf);
    memory->create(rbuf,maxrecv,"collide:rbuf");
  }
  irregular->exchange_uniform(sbuf,sizeof(Request),rbuf);

  // reply to requests with coefficients, back to the requesting procs
  // reply = ighost, valid flag, ng coefficients, as doubles

  int *rproc;
  memory->create(rproc,MAX(nrecv,1),"collide:rproc");
  irregular->reverse(nrecv,rproc);

  Request *rreq = (Request *) rbuf;
  double *reply;
  memory->create(reply,MAX(nrecv,1)*(ng+2),"collide:reply");
  for (int i = 0; i < nrecv; i++) {
    int il = rreq[i].ilocal;
    double *r = &reply[i*(ng+2)];
    r[0] = rreq[i].ighost;
    if (il < 0 || il >= nlocal) {
      for (int m = 1; m < ng+2; m++) r[m] = 0.0;
      continue;
    }
    r[1] = coefvalid[il];
    if (cells[il].nsurf != 0 || cells[il].nsplit != 1) r[1] = 0.0;
    for (int m = 0; m < ng; m++) r[2+m] = (r[1] != 0.0) ? gc[il][m] : 0.0;
  }

  int nback = irregular->create_data_uniform(nrecv,rproc,comm->commsortflag);
  if (nback*nreplybytes > maxrecv) {
    maxrecv = nback*nreplybytes;
    memory->destroy(rbuf);
    memory->create(rbuf,maxrecv,"collide:rbuf");
  }
  irregular->exchange_uniform((char *) reply,nreplybytes,rbuf);

  double *back = (double *) rbuf;
  for (int i = 0; i < nback; i++) {
    double *r = &back[i*(ng+2)];
    int g = static_cast<int> (r[0]);
    coefvalid[g] = static_cast<int> (r[1]);
    for (int m = 0; m < ng; m++) gc[g][m] = r[2+m];
  }

  memory->destroy(rproc);
  memory->destroy(reply);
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
   vibrational level after time T of the harmonic-oscillator master
     equation of Kim and Jun (2024a) Eqs. (19)-(21), from level Lev, with
     q = exp(-theta_v/T^rel) and relaxation time Tau,
     by the Gillespie direct method, Kim and Jun (2024a) Eq. (108)
   transitions n -> n+1 at rate (n+1) w q, n -> n-1 at rate n w,
     w = 2 / (tau (1-q)), so the mean level relaxes as exp(-2t/tau)
   the number of transitions grows with t/tau; once exp(-2t/tau) < SMALL,
     the level is sampled from its equilibrium distribution
     P(n) = (1-q) q^n instead, as for a fully relaxed step of the
     scheme of Kim and Jun (2025b)
------------------------------------------------------------------------- */

int CollideFP::vib_ssa(int lev, double q, double tau, double t)
{
  if (2.0*t > -log(SMALL)*tau)
    return (q > 0.0) ? sample_negbinomial(1,1.0-q) : 0;

  double w10 = 2.0/(tau*(1.0-q));
  double time = 0.0;
  while (1) {
    double rup = (lev+1)*w10*q;
    double rdn = lev*w10;
    double rtot = rup + rdn;
    if (rtot <= 0.0) break;
    time -= log(random->uniform())/rtot;
    if (time > t) break;
    if (random->uniform()*rtot < rup) lev++;
    else lev--;
  }
  return lev;
}

/* ----------------------------------------------------------------------
   new vibrational level from level LEV with equilibrium ratio Q over a
     step that relaxes the mean by the fraction B2, TAU the relaxation
     time of the master equation
   tau-leaping of Kim and Jun (2025b) Eq. (25): negative binomial
     excitations, binomial de-excitations, both with the fraction B2
   its de-excitation probability B2/(1-Q) exceeds 1 for large steps,
     which Kim and Jun (2025b) does not cover; there the master equation
     of Kim and Jun (2024a) Eqs. (19)-(21) is solved exactly by Kim and
     Jun (2024a) Eq. (108) over the time t whose mean relaxation
     1 - exp(-2t/TAU) equals B2, and for B2 = 1 the level is sampled
     from its equilibrium distribution P(n) = (1-Q) Q^n
------------------------------------------------------------------------- */

int CollideFP::vib_tauleap(int lev, double q, double b2, double tau)
{
  if (b2 < 1.0-q) {
    double pup = 1.0/(1.0 + q/(1.0-q)*b2);
    double pdn = b2/(1.0-q);
    int nup = (q > 0.0) ? sample_negbinomial(lev+1,pup) : 0;
    int ndn = sample_binomial(lev,pdn);
    return lev + nup - ndn;
  }
  if (b2 < 1.0-SMALL) return vib_ssa(lev,q,tau,-0.5*tau*log1p(-b2));
  return (q > 0.0) ? sample_negbinomial(1,1.0-q) : 0;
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
    if (random->uniform() < p) k++;
  return k;
}

/* ----------------------------------------------------------------------
   number of failures before R successes of probability P,
     as a sum of R geometric variates
------------------------------------------------------------------------- */

int CollideFP::sample_negbinomial(int r, double p)
{
  if (p >= 1.0) return 0;
  double lq = log1p(-p);
  int k = 0;
  for (int i = 0; i < r; i++)
    k += static_cast<int> (floor(log(random->uniform())/lq));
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
  l[1] = m[3]/l[0];
  double d = m[1] - l[1]*l[1];
  if (d <= 0.0) return 0;
  l[2] = sqrt(d);
  l[3] = m[4]/l[0];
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
  memory->grow(coef,maxcell,NCOEF+2,"collide:coef");
  if (nmix > 1) memory->grow(mcoef,maxcell,mncoef,"collide:mcoef");
  memory->grow(coefvalid,maxcell,"collide:coefvalid");
  memory->grow(skipflag,maxcell,"collide:skipflag");
  memory->grow(fpmode,maxcell,"collide:fpmode");
  memory->grow(dt_tauc,maxcell,"collide:dt_tauc");
  memory->grow(dx_lambda,maxcell,"collide:dx_lambda");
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
  memory->destroy(fplist);
  memory->create(erot_old,npmax_fp,"collide:erot_old");
  memory->create(evib_old,npmax_fp,"collide:evib_old");
  memory->create(lev_old,npmax_fp,"collide:lev_old");
  memory->create(fplist,npmax_fp,"collide:fplist");
}
