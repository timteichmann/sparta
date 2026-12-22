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
   ESFPM and ESFPM+ mixture models of collide fp, used when the
   collision mixture has several species

   Kim and Jun (2025a), doi:10.1063/5.0258301:
     S. Kim, E. Jun, Phys. Fluids 37, 036111 (2025)
   Kim and Jun (2024a), Kim and Jun (2024b) and Kim and Jun (2025b),
     doi:10.48550/arXiv.2506.23142: see collide_fp.cpp
   Hepp et al. (2020a), doi:10.1063/5.0017289:
     C. Hepp, M. Grabe, K. Hannemann, AIP Advances 10, 085219 (2020),
     and its supplementary material
   Hepp et al. (2020b), doi:10.1063/1.5141909:
     C. Hepp, M. Grabe, K. Hannemann, Phys. Fluids 32, 027103 (2020)
   Koura and Matsumoto (1991), doi:10.1063/1.858184:
     K. Koura, H. Matsumoto, Phys. Fluids A 3, 2459 (1991)
   Gupta (2015): V. K. Gupta, Mathematical modeling of rarefied
     gas-mixtures, PhD thesis, RWTH Aachen University (2015)
   equation numbers without a reference refer to Kim and Jun (2025a)

   notation of Kim and Jun (2025a) Eqs. (1)-(22): v = mass-averaged mixture
     velocity, C^ = c - v, u^ = <C^> diffusion velocity of a species,
     <phi f> = rho * (particle mean of phi) for a species
------------------------------------------------------------------------- */

#include "math.h"
#include "string.h"
#include "collide_fp.h"
#include "grid.h"
#include "domain.h"
#include "update.h"
#include "particle.h"
#include "mixture.h"
#include "random_knuth.h"
#include "math_const.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;
using namespace MathConst;

enum{NONE,DISCRETE,SMOOTH};            // several files
enum{FPM,ESFPM,ESFPMPLUS};             // same as collide_fp.cpp
enum{NOINTERP,RANDOM,POLY};            // same as collide_fp.cpp
enum{FIRST,USP};                       // same as collide_fp.cpp

#define SMALL 1.0e-12
#define BIG 1.0e300
#define PDFRAC (1.0-1.0e-8)  // beta at most this fraction of its bound
#define NBISECT 40   // bisections for beta at its bound
#define NLMIN 10     // fewest particles of a species for ESFPM+ drift
#define NLMAX 0.2    // largest relative velocity change by the drift

// symmetric 3x3 storage: xx,yy,zz,xy,xz,yz

static const int SYM[3][3] = {{0,3,4},{3,1,5},{4,5,2}};

/* ----------------------------------------------------------------------
   particles of cell Icell sorted by mixture species into fplist,
     the species constants and densities in msp[], and vmix
------------------------------------------------------------------------- */

void CollideFP::mix_sort(int icell, int np)
{
  Particle::OnePart *particles = particle->particles;
  Particle::Species *species = particle->species;
  int *next = particle->next;
  int *s2s = mixture->species2species;
  double boltz = update->boltz;

  grow_fp_perparticle(np);

  // particles of the cell sorted by mixture species

  for (int a = 0; a < nmix; a++) msp[a].np = 0;
  for (int ip = grid->cinfo[icell].first; ip >= 0; ip = next[ip])
    msp[s2s[particles[ip].ispecies]].np++;
  int offset = 0;
  for (int a = 0; a < nmix; a++) {
    msp[a].first = offset;
    offset += msp[a].np;
    msp[a].np = 0;
  }
  for (int ip = grid->cinfo[icell].first; ip >= 0; ip = next[ip]) {
    MixSpecies &s = msp[s2s[particles[ip].ispecies]];
    fplist[s.first + s.np++] = ip;
  }

  double volume = grid->cinfo[icell].volume / grid->cinfo[icell].weight;
  if (volume == 0.0) error->one(FLERR,"Collision cell volume is zero");
  double fnum_vol = update->fnum / volume;

  // mixture velocity, Kim and Jun (2025a) Eq. (9)

  double mv[3] = {0.0,0.0,0.0}, mtot = 0.0;
  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    int isp = mixture->species[a];
    s.isp = isp;
    s.mass = species[isp].mass;
    s.rgas = boltz/s.mass;
    s.ndens = s.np*fnum_vol;
    s.rho = s.ndens*s.mass;
    s.xirot = (rotstyle == NONE) ? 0 : species[isp].rotdof;
    s.vibflag = (vibstyle == DISCRETE && species[isp].vibdof == 2);
    s.thetav = s.vibflag ? species[isp].vibtemp[0] : 0.0;
    for (int i = 0; i < s.np; i++) {
      double *v = particles[fplist[s.first+i]].v;
      mv[0] += s.mass*v[0];
      mv[1] += s.mass*v[1];
      mv[2] += s.mass*v[2];
    }
    mtot += s.np*s.mass;
  }
  vmix[0] = mv[0]/mtot;
  vmix[1] = mv[1]/mtot;
  vmix[2] = mv[2]/mtot;
}

/* ----------------------------------------------------------------------
   moments of all species in cell Icell, relative to the mixture velocity
   fills msp[] and vmix
   crit[0] = 1/tau_c, crit[1] = 1/lambda of the mixture, for the
     switching criterion
------------------------------------------------------------------------- */

void CollideFP::mix_moments(int icell, int np, double *crit)
{
  Particle::OnePart *particles = particle->particles;
  double boltz = update->boltz;

  mix_sort(icell,np);

  // particle means of C^ products up to 4th order, per species
  // r3 is accumulated for i <= j <= k, r4[ij] = <C^2 C^_i C^_j>

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    double s1[3] = {0.0,0.0,0.0}, s2[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
    double s3[10], s4[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
    for (int m = 0; m < 10; m++) s3[m] = 0.0;
    double serot = 0.0, slev = 0.0;
    double kthetav = boltz*s.thetav;

    for (int i = 0; i < s.np; i++) {
      Particle::OnePart *p = &particles[fplist[s.first+i]];
      double cx = p->v[0]-vmix[0], cy = p->v[1]-vmix[1], cz = p->v[2]-vmix[2];
      double c2 = cx*cx + cy*cy + cz*cz;
      s1[0] += cx; s1[1] += cy; s1[2] += cz;
      double xx = cx*cx, yy = cy*cy, zz = cz*cz;
      double xy = cx*cy, xz = cx*cz, yz = cy*cz;
      s2[0] += xx; s2[1] += yy; s2[2] += zz;
      s2[3] += xy; s2[4] += xz; s2[5] += yz;
      s3[0] += xx*cx; s3[1] += xx*cy; s3[2] += xx*cz;
      s3[3] += yy*cx; s3[4] += xy*cz; s3[5] += zz*cx;
      s3[6] += yy*cy; s3[7] += yy*cz; s3[8] += zz*cy; s3[9] += zz*cz;
      s4[0] += c2*xx; s4[1] += c2*yy; s4[2] += c2*zz;
      s4[3] += c2*xy; s4[4] += c2*xz; s4[5] += c2*yz;
      serot += p->erot;
      if (s.vibflag) slev += floor(p->evib/kthetav + 0.5);
    }

    double invn = (s.np > 0) ? 1.0/s.np : 0.0;
    for (int k = 0; k < 3; k++) s.r1[k] = s1[k]*invn;
    for (int k = 0; k < 6; k++) {
      s.r2[k] = s2[k]*invn;
      s.r4[k] = s4[k]*invn;
    }

    // full <C^_i C^_j C^_k> from the 10 independent sums
    // order of s3: xxx,xxy,xxz,xyy,xyz,xzz,yyy,yyz,yzz,zzz

    static const int I3[3][3][3] = {
      {{0,1,2},{1,3,4},{2,4,5}},
      {{1,3,4},{3,6,7},{4,7,8}},
      {{2,4,5},{4,7,8},{5,8,9}}};
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        for (int k = 0; k < 3; k++)
          s.r3[i][j][k] = s3[I3[i][j][k]]*invn;

    s.erot = serot*invn;
    s.lev = slev*invn;

    // hat quantities, Kim and Jun (2025a) Eqs. (10)-(13), (52), (55)
    // theta^ = R T^_tr = <C^ C^>/3

    double c2avg = s.r2[0] + s.r2[1] + s.r2[2];
    s.c2avg = c2avg;
    s.theta = c2avg/3.0;
    s.that = s.theta/s.rgas;
    double u2 = s.r1[0]*s.r1[0] + s.r1[1]*s.r1[1] + s.r1[2]*s.r1[2];
    s.ttr = MAX(c2avg-u2,0.0)/(3.0*s.rgas);
    for (int k = 0; k < 6; k++) s.sig[k] = s.rho*s.r2[k];
    for (int k = 0; k < 3; k++) s.sig[k] -= s.rho*s.theta;
    for (int i = 0; i < 3; i++) {
      double q = 0.5*s.rho*(s.r3[i][0][0] + s.r3[i][1][1] + s.r3[i][2][2]);
      s.hred[i] = q - 2.5*s.rho*s.theta*s.r1[i];
    }
  }

  // mixture translational temperature, Kim and Jun (2025a) Eq. (21)

  double ntot = 0.0;
  tmix = 0.0;
  for (int a = 0; a < nmix; a++) {
    ntot += msp[a].ndens;
    tmix += msp[a].ndens*msp[a].that;
  }
  tmix /= ntot;
  double tsafe = MAX(tmix,SMALL);

  // mean collision time of each species, Kim and Jun (2025a) Eq. (121)
  // mean free path lambda_a = cbar_a tau_c,a, which equals Kim and Jun (2025a)
  //   Eq. (127) at T_ref and has the temperature dependence of the VSS model,
  //   as in the single-species criterion of Kim and Jun (2024b) Eq. (28)
  // mixture values for the criterion: mean collision rate
  //   sum_a zeta_a / tau_c,a and lambda of Kim and Jun (2025a) Eq. (126)

  double rate = 0.0, lambda = 0.0;
  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    double sum = 0.0;
    for (int b = 0; b < nmix; b++) {
      if (msp[b].np == 0) continue;
      Params &pp = params[s.isp][msp[b].isp];
      double mr = s.mass*msp[b].mass/(s.mass+msp[b].mass);
      sum += 2.0*pp.diam*pp.diam*msp[b].ndens *
        sqrt(2.0*MY_PI*boltz*pp.tref/mr) * pow(tsafe/pp.tref,1.0-pp.omega);
    }
    s.tauc = (sum > 0.0) ? 1.0/sum : 0.0;
    if (s.np == 0) continue;
    double zeta = s.ndens/ntot;
    rate += zeta*sum;
    lambda += zeta*sqrt(8.0*boltz*tsafe/(MY_PI*s.mass))*s.tauc;
  }

  crit[0] = rate;
  crit[1] = (lambda > 0.0) ? 1.0/lambda : 0.0;
}

/* ----------------------------------------------------------------------
   update of all particles in cell Icell with the mixture model,
     with the moments of mix_moments()
   the stages are model-independent except for the coefficients:
   - mix_production(): Boltzmann production terms and the exchange
       between species over the step, shared by models that match them
   - per-species model coefficients: drift, diffusion and internal
       relaxation, Kim and Jun (2025a) Sec. IV for ESFPM and ESFPM+
   - mix_pack(): coefficients of the cell stored in mcoef
   - mix_advance(): stochastic update of the particles,
       Kim and Jun (2025a) Sec. V.A
   - mix_correct(): correction of the translational energy of each
       species, then the conservative correction of Kim and Jun (2025a)
       Sec. V.B
   with random or polynomial interpolation, collisions() calls
     mix_coeffs() for every cell first and mix_step() after the ghost
     exchange
------------------------------------------------------------------------- */

void CollideFP::mix_update(int icell, int np)
{
  mix_coeffs(icell);
  mix_step(icell,np);
}

/* ----------------------------------------------------------------------
   coefficients of all species of cell Icell, with the moments of
     mix_moments(), stored in mcoef[icell]
------------------------------------------------------------------------- */

void CollideFP::mix_coeffs(int icell)
{
  mix_production();
  if (scheme == USP) {
    mix_stress_trap();
    if (model == ESFPMPLUS) mix_heat_trap();
  }

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    if (s.np == 0) continue;
    switch (model) {
    case ESFPM:
      if (scheme == USP) mix_coeffs_usp(s);
      else mix_coeffs_es(s);
      break;
    case ESFPMPLUS:
      if (scheme == USP) {
        mix_coeffs_usp(s);
        if (s.np >= NLMIN) mix_nonlinear_usp(s);
      } else {
        mix_coeffs_es(s);
        if (s.np >= NLMIN) mix_nonlinear(s);
      }
      break;
    }
  }

  mix_pack(icell);
}

/* ----------------------------------------------------------------------
   store vmix and the coefficients of msp[] in mcoef[icell],
     see the layout in collide_fp.h
------------------------------------------------------------------------- */

void CollideFP::mix_pack(int icell)
{
  double *c = mcoef[icell];
  c[MH_VX] = vmix[0];
  c[MH_VY] = vmix[1];
  c[MH_VZ] = vmix[2];

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    double *b = &c[MH_N + MS_N*a];
    for (int k = 0; k < MS_N; k++) b[k] = 0.0;
    c[mghost + 2*a] = c[mghost + 2*a + 1] = 0.0;
    if (s.np == 0) continue;
    b[MS_NP] = s.np;
    for (int i = 0; i < 3; i++) {
      b[MS_R1+i] = s.r1[i];
      b[MS_UNEW+i] = s.unew[i];
    }
    b[MS_C2] = s.c2avg;
    if (scheme == USP) {
      b[MS_A] = s.alpha;
      b[MS_B] = sqrt(MAX(s.b2,0.0));
      b[MS_FN] = update->dt;
    } else {
      double dt = update->dt;
      b[MS_A] = exp(-dt/s.tau);
      b[MS_B] = sqrt(-expm1(-2.0*dt/s.tau));
      b[MS_FN] = -expm1(-dt/s.tau)*s.tau;
    }
    b[MS_AROT] = s.arot;
    b[MS_BROT] = s.brot;
    b[MS_B2VIB] = s.b2vib;
    b[MS_TAUVIB] = s.tauvupd;
    double *l = s.chol;
    for (int k = 0; k < 6; k++) b[MS_CHOL+k] = l[k];
    b[MS_LAM] = l[0]*l[0];
    b[MS_LAM+1] = l[1]*l[1] + l[2]*l[2];
    b[MS_LAM+2] = l[3]*l[3] + l[4]*l[4] + l[5]*l[5];
    b[MS_LAM+3] = l[0]*l[1];
    b[MS_LAM+4] = l[0]*l[3];
    b[MS_LAM+5] = l[1]*l[3] + l[2]*l[4];
    b[MS_KTROT] = s.ktrot;
    b[MS_QVIB] = s.qvib;
    if (s.nlflag) {
      b[MS_NL] = 1.0;
      for (int k = 0; k < 6; k++) b[MS_CHI+k] = s.chi[k];
      for (int i = 0; i < 3; i++) b[MS_GAM+i] = s.gam[i];
    }
    c[mghost + 2*a] = s.erotexp;
    c[mghost + 2*a + 1] = s.levexp;
  }
}

/* ----------------------------------------------------------------------
   expected internal energies of the species of cell Icell from
     mcoef[icell], for mix_correct() after mix_sort()
------------------------------------------------------------------------- */

void CollideFP::mix_restore(int icell)
{
  double *c = mcoef[icell];
  for (int a = 0; a < nmix; a++) {
    msp[a].erotexp = c[mghost + 2*a];
    msp[a].levexp = c[mghost + 2*a + 1];
  }
}

/* ----------------------------------------------------------------------
   stochastic update and conservative correction of cell Icell, with
     the particles sorted by mix_sort() or mix_moments() and the
     coefficients of mcoef
------------------------------------------------------------------------- */

void CollideFP::mix_step(int icell, int np)
{
  double eold[3];
  mix_advance(icell,np,eold);
  mix_correct(np,eold);
}

/* ----------------------------------------------------------------------
   Boltzmann production terms of all species of the cell, Kim and Jun (2025a)
     Sec. III, and the momentum and temperature exchange between species over
     the step
   sets per species: taurot, tauvib, crot, cvib, trot, tvib, wr, wv,
     derot, dlev, prandtl, beta0, sumnu, tau0, kheat, psig, smix, pheat,
     tdiff, unew, kvel, dte, ptrmix, dthat, qstep, qint, ptr, duu, and
     smat, hmat, wmat, tdmat
------------------------------------------------------------------------- */

void CollideFP::mix_production()
{
  Particle::Species *species = particle->species;
  double boltz = update->boltz;
  double dt = update->dt;

  double ntot = 0.0;
  for (int a = 0; a < nmix; a++)
    if (msp[a].np) ntot += msp[a].ndens;

  // collision frequencies nu(ab) = p^(ab) / mu^(ab), Kim and Jun (2025a)
  //   Eqs. (56)-(59)
  // reference viscosity mu_ref(ab):
  //   the VSS factor 1/alpha is included, so that the single-species
  //     limit is the VSS viscosity used by the single-species model,
  //     Kim and Jun (2024a) Eq. (98); Kim and Jun (2025a) Eq. (59) omits
  //     it, which equals it for VHS
  //   the mass ratio enters as m~^3, not m~ as printed in
  //   Kim and Jun (2025a) Eq. (59):
  //     only then is rho_a nu(ab) / mu_f(ab) symmetric in a and b, so
  //     that Kim and Jun (2025a) Eq. (47) conserves momentum and
  //     Kim and Jun (2025a) Eq. (48) energy; rho_a nu(ab) / mu_f(ab) then
  //     scales with n_a n_b sqrt(m_r) like the momentum transfer of
  //     binary collisions; both forms agree for equal masses

  for (int a = 0; a < nmix; a++) {
    MixSpecies &sa = msp[a];
    for (int b = 0; b < nmix; b++) {
      MixSpecies &sb = msp[b];
      nupair[a][b] = 0.0;
      if (sa.np == 0 || sb.np == 0) continue;
      Params &pp = params[sa.isp][sb.isp];
      double mt = sb.mass/sa.mass;
      double muf_ab = sb.mass/(sa.mass+sb.mass);
      double muf_ba = sa.mass/(sa.mass+sb.mass);
      double muref = 5.0*(pp.alpha+1.0)*(pp.alpha+2.0) /
        (4.0*pp.alpha*(5.0-2.0*pp.omega)*(7.0-2.0*pp.omega)) *
        sqrt(sa.mass*boltz*pp.tref/MY_PI * pow(1.0+mt,5.0)/(32.0*mt*mt*mt)) /
        (pp.diam*pp.diam);
      double teff = MAX(muf_ab*sa.that + muf_ba*sb.that,SMALL);
      double mu = muref*pow(teff/pp.tref,pp.omega);
      double p = sb.ndens*boltz*MAX(mt*sa.that + sb.that,SMALL)/2.0;
      nupair[a][b] = p/mu;
    }
  }

  // Boltzmann production terms and model coefficients per species

  double tsafe = MAX(tmix,SMALL);

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    if (s.np == 0) continue;

    // internal relaxation times, Kim and Jun (2025a), below Eq. (39):
    //   tau_rot = Z_rot tau_c, tau_vib = Z_vib tau_c
    // xi_vib for the Prandtl number of Kim and Jun (2025a) Eq. (120) at T^_tr,
    //   as in the single-species model

    s.taurot = s.xirot ? s.tauc/species[s.isp].rotrel : 0.0;
    s.tauvib = s.vibflag ? s.tauc/species[s.isp].vibrel[0] : 0.0;

    double xivib = 0.0;
    if (s.vibflag) {
      double x = s.thetav/tsafe;
      xivib = (x < 700.0) ? 2.0*x/expm1(x) : 0.0;
    }
    double prandtl = 2.0*(5.0+s.xirot+xivib) / (15.0+2.0*(s.xirot+xivib));
    s.prandtl = prandtl;
    s.beta0 = 1.0 - 1.5/prandtl;
    s.sumnu = 0.0;
    for (int b = 0; b < nmix; b++) s.sumnu += nupair[a][b];
    s.tau0 = 2.0*(1.0-s.beta0)/s.sumnu;
  }

  // internal energy exchange over the step: the Landau-Teller equations
  //   of Kim and Jun (2025a) Eqs. (40)-(41) toward equilibrium at T_mix,
  //   integrated with the trapezoidal rule as in Kim and Jun (2025b)
  //   Eqs. (17)-(26), all species sharing the translational temperature
  //   T_mix with heat capacity C_tr = sum_a n_a c_tr
  // a species whose temperature differs from that of its collision
  //   partners, as a hot heavy trace species in a light gas, relaxes
  //   toward T_mix; in DSMC it relaxes toward the temperature of the
  //   relative translational energy of its collisions
  // per particle of mode m of species a, with heat capacity c_m:
  //   de_m = dt/(2 tau_m) c_m [(T - T_m) + (T' - T_m')],
  //   T' = T - S/C_tr, T_m' = T_m + de_m/c_m, S = sum_m n_a de_m
  // so with w_m = dt / (dt + 2 tau_m):
  //   de_m = w_m c_m [2 (T - T_m) - S / C_tr]
  //   S = sum_m 2 n_a w_m c_m (T - T_m) / (1 + sum_m n_a w_m c_m / C_tr)
  //   for one species these are Kim and Jun (2025b) Eqs. (18)-(19),
  //   (24), (38)-(40)
  // for dt > 2 tau_m the trapezoidal rule moves a mode past equilibrium,
  //   up to twice its distance for dt >> tau_m, so that it oscillates
  //   with an amplitude that hardly decays; w_m is capped at 1/2, its
  //   value at dt = 2 tau_m: a single mode with constant heat capacity
  //   then ends a step at most r/(2+r) of its distance past the common
  //   equilibrium, r = n_a c_m / C_tr (1/4 for rotation of a diatomic
  //   gas), and in a large bath exactly at equilibrium; with the secant
  //   c_vib below, vibration reaches it only approximately; the
  //   deviation alternates in sign and decays geometrically
  // the first-order scheme of Kim and Jun (2025a) Eqs. (80)-(81),
  //   (111)-(112), (114)-(115) moves a mode by at most tau/(2 tau_m) of
  //   its distance from equilibrium per step, so it lags for dt >> tau
  // c_vib is the secant heat capacity of Kim and Jun (2025b) Eqs. (20)-(21)
  //   between T_mix and the auxiliary vibrational level, with the
  //   step dt/(2 tau_vib) = w/(1-w) of the capped w and the auxiliary
  //   level kept non-negative

  double ctr = 0.0, ssum = 0.0, wsum = 0.0;
  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    s.wr = s.wv = s.crot = s.cvib = s.trot = s.tvib = 0.0;
    if (s.np == 0) continue;
    ctr += 1.5*boltz*s.ndens;
    if (s.xirot) {
      s.crot = 0.5*s.xirot*boltz;
      s.trot = s.erot/s.crot;
      s.wr = MIN(dt/(dt + 2.0*s.taurot),0.5);
    }
    if (s.vibflag) {
      s.wv = MIN(dt/(dt + 2.0*s.tauvib),0.5);
      double lev_eq = evib_level(tsafe,s.thetav);
      double lt = s.lev - s.wv/(1.0-s.wv)*(lev_eq - s.lev);
      lt = MAX(lt,0.0);
      double tvt = tvib_from_level(lt,s.thetav);
      if (fabs(tsafe - tvt) > SMALL*tsafe)
        s.cvib = boltz*s.thetav*(lev_eq - lt)/(tsafe - tvt);
      else s.cvib = cv_vib(tsafe,s.thetav);
      if (s.cvib < 0.0) s.cvib = cv_vib(tsafe,s.thetav);
      s.tvib = tvib_from_level(s.lev,s.thetav);
    }
    ssum += 2.0*s.ndens*(s.wr*s.crot*(tsafe - s.trot) +
                         s.wv*s.cvib*(tsafe - s.tvib));
    wsum += s.ndens*(s.wr*s.crot + s.wv*s.cvib);
  }
  double sint = ssum/(1.0 + wsum/ctr);

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    s.derot = s.wr*s.crot*(2.0*(tsafe - s.trot) - sint/ctr);
    s.dlev = 0.0;
    if (s.vibflag)
      s.dlev = s.wv*s.cvib*(2.0*(tsafe - s.tvib) - sint/ctr) /
        (boltz*s.thetav);
  }

  // Q, Kim and Jun (2025a) Eq. (43): internal energy released over the step,
  //   -sint, here shared by the species present in the cell in proportion
  //   to their number densities n_a, so that all take the same change of
  //   translational temperature, as the common T_mix with heat capacity
  //   C_tr above assumes; Kim and Jun (2025a) Sec. III A shares it
  //   equally per volume, so that a trace species takes a large
  //   temperature change, even from the internal energy of the other
  //   species; neither distinguishes the species that release the
  //   energy or the masses of their collision partners; SPARTA's own
  //   choice; both agree for equal number densities
  // qint = Q / dte, with dte the effective time over which the relaxation
  //   toward T~ applies a rate (see below), replaces Q of Kim and Jun
  //   (2025a) Eqs. (48), (74), so that the update releases Q over the step;
  //   it agrees with Eq. (43) to first order in dt

  double qfrac = (ntot > 0.0) ? -sint/ntot : 0.0;

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    for (int b = 0; b < nmix; b++)
      fric[a][b] = texch[a][b] = tdmat[a][b] = smat[a][b] = hmat[a][b] =
        wmat[a][b] = 0.0;
    s.kheat[0] = s.kheat[1] = s.kheat[2] = 0.0;
    s.tdiff = 0.0;
    if (s.np == 0) continue;

    // momentum, Kim and Jun (2025a) Eq. (47), split into the friction
    //   coefficients fric(ab) of (u^_a - u^_b) and the heat flux part kheat
    // translational energy, Kim and Jun (2025a) Eq. (48) without 2Q: exchange
    //   coefficients texch and diffusion part tdmat, integrated below
    // shear stress, Kim and Jun (2025a) Eq. (49): psig
    // heat flux, Kim and Jun (2025a) Eq. (50): pheat

    double kheat[3] = {0.0,0.0,0.0};
    double psig[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
    double pheat[3] = {0.0,0.0,0.0};
    double smix[6] = {0.0,0.0,0.0,0.0,0.0,0.0};

    for (int b = 0; b < nmix; b++) {
      MixSpecies &t = msp[b];
      double nu = nupair[a][b];
      if (nu == 0.0) continue;
      Params &pp = params[s.isp][t.isp];
      double om = pp.omega;
      double g = tgamma(3.5-om)/tgamma(4.5-om);
      double muf = t.mass/(s.mass+t.mass);
      double mufba = s.mass/(s.mass+t.mass);
      double h1 = 3.0*g;
      double h2 = 6.0 - 15.0*g;
      double h3 = 7.5*g - 1.5;
      double h4 = -(10.0*mufba*(7.5*g-3.0) +
                    4.0*muf*(11.5 - 22.5*g - 3.0*(4.5-om))) /
        (5.0+27.0*muf);
      double h5 = (15.0*mufba*g + 6.0*muf)/(5.0+muf);
      double thab = 0.5*(s.theta + t.theta);
      double dth = (thab > 0.0) ?
        (mufba*s.theta - muf*t.theta)/thab : 0.0;
      double mr1 = s.mass/t.mass - 1.0;
      double rr = s.rho/t.rho;

      // VSS: Eqs. (47)-(50) are the VHS production terms of
      //   Hepp et al. (2020a), supplement Eqs. (13)-(16); its Eqs. (1)-(4)
      //   give them for any potential, with collision integrals Sigma(l,r) of
      //   the cross sections Q(l) = int (1 - cos^l chi) b db, its Eqs. (6)-(7)
      // VSS, Koura and Matsumoto (1991) Eqs. (15)-(20):
      //   Q(1)/Q(2) = (alpha+2)/(2 alpha), 3/2 for VHS, with the same speed
      //   dependence;
      //   nu(ab) contains Q(2) through the VSS viscosity, so each part with
      //   Q(1) is kap = (alpha+2)/(3 alpha) times its VHS value
      // Eqs. (47)-(48), momentum and translational energy exchange,
      //   contain only Q(1); the Q(2) parts of Eqs. (49)-(50) are
      //   (sig_a + rr sig_b)/2 and 2Pr h_a - 4/3 muf (h_a - rr h_b), the
      //   rest is Q(1); Hepp et al. (2020a) supplement Eqs. (1) and (3) give
      //   this split directly; its Eq. (4) does not reduce to its Eq. (16) in
      //   the h terms, so the split of Eq. (50) is that of the collision
      //   integrals evaluated by the procedure of Gupta (2015) Sec. 3.1, which
      //   gives supplement Eqs. (13)-(16) for alpha = 1 and
      //   Hepp et al. (2020b) Eqs. (A1), (A3)-(A4) for hard spheres
      // a single species is unchanged: its Q(1) parts vanish
      // Delta theta terms of Eqs. (49)-(50): Kim and Jun (2025a) uses those of
      //   hard spheres; the terms linear in Delta theta are here those of the
      //   collision integrals for any omega and alpha, evaluated as
      //   above from the derivative of the production terms with
      //   respect to T_a at T_a = T_b; they equal those of Kim and Jun (2025a)
      //   for hard spheres and vanish for Maxwell molecules except in the
      //   u^ terms; eg = 5 g - 2 is -1/3 for hard spheres and 0 for
      //   Maxwell molecules
      // the terms quadratic in Delta theta are likewise those of the
      //   collision integrals for any omega and alpha, from the second
      //   derivative with respect to T_a at T_a = T_b, less what the
      //   dependence of nu, theta_ab and Delta theta on T_a gives with
      //   the equal temperature and the linear terms: zero in the stress,
      //   and the hard sphere terms dq of Kim and Jun (2025a) Eq. (50)
      //   times cqh in h and cqu in u^; cqh = cqu = 1 for hard spheres
      //   (omega = 1/2, alpha = 1), and both vanish for Maxwell molecules,
      //   whose production is linear in the moments; SPARTA's own
      //   evaluation

      double kap = (pp.alpha+2.0)/(3.0*pp.alpha);
      double eg = 5.0*g - 2.0;
      double dha = kap*eg*(32.0*muf-27.0)/(8.0*muf) - eg/(3.0*g);
      double dhb = -kap*eg*(32.0*muf-5.0)/(8.0*muf) + eg/(3.0*g);
      double dua = -kap*25.0*g*(4.0*muf-3.0)/(4.0*muf) + 10.0/3.0;
      double dub = kap*25.0*g*(4.0*muf-1.0)/(4.0*muf) - 10.0/3.0;
      double dq = 0.5*dth*dth/(8.0*muf);
      double cqh = -3.0*kap*eg*(7.0*g-2.0)/g;
      double cqu = -3.0*kap*eg;

      fric[a][b] = nu*5.0/(12.0*muf)*kap*h1;
      if (thab > 0.0)
        for (int i = 0; i < 3; i++)
          kheat[i] -= nu*kap*h2/(24.0*muf*thab) *
            (s.hred[i]/s.rho - t.hred[i]/t.rho);

      texch[a][b] = 2.5*nu*kap*h1*t.rgas/(3.0*s.rgas);
      tdmat[a][b] = 5.0/6.0*nu*kap*h1*mr1/(3.0*s.rgas);

      for (int k = 0; k < 6; k++) {
        double sm = 0.5*(kap-1.0)*(s.sig[k] - rr*t.sig[k]) +
          kap*(5.0/6.0*h1*mr1*s.sig[k] +
               h3/3.0*(s.sig[k] - rr*t.sig[k])) -
          kap*eg/(4.0*muf)*dth*(s.sig[k] + rr*t.sig[k]);
        smix[k] += nu*sm;
        psig[k] -= nu*(s.sig[k] + sm);
      }
      smat[a][a] += nu*(1.0 + 0.5*(kap-1.0) +
                        kap*(5.0/6.0*h1*mr1 + h3/3.0) -
                        kap*eg/(4.0*muf)*dth);
      smat[a][b] -= nu*rr*(0.5*(kap-1.0) + kap*h3/3.0 +
                           kap*eg/(4.0*muf)*dth);

      for (int i = 0; i < 3; i++)
        pheat[i] -= nu *
          (2.0*s.prandtl*s.hred[i] + kap*2.5*h1*mr1*s.hred[i] +
           kap*(5.0+27.0*muf)/12.0*h4*(s.hred[i] - rr*t.hred[i]) +
           kap*(25.0+5.0*muf)/6.0*h5*s.rho*thab*(s.r1[i]-t.r1[i]) +
           4.0/3.0*(kap-1.0)*muf*(s.hred[i] - rr*t.hred[i]) +
           dth*(dha*s.hred[i] + dhb*rr*t.hred[i] +
                dua*s.rho*thab*s.r1[i] + dub*s.rho*thab*t.r1[i]) -
           cqh*dq*(s.hred[i] - rr*t.hred[i]) +
           10.0*cqu*dq*s.rho*thab*(s.r1[i] - t.r1[i]));

      // pheat above as -hmat(ab) hred_b - wmat(ab) u^_b, for scheme usp

      if (scheme != USP || model != ESFPMPLUS) continue;
      double c4 = kap*(5.0+27.0*muf)/12.0*h4 + 4.0/3.0*(kap-1.0)*muf -
        cqh*dq;
      double c5 = kap*(25.0+5.0*muf)/6.0*h5 + 10.0*cqu*dq;
      hmat[a][a] += nu*(2.0*s.prandtl + kap*2.5*h1*mr1 + c4 + dth*dha);
      hmat[a][b] += nu*rr*(-c4 + dth*dhb);
      wmat[a][a] += nu*s.rho*thab*(c5 + dth*dua);
      wmat[a][b] += nu*s.rho*thab*(-c5 + dth*dub);
    }

    for (int i = 0; i < 3; i++) s.kheat[i] = kheat[i];
    for (int k = 0; k < 6; k++) {
      s.psig[k] = psig[k];
      s.smix[k] = smix[k];
    }
    for (int i = 0; i < 3; i++) s.pheat[i] = pheat[i];
  }

  // diffusion velocities after the step, Kim and Jun (2025a) Eq. (109), with
  //   the friction term of Kim and Jun (2025a) Eq. (47) taken at the new time:
  //   u^_a(n+1) = u^_a + dt [kheat_a - sum_b fric(ab) (u^_a - u^_b)(n+1)]
  // the explicit form of Kim and Jun (2025a) Eq. (109) oscillates once dt
  //   exceeds about 2/fric, a few mean collision times; the implicit one
  //   decays monotonically for any dt, agrees with it to first order
  //   in dt, and conserves momentum since rho_a fric(ab) is symmetric
  // K = (u^(n+1) - u^)/dt replaces P(C^_i)/rho of Kim and Jun (2025a) Eq. (70)
  //   in the coefficients below, so that they match the actual change
  // scheme usp: the friction term is taken at the weight theta of the new
  //   time and 1 - theta of the old, theta = 1/2 (trapezoidal rule), so
  //   that their friction is of second order in dt as the relaxation of
  //   the stresses is, while kheat, the heat flux part, is taken at the
  //   old time; theta = max(1/2, 1 - 1/(dt lmax)) keeps the decay per
  //   step of each mode, (1 - (1-theta) dt l)/(1 + theta dt l), from
  //   becoming negative, lmax a bound of the largest rate, as the weight
  //   w <= 1/2 of the internal exchange above; this is
  //   SPARTA's extension of the USP scheme of Kim and Jun (2025b) to
  //   mixtures

  double dtf = dt;
  if (scheme == USP) dtf = theta_trap(fric,dt)*dt;
  for (int a = 0; a < nmix; a++) {
    for (int b = 0; b < nmix; b++) {
      double v = 0.0;
      if (a == b) {
        v = 1.0;
        for (int c = 0; c < nmix; c++)
          if (c != a) v += dtf*fric[a][c];
      } else v = -dtf*fric[a][b];
      fricmat[a*nmix+b] = v;
    }
  }
  for (int i = 0; i < 3; i++) {
    for (int a = 0; a < nmix; a++) {
      fricrhs[a] = msp[a].r1[i] + dt*msp[a].kheat[i];
      if (scheme == USP)
        for (int b = 0; b < nmix; b++)
          fricrhs[a] -= (dt-dtf)*fric[a][b]*(msp[a].r1[i] - msp[b].r1[i]);
    }
    for (int k = 0; k < nmix*nmix; k++) fricwork[k] = fricmat[k];
    if (!solve_linear(nmix,fricwork,fricrhs,fricsol))
      for (int a = 0; a < nmix; a++) fricsol[a] = msp[a].r1[i];
    for (int a = 0; a < nmix; a++) {
      msp[a].unew[i] = fricsol[a];
      msp[a].kvel[i] = (fricsol[a] - msp[a].r1[i])/dt;
    }
  }

  // diffusion part of Kim and Jun (2025a) Eq. (48),
  //   tdiff_a = sum_b tdmat(ab) u^_a.u^_b, with u^_a.u^_b over the step
  //   taken as (u^_a.u^_b(n+1) + u^_a(n+1).u^_b)/2: it agrees with the
  //   trapezoidal rule to second order in dt and, unlike the old or the
  //   trapezoidal product, stays bounded for dt much longer than the
  //   decay time of the diffusion velocities, over which the heat of
  //   friction is released, with at most twice the heat of the exact
  //   decay; the energy stays conserved since rho_a R_a tdmat(ab) is
  //   antisymmetric; SPARTA's own choice

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    s.tdiff = 0.0;
    if (s.np == 0) continue;
    for (int b = 0; b < nmix; b++) {
      MixSpecies &t = msp[b];
      if (t.np == 0 || tdmat[a][b] == 0.0) continue;
      double uu = 0.0;
      for (int i = 0; i < 3; i++)
        uu += 0.5*(s.r1[i]*t.unew[i] + s.unew[i]*t.r1[i]);
      s.tdiff += tdmat[a][b]*uu;
    }
  }

  // species temperatures after the exchange, with the exchange of
  //   Kim and Jun (2025a) Eq. (48) between species taken at the new time:
  //   T^_a(n+1) = T^_a + dt [tdiff_a - sum_b texch(ab) (T^_a - T^_b)(n+1)]
  //   with dT^_a/dt = ptr_a / (3 rho_a R_a) of Kim and Jun (2025a) Eq. (48)
  //   without 2Q
  // the exchange is taken over the full step dt for all species, so that
  //   it conserves energy and its rate does not depend on dt
  // scheme first: dte = tau0/2 (1 - exp(-2 dt/tau0)) is the effective time
  //   over which the relaxation toward T~_mix of Kim and Jun (2025a)
  //   Eq. (73) applies a rate, since T~_mix = tau0/2 dT^/dt;
  //   ptrmix = 3 rho R (T^(n+1) - T^)/dte replaces the exchange part of
  //   Kim and Jun (2025a) Eq. (48) in T~_mix and in ESFPM+, so that the
  //   update makes the exchange of the full step; it agrees with Eq. (48)
  //   to first order in dt
  // an exchange over dte itself would slow down once dt exceeds tau0, most
  //   for a light species, and would not conserve energy between species of
  //   different tau0; the exchange over dt is SPARTA's own choice
  // scheme usp: dte = dt and the exchange is taken at the weight theta of
  //   the new time, as the friction above

  double thx = (scheme == USP) ? theta_trap(texch,dt) : 1.0;
  for (int a = 0; a < nmix; a++) {
    double dte = 0.0;
    if (msp[a].np) {
      if (scheme == USP) dte = dt;
      else dte = -0.5*msp[a].tau0*expm1(-2.0*dt/msp[a].tau0);
    }
    msp[a].dte = dte;
    double dtx = thx*dt;
    for (int b = 0; b < nmix; b++) {
      double v = 0.0;
      if (a == b) {
        v = 1.0;
        for (int c = 0; c < nmix; c++)
          if (c != a) v += dtx*texch[a][c];
      } else v = -dtx*texch[a][b];
      fricwork[a*nmix+b] = v;
    }
    fricrhs[a] = msp[a].that + dt*msp[a].tdiff;
    if (scheme == USP)
      for (int b = 0; b < nmix; b++)
        fricrhs[a] -= (dt-dtx)*texch[a][b]*(msp[a].that - msp[b].that);
  }
  if (!solve_linear(nmix,fricwork,fricrhs,fricsol))
    for (int a = 0; a < nmix; a++) fricsol[a] = msp[a].that;
  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    if (s.np == 0) continue;
    s.ptrmix = 3.0*s.rho*s.rgas*(fricsol[a] - s.that)/s.dte;
    s.dthat = fricsol[a] - s.that;
    s.qstep = qfrac*s.ndens;
    s.qint = s.qstep/s.dte;
    s.ptr = s.ptrmix + 2.0*s.qint;
    for (int i = 0; i < 3; i++)
      for (int j = i; j < 3; j++)
        s.duu[SYM[i][j]] = (s.unew[i]*s.unew[j] - s.r1[i]*s.r1[j])/s.dte;
  }
}

/* ----------------------------------------------------------------------
   implicit weight theta = max(1/2, 1 - 1/(dt lmax)) of the exchange
     dx_a/dt = -sum_b R(ab) (x_a - x_b) over step DT for scheme usp
   lmax bounds the largest rate: R(ab) n_a or rho_a is symmetric, so the
     rates are the eigenvalues of the symmetric matrix with diagonal
     sum_b R(ab) and off-diagonal -sqrt(R(ab) R(ba)), and Gershgorin's
     theorem bounds them by max_a sum_b [R(ab) + sqrt(R(ab) R(ba))]
------------------------------------------------------------------------- */

double CollideFP::theta_trap(double **rate, double dt)
{
  double lmax = 0.0;
  for (int a = 0; a < nmix; a++) {
    if (msp[a].np == 0) continue;
    double row = 0.0;
    for (int b = 0; b < nmix; b++)
      if (b != a) row += rate[a][b] + sqrt(MAX(rate[a][b]*rate[b][a],0.0));
    lmax = MAX(lmax,row);
  }
  if (dt*lmax <= 2.0) return 0.5;
  return 1.0 - 1.0/(dt*lmax);
}

/* ----------------------------------------------------------------------
   ESFPM coefficients of species S, Kim and Jun (2025a) Sec. IV, from the
     production terms and the exchange of mix_production()
   sets ttil, sigt, beta, tau, taui, lowflag, lam, chol, and through
     mix_internal() ktrot, erotexp, qvib, levexp, arot, brot, b2vib,
     tauvupd, and nlflag = 0
------------------------------------------------------------------------- */

void CollideFP::mix_coeffs_es(MixSpecies &s)
{
  double dt = update->dt;

  // relaxation temperature, Kim and Jun (2025a) Eqs. (71), (73), (74)
  // u^.K of Kim and Jun (2025a) Eq. (73) is replaced by duu_jj/2, the
  //   change of u^2/2 over the step per dte, as the exchange by ptrmix
  //   and Q by qint in mix_production(), so that the update gives the
  //   species the heat of friction of its diffusion velocity over the
  //   full step; it agrees with Eq. (73) to first order in dt
  // ttarget = T_tr after the step from the update with tau0; if the bound
  //   on beta below changes tau, T~_tr is taken so that the update still
  //   ends at ttarget, since a T~_tr made for tau0 would give a species
  //   up to (1-beta0)/(1-beta) times its heat
  // both are SPARTA's own choices

  double duukk = s.duu[0] + s.duu[1] + s.duu[2];
  double tmixterm = -s.tau0/(6.0*s.rgas)*duukk +
    s.tau0/(6.0*s.rgas*s.rho)*s.ptrmix;
  double tintterm = s.tau0*s.qint/(3.0*s.rho*s.rgas);
  double ttarget = s.ttr - expm1(-2.0*dt/s.tau0)*(tmixterm + tintterm);
  ttarget = MAX(ttarget,0.0);

  // relaxation shear stress, Kim and Jun (2025a) Eqs. (72), (75)
  // the K term of Kim and Jun (2025a) Eq. (75) is printed as
  //   K<i u^j> - K<j u^i>; the consistency relation Kim and Jun (2025a)
  //   Eq. (91) for the shear stress, with Kim and Jun (2025a) Eq. (85),
  //   requires K<i u^j> + K<j u^i>, the traceless part of
  //   K_i u^_j + K_j u^_i, which is used here
  // K_i u^_j + K_j u^_i is replaced by duu, as u^.K in ttil above, so
  //   that the shear stress the update gives the diffusion velocities
  //   over the full step is removed from sigma~; it agrees with
  //   Eq. (75) to first order in dt; SPARTA's own choice

  double u2 = s.r1[0]*s.r1[0] + s.r1[1]*s.r1[1] + s.r1[2]*s.r1[2];
  double fac = -0.5*s.tau0/s.beta0;
  for (int i = 0; i < 3; i++)
    for (int j = i; j < 3; j++) {
      int k = SYM[i][j];
      double d = (i == j) ? 1.0 : 0.0;
      double uu = s.r1[i]*s.r1[j] - d*u2/3.0;
      double ku = s.duu[k] - d*duukk/3.0;
      s.sigt[k] = s.sig[k] - s.rho*uu/s.beta0 +
        fac*(s.rho*ku + s.smix[k]);
    }

  // beta and tau, Kim and Jun (2025a) Eqs. (76)-(77)
  // beta = MAX(beta0,-R T~_tr rho/lmax), with T~_tr from ttarget and tau,
  //   which depends on beta: the bound is the root of
  //   f = beta lmax/rho + R T~_tr(beta) in beta0 < beta < 0, by bisection
  // PDFRAC keeps beta within the bound, where tau D is singular and
  //   roundoff would decide whether it can be factorized
  // if T~_tr < 0 even for beta = 0, the shortest tau of Eq. (77), the
  //   species cannot cool to ttarget: T~_tr = 0 and tau is lowered to
  //   a2 T_tr = ttarget, a2 = exp(-2 dt/tau), beta from tau, as the decay
  //   factor of mix_coeffs_usp(); the fix of Kim and Jun (2025a) Sec. V.E
  //   drops the negative T~_mix or T~_int instead, which keeps a hot
  //   species whose tau is long, as a heavy trace species in a light gas,
  //   from cooling at the rate of the exchange
  // the internal modes keep taui, the tau of Eq. (77), so that the
  //   lowering does not change the decay factors of their update, which
  //   set how fast their distribution relaxes and how much energy they
  //   can lose per step
  // SPARTA's own choices

  double lmax = MAX(eigmax3(s.sigt)/s.rho,0.0);
  double dtr = ttarget - s.ttr;
  s.lowflag = 0;
  s.beta = s.beta0;
  s.tau = s.tau0;
  s.ttil = s.ttr - dtr/expm1(-2.0*dt/s.tau);

  if (s.beta*lmax + PDFRAC*s.rgas*s.ttil < 0.0) {
    double lo = s.beta0;
    double hi = 0.0;
    s.beta = 0.0;
    s.tau = 2.0/s.sumnu;
    s.ttil = s.ttr - dtr/expm1(-2.0*dt/s.tau);
    if (s.ttil >= 0.0) {
      for (int iter = 0; iter < NBISECT; iter++) {
        double mid = 0.5*(lo+hi);
        double taumid = 2.0*(1.0-mid)/s.sumnu;
        double tmid = s.ttr - dtr/expm1(-2.0*dt/taumid);
        if (mid*lmax + PDFRAC*s.rgas*tmid >= 0.0) {
          hi = s.beta = mid;
          s.tau = taumid;
          s.ttil = tmid;
        } else lo = mid;
      }
    } else s.lowflag = 1;
  }
  s.taui = s.tau;

  if (s.lowflag) {
    s.ttil = 0.0;
    s.tau = -2.0*dt/log(MAX(ttarget/s.ttr,SMALL));
    s.beta = 1.0 - 0.5*s.tau*s.sumnu;
  }
  double rt = s.rgas*s.ttil;

  // tau D_ij = R T~ delta_ij + beta sigma~_ij / rho, Kim and Jun (2025a)
  //   Eq. (66), and its Cholesky factor; isotropic if not positive definite

  for (int k = 0; k < 6; k++) s.lam[k] = s.beta*s.sigt[k]/s.rho;
  for (int k = 0; k < 3; k++) s.lam[k] += rt;
  if (!cholesky3(s.lam,s.chol)) {
    s.lam[0] = s.lam[1] = s.lam[2] = MAX(rt,0.0);
    s.lam[3] = s.lam[4] = s.lam[5] = 0.0;
    s.chol[0] = s.chol[2] = s.chol[5] = sqrt(MAX(rt,0.0));
    s.chol[1] = s.chol[3] = s.chol[4] = 0.0;
  }

  mix_internal(s,exp(-dt/s.taui),-expm1(-2.0*dt/s.taui),s.taui);
  s.nlflag = 0;
}

/* ----------------------------------------------------------------------
   shear stress of all species after the step for scheme usp, sigtrap:
     the trapezoidal rule for the production terms of Kim and Jun (2025a)
     Eq. (85) at beta = beta0, in which its K u^ terms cancel with those
     of sigma~_mix of Eq. (75), so that it is psig of Eq. (49), linear in
     the stresses sigma^ about vmix of all species:
       d sigma^_a/dt = -sum_b smat(ab) sigma^_b
       (1 + dt/2 smat) sigma^' = (1 - dt/2 smat) sigma^
   SPARTA's own extension of Kim and Jun (2025b) Sec. 3.1, see
     mix_coeffs_usp()
------------------------------------------------------------------------- */

void CollideFP::mix_stress_trap()
{
  double hdt = 0.5*update->dt;
  for (int a = 0; a < nmix; a++)
    for (int b = 0; b < nmix; b++) {
      double v = (a == b) ? 1.0 : 0.0;
      if (msp[a].np && msp[b].np) v += hdt*smat[a][b];
      fricmat[a*nmix+b] = v;
    }
  for (int k = 0; k < 6; k++) {
    for (int a = 0; a < nmix; a++) {
      double r = 0.0;
      if (msp[a].np) {
        r = msp[a].sig[k];
        for (int b = 0; b < nmix; b++)
          if (msp[b].np) r -= hdt*smat[a][b]*msp[b].sig[k];
      }
      fricrhs[a] = r;
    }
    for (int m = 0; m < nmix*nmix; m++) fricwork[m] = fricmat[m];
    if (!solve_linear(nmix,fricwork,fricrhs,fricsol))
      for (int a = 0; a < nmix; a++) fricsol[a] = msp[a].sig[k];
    for (int a = 0; a < nmix; a++) msp[a].sigtrap[k] = fricsol[a];
  }
}

/* ----------------------------------------------------------------------
   third moment M_a = rho <C^_i C^2> of all species after the step for
     scheme usp with ESFPM+, mtrap: the trapezoidal rule for the heat
     flux production terms of Kim and Jun (2025a) Eq. (50),
       dM_a/dt = pheat_a = -sum_b hmat(ab) h_b - sum_b wmat(ab) u^_b,
       h_b = M_b/2 - 5/2 rho_b theta_b u^_b
     with hmat and wmat held over the step and u^, theta at the old and
     the new time, u^' = unew, theta' from the exchange and the
     internal energy release of mix_production()
   for a single species at rest this is M' = alpha^3 M, the decay of the
     velocity update of mix_coeffs_usp()
   sets mtrapok = 0 for all species if the system is singular, which
     drops their nonlinear drift for the step
   SPARTA's own extension of Kim and Jun (2025b) Sec. 3.1, see
     mix_nonlinear_usp()
------------------------------------------------------------------------- */

void CollideFP::mix_heat_trap()
{
  double dt = update->dt;
  double qdt = 0.25*dt;

  for (int a = 0; a < nmix; a++) msp[a].mtrapok = 1;

  for (int a = 0; a < nmix; a++)
    for (int b = 0; b < nmix; b++) {
      double v = (a == b) ? 1.0 : 0.0;
      if (msp[a].np && msp[b].np) v += qdt*hmat[a][b];
      fricmat[a*nmix+b] = v;
    }

  for (int i = 0; i < 3; i++) {
    for (int a = 0; a < nmix; a++) {
      MixSpecies &s = msp[a];
      double r = 0.0;
      if (s.np) {
        r = s.rho*(s.r3[i][0][0] + s.r3[i][1][1] + s.r3[i][2][2]);
        for (int b = 0; b < nmix; b++) {
          MixSpecies &t = msp[b];
          if (t.np == 0) continue;
          double mb = t.rho*(t.r3[i][0][0] + t.r3[i][1][1] + t.r3[i][2][2]);
          double thnew = MAX(t.theta + t.rgas*t.dthat +
                             2.0*t.qstep/(3.0*t.rho),0.0);
          double g = hmat[a][b]*2.5*t.rho*(t.theta*t.r1[i] +
                                           thnew*t.unew[i]) -
            wmat[a][b]*(t.r1[i] + t.unew[i]);
          r += -qdt*hmat[a][b]*mb + 0.5*dt*g;
        }
      }
      fricrhs[a] = r;
    }
    for (int m = 0; m < nmix*nmix; m++) fricwork[m] = fricmat[m];
    if (!solve_linear(nmix,fricwork,fricrhs,fricsol)) {
      for (int a = 0; a < nmix; a++) msp[a].mtrapok = 0;
      return;
    }
    for (int a = 0; a < nmix; a++) msp[a].mtrap[i] = fricsol[a];
  }
}

/* ----------------------------------------------------------------------
   nonlinear drift coefficients chi, gam of species S for scheme usp
     with ESFPM+, after mix_coeffs_usp() and mix_heat_trap()
   SPARTA's own extension of the ESFPM+ model of Kim and Jun (2025a)
     Eqs. (98)-(102) to the USP scheme of Kim and Jun (2025b):
   the update C^' = unew + alpha C~ + fn N + b chol G of mix_advance(),
     C~ = C^ - u^, changes to first order in fn
       rho <C^_i C^_j>  by  fn alpha P_N(C^_i C^_j)
       rho <C^_i C^2>   by  fn alpha^2 P_N(C^_i C^2)
     with P_N of Kim and Jun (2025a) Eqs. (101)-(102), since <N> = 0 and
     the terms of unew - alpha u^ vanish once P_N(C^_i C^_j) = 0
   the stresses and the temperature already take the values of the
     trapezoidal rule without N, so P_N(C^_i C^_j) = 0, and N supplies
     the difference between mtrap and the third moment M0 that the
     update gives without N:
       P_N(C^_i C^2) = (mtrap - M0)/(fn alpha^2),  fn = dt
     M0/rho = <Y_i Y^2> + b2 (unew_i lam_jj + 2 lam_ij unew_j),
     Y = alpha C^ + w, w = unew - alpha u^
   like the rhs P_Boltz - P_ESFPM of mix_nonlinear(), the target has no
     term of the internal energy release in rho <C^_i C^2>, which is
     of order Q u^
   for alpha^2 < 0.01 the drift would have to be large and the species
     keeps the ESFPM update
   a drift that changes velocities by more than NLMAX of the thermal
     speed over the step is scaled down to that size, which gives part
     of the heat flux change rather than none
------------------------------------------------------------------------- */

void CollideFP::mix_nonlinear_usp(MixSpecies &s)
{
  double dt = update->dt;
  double a = s.alpha;
  double a2 = a*a;
  if (a2 < 0.01 || !s.mtrapok) return;

  double *u = s.r1;
  double w[3];
  for (int i = 0; i < 3; i++) w[i] = s.unew[i] - a*u[i];
  double w2 = w[0]*w[0] + w[1]*w[1] + w[2]*w[2];
  double wu = w[0]*u[0] + w[1]*u[1] + w[2]*u[2];
  double lkk = s.lam[0] + s.lam[1] + s.lam[2];

  double rhs[9];
  for (int k = 0; k < 6; k++) rhs[k] = 0.0;
  for (int i = 0; i < 3; i++) {
    double r3c = s.r3[i][0][0] + s.r3[i][1][1] + s.r3[i][2][2];
    double wr2 = 0.0, lu = 0.0;
    for (int j = 0; j < 3; j++) {
      wr2 += w[j]*s.r2[SYM[i][j]];
      lu += s.lam[SYM[i][j]]*s.unew[j];
    }
    double m0 = a*a2*r3c + 2.0*a2*wr2 + a*w2*u[i] + a2*w[i]*s.c2avg +
      2.0*a*w[i]*wu + w[i]*w2 + s.b2*(s.unew[i]*lkk + 2.0*lu);
    rhs[6+i] = (s.mtrap[i] - s.rho*m0)/(dt*a2);
  }

  nl_solve(s,rhs,dt,s.b2,1);
}

/* ----------------------------------------------------------------------
   ESFPM coefficients of species S for scheme usp, from the production
     terms and the exchange of mix_production() and sigtrap of
     mix_stress_trap()
   sets ttil, beta, alpha, b2, tau, taui, lam, chol, and through
     mix_internal() ktrot, erotexp, qvib, levexp, arot, brot, b2vib,
     tauvupd, and nlflag = 0
   this extension of the USP scheme of Kim and Jun (2025b) Sec. 3.1 to the
     ESFPM mixture model of Kim and Jun (2025a) is SPARTA's own:
   - the thermal velocity decays per step by alpha, Kim and Jun (2025b)
     Eq. (15) with 2 mu/p replaced by r0 = 2/sum_b nu(ab), so that the
     heat flux decays by alpha^3 = (r0 - Pr dt)/(r0 + Pr dt), the
     trapezoidal rule for the rate Pr sum_b nu(ab) of Kim and Jun (2025a)
     Eq. (95); the exchange parts of Eq. (50) stay as in the ESFPM model
   - the update sigma^' = alpha^2 (sigma^ - rho u^u^) + b2 rho lam
     + rho u^'u^', b2 = 1 - alpha^2, u^' = unew, gives sigma^' = sigtrap
     for the traceless part of rho lam
       beta sigma^ - rho u^u^ + (1 - beta) S,
       S = (sigtrap - rr sigma^ + rho (u^u^ - u^'u^'))/(1 - rr),
       beta = (rr - alpha^2)/b2, Kim and Jun (2025b) Eq. (16),
       rr = (r0 - dt)/(r0 + dt)
     which is Kim and Jun (2025a) Eq. (72) for beta = beta0 and dt -> 0;
     for a single species sigtrap = rr sigma^
   - temperature: T~ = T_tr + dT/b2, dT the change of T_tr from the
     exchange between species, the internal energy release Q and the
     diffusion velocity over the step
   if T~ < 0 or rho lam is not positive definite, alpha^2 is lowered,
     see below
------------------------------------------------------------------------- */

void CollideFP::mix_coeffs_usp(MixSpecies &s)
{
  double dt = update->dt;
  double prandtl = s.prandtl;

  // alpha and beta, Kim and Jun (2025b) Eqs. (15)-(16)

  double r0 = 2.0/s.sumnu;
  double rr = (r0-dt)/(r0+dt);
  double alpha = cbrt((r0-prandtl*dt)/(r0+prandtl*dt));
  double b2 = 1.0 - alpha*alpha;
  double beta = 0.0;

  // change of the temperature over the step: exchange between species,
  //   internal energy release, diffusion velocity

  double u2 = s.r1[0]*s.r1[0] + s.r1[1]*s.r1[1] + s.r1[2]*s.r1[2];
  double un2 = s.unew[0]*s.unew[0] + s.unew[1]*s.unew[1] +
    s.unew[2]*s.unew[2];
  double dtemp = s.dthat - (un2-u2)/(3.0*s.rgas) +
    2.0*s.qstep/(3.0*s.rho*s.rgas);

  // traceless parts of rho lam - R T~ rho delta = beta*A + B, with
  //   A = sigma^ - S, B = -rho u^u^ + S

  double ta[6],tb[6];
  for (int i = 0; i < 3; i++)
    for (int j = i; j < 3; j++) {
      int k = SYM[i][j];
      double d = (i == j) ? 1.0 : 0.0;
      double uu = s.r1[i]*s.r1[j] - d*u2/3.0;
      double nn = s.unew[i]*s.unew[j] - d*un2/3.0;
      double sk = (s.sigtrap[k] - rr*s.sig[k] + s.rho*(uu-nn))/(1.0-rr);
      ta[k] = s.sig[k] - sk;
      tb[k] = -s.rho*uu + sk;
    }

  // positivity: if alpha^2 of Kim and Jun (2025b) Eq. (15) fails, the
  //   largest alpha^2 below it that succeeds, by bisection; lowering
  //   alpha^2 at fixed rr raises beta, as in Kim and Jun (2025b) Sec. 3.1.2,
  //   and also b2, so that it covers a temperature decrease dT below
  //   -b2 T_tr, which the velocity update cannot give otherwise; the
  //   sign of alpha is the one whose heat flux decay is closer to that
  //   of the Prandtl number, Kim and Jun (2025b) Eqs. (29)-(31)
  // alpha = 0 samples the state after the step itself, which succeeds
  //   unless that state is unphysical; then the diffusion is isotropic
  //   with T~ = max(T_tr + dT, 0) and the stress is not kept

  double a20 = alpha*alpha;
  if (b2 <= SMALL) {
    a20 = 1.0 - SMALL;
    alpha = (alpha < 0.0) ? -sqrt(a20) : sqrt(a20);
  }
  if (!usp_trial(s,rr,dtemp,ta,tb,b2,beta,a20)) {
    if (usp_trial(s,rr,dtemp,ta,tb,b2,beta,0.0)) {
      double lo = 0.0, hi = a20;
      for (int ib = 0; ib < 20; ib++) {
        double mid = 0.5*(lo+hi);
        if (usp_trial(s,rr,dtemp,ta,tb,b2,beta,mid)) lo = mid;
        else hi = mid;
      }
      usp_trial(s,rr,dtemp,ta,tb,b2,beta,lo);
      double a1 = sqrt(lo), a2 = -a1;
      double pr1 = r0*(1.0-a1*a1*a1) / (dt*(1.0+a1*a1*a1));
      double pr2 = r0*(1.0-a2*a2*a2) / (dt*(1.0+a2*a2*a2));
      alpha = (fabs(pr1-prandtl) <= fabs(pr2-prandtl)) ? a1 : a2;
    } else {
      alpha = 0.0;
      b2 = 1.0;
      beta = rr;
      s.ttil = MAX(s.ttr + dtemp,0.0);
      double rt = s.rgas*s.ttil;
      s.lam[0] = s.lam[1] = s.lam[2] = rt;
      s.lam[3] = s.lam[4] = s.lam[5] = 0.0;
      s.chol[0] = s.chol[2] = s.chol[5] = sqrt(rt);
      s.chol[1] = s.chol[3] = s.chol[4] = 0.0;
    }
  }

  s.beta = beta;
  s.alpha = alpha;
  s.b2 = b2;
  s.tau = s.taui = r0*(1.0-beta);

  mix_internal(s,alpha,b2,s.tau);
  s.nlflag = 0;
}

/* ----------------------------------------------------------------------
   trial of mix_coeffs_usp() for alpha^2 = A2 of species S: sets B2 =
     1 - A2, BETA = (RR - A2)/B2, ttil = T_tr + DTEMP/B2, lam = R T~ delta
     + (BETA*TA + TB)/rho and chol
   returns 1 if T~ >= 0 and lam is positive definite, else 0
------------------------------------------------------------------------- */

int CollideFP::usp_trial(MixSpecies &s, double rr, double dtemp,
                         double *ta, double *tb, double &b2, double &beta,
                         double a2)
{
  b2 = 1.0 - a2;
  beta = (rr - a2)/b2;
  s.ttil = s.ttr + dtemp/b2;
  if (s.ttil < 0.0) return 0;
  double rt = s.rgas*s.ttil;
  for (int k = 0; k < 6; k++) s.lam[k] = (beta*ta[k] + tb[k])/s.rho;
  for (int k = 0; k < 3; k++) s.lam[k] += rt;
  return cholesky3(s.lam,s.chol);
}

/* ----------------------------------------------------------------------
   internal relaxation of species S over the step: k T~_rot, q_vib, the
     decay factors arot, brot of rotation, b2vib and tauvupd of vibration,
     and the expected means erotexp, levexp from the exchange derot, dlev
     of mix_production(), for an update with decay factor A, B2 = b^2 and
     relaxation time TAU of the translational mode, for scheme first
     those of taui
------------------------------------------------------------------------- */

void CollideFP::mix_internal(MixSpecies &s, double a, double b2, double tau)
{
  double dt = update->dt;

  // internal relaxation temperatures e(T^rel) = e + de/b2, so that the
  //   relaxation of the Milstein and Gillespie updates over the step moves
  //   the mean by the exchange de of mix_production(), as Kim and Jun (2025b)
  //   Eqs. (23), (26) for one species
  // positivity: a mode that loses more than b2 e, for which e(T^rel) = 0,
  //   takes e(T^rel) = 0 and the larger b2 = -de/e that makes its change,
  //   with the relaxation time tau = -2 dt / ln(1 - b2) of the
  //   vibrational update, as the decay factor of mix_coeffs_usp(); the
  //   positivity fix of Kim and Jun (2025a) Eq. (123) drops the exchange
  //   instead, which keeps a mode whose relaxation is much faster than
  //   the translational one, as the rotation of a heavy species in a
  //   light gas, from releasing the energy of Q in mix_production();
  //   SPARTA's own choice; mix_correct() takes up a loss beyond e
  // expected means after the step e + de, in place of Kim and Jun (2025a)
  //   Eqs. (111)-(112), (114)-(115)

  s.ktrot = 0.0;
  s.erotexp = s.erot;
  s.arot = a;
  s.brot = sqrt(MAX(b2,0.0));
  if (s.xirot) {
    double de = s.derot, erel = s.erot;
    if (s.erot > 0.0 && de < -b2*s.erot) {
      double b2r = MIN(-de/s.erot,1.0);
      de = -b2r*s.erot;
      erel = 0.0;
      s.arot = sqrt(1.0-b2r);
      s.brot = sqrt(b2r);
    } else if (b2 > SMALL) {
      de = MAX(de,-s.erot);
      erel = MAX(s.erot + de/b2,0.0);
    } else de = 0.0;
    s.ktrot = 2.0*erel/s.xirot;
    s.erotexp = s.erot + de;
  }
  s.qvib = 0.0;
  s.levexp = s.lev;
  s.b2vib = b2;
  s.tauvupd = tau;
  if (s.vibflag) {
    double dl = s.dlev, lrel = s.lev;
    if (s.lev > 0.0 && dl < -b2*s.lev) {
      double b2v = MIN(-dl/s.lev,1.0);
      dl = -b2v*s.lev;
      lrel = 0.0;
      s.b2vib = b2v;
      s.tauvupd = -2.0*dt/log1p(-MIN(b2v,1.0-SMALL));
    } else if (b2 > SMALL) {
      dl = MAX(dl,-s.lev);
      lrel = MAX(s.lev + dl/b2,0.0);
    } else dl = 0.0;
    s.qvib = lrel/(1.0+lrel);
    s.levexp = s.lev + dl;
  }
}

/* ----------------------------------------------------------------------
   stochastic update of all particles of cell Icell with the coefficients
     of each species in mcoef, Kim and Jun (2025a) Sec. V.A
   drift towards vmix + unew, diffusion with chol, decay factors a, b, fn
     and the nonlinear drift chi, gam if set
   with random interpolation, a particle uses the coefficients of its
     species in the cell containing its pseudo-moved position, as
     Kim and Jun (2024b) Eqs. (20)-(21) do for a single species, and
     those of its own cell if that cell has no coefficients or fewer
     particles of its species than MAX(2,MIN(nmin,np)), np those of its
     species in its own cell, so that a trace species does not take the
     moments of a few particles of another cell; with ESFPM+ the
     nonlinear drift is centred on the means of the cell whose
     coefficients are used; this extension to mixtures is SPARTA's own, not
     part of Kim and Jun (2024b) or (2025a)
   with polynomial interpolation, a particle uses the mean velocities of
     its species before and after the step, tau D_ij, k T~_rot and q_vib
     reconstructed at its position by poly_eval_mix(), Kim, Kim and Jun
     (2024), and the other coefficients of its own cell; this
     extension to mixtures is SPARTA's own
   eold = translational energy relative to vmix, rotational and
     vibrational energy of the cell before the update
   sets etrexp of each species, its expected translational energy
     relative to vmix after the update
------------------------------------------------------------------------- */

void CollideFP::mix_advance(int icell, int np, double *eold)
{
  Particle::OnePart *particles = particle->particles;
  double boltz = update->boltz;
  double dt = update->dt;

  int **vibmode = NULL;
  if (vibstyle == DISCRETE && index_vibmode >= 0)
    vibmode = particle->eiarray[particle->ewhich[index_vibmode]];

  double etrold = 0.0, erotold = 0.0, evibold = 0.0;
  double *cown = mcoef[icell];
  double wt[125];

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    if (s.np == 0) continue;
    double kthetav = boltz*s.thetav;
    int boff = MH_N + MS_N*a;

    // with interpolation: minimum # of particles of the species in the
    //   cell whose coefficients are used

    double npmin = MAX(2,MIN(nmin,s.np));
    double eexp = 0.0;

    for (int n = 0; n < s.np; n++) {
      int m = s.first + n;
      Particle::OnePart *p = &particles[fplist[m]];
      double *v = p->v;
      double co[3] = {v[0]-vmix[0], v[1]-vmix[1], v[2]-vmix[2]};
      etrold += 0.5*s.mass*(co[0]*co[0] + co[1]*co[1] + co[2]*co[2]);
      erot_old[m] = p->erot;
      evib_old[m] = p->evib;
      lev_old[m] = s.vibflag ?
        static_cast<int> (floor(p->evib/kthetav + 0.5)) : 0;
      erotold += p->erot;
      evibold += p->evib;

      // coefficients of the own or the interpolation cell
      // with polynomial interpolation, the mean velocity of the species
      //   before and after the step, tau D_ij and the relaxation targets
      //   k T~_rot and q_vib at the particle position from
      //   poly_eval_mix(), the other coefficients of the own cell, as
      //   for a single species; the own cell's values if a stencil cell
      //   has fewer than npmin particles of the species, the velocity
      //   ones also if tau D_ij is not positive definite, a target also
      //   if it is negative or the own cell's is 0, as when
      //   mix_internal() drains the mode with enlarged decay factors of
      //   the own cell; SPARTA's own choices

      double *c = cown;
      if (interp == RANDOM) {
        int jcell = target_cell(icell,p->x);
        if (jcell >= 0 && jcell != icell && coefvalid[jcell] &&
            mcoef[jcell][boff+MS_NP] >= npmin) c = mcoef[jcell];
      }
      double *b = &c[boff];
      double ea = b[MS_A], eb = b[MS_B], fn = b[MS_FN];
      double *vm = &c[MH_VX];
      double *r1 = &b[MS_R1];
      double *unew = &b[MS_UNEW];
      double ch[3] = {v[0]-vm[0], v[1]-vm[1], v[2]-vm[2]};

      // val = reconstructed mean velocity of the species before and
      //   after the step, tau D_ij, k T~_rot and q_vib, lpoly the
      //   Cholesky factor of tau D_ij

      double val[14], lpoly[6];
      double *l = &b[MS_CHOL];
      double ktr = b[MS_KTROT], q = b[MS_QVIB];
      int usepoly = 0;
      if (interp == POLY && poly_weights(icell,p->x,wt) &&
          poly_eval_mix(icell,boff,wt,npmin,val)) {
        if (b[MS_KTROT] > 0.0 && val[12] >= 0.0) ktr = val[12];
        if (b[MS_QVIB] > 0.0 && val[13] >= 0.0) q = val[13];
        if (cholesky3(&val[6],lpoly)) {
          usepoly = 1;
          l = lpoly;
        }
      }

      // velocity, Hepp's scheme, Kim and Jun (2025a) Eq. (108), or for
      //   scheme usp Kim and Jun (2025b) Eq. (14) with the alpha of
      //   mix_coeffs_usp()
      // nonlinear drift N_i of Kim and Jun (2025a) Eq. (99) at the old
      //   velocity

      double nl[3] = {0.0,0.0,0.0};
      if (b[MS_NL] > 0.0) {
        double *chi = &b[MS_CHI];
        double *gam = &b[MS_GAM];
        double dc[3] = {ch[0]-r1[0], ch[1]-r1[1], ch[2]-r1[2]};
        double ds = ch[0]*ch[0] + ch[1]*ch[1] + ch[2]*ch[2] - b[MS_C2];
        for (int i = 0; i < 3; i++)
          nl[i] = chi[SYM[i][0]]*dc[0] + chi[SYM[i][1]]*dc[1] +
            chi[SYM[i][2]]*dc[2] + gam[i]*ds;
      }
      double g0 = random->gaussian();
      double g1 = random->gaussian();
      double g2 = random->gaussian();
      double vd[3];
      if (usepoly)
        for (int i = 0; i < 3; i++)
          vd[i] = val[3+i] + ea*(v[i]-val[i]) + fn*nl[i];
      else
        for (int i = 0; i < 3; i++)
          vd[i] = vm[i] + unew[i] + ea*(ch[i]-r1[i]) + fn*nl[i];
      v[0] = vd[0] + eb*(l[0]*g0);
      v[1] = vd[1] + eb*(l[1]*g0 + l[2]*g1);
      v[2] = vd[2] + eb*(l[3]*g0 + l[4]*g1 + l[5]*g2);

      // expected translational energy after the update, relative to
      //   vmix of the own cell, for mix_correct()

      double dd = 0.0, ll = 0.0;
      for (int i = 0; i < 3; i++) dd += (vd[i]-vmix[i])*(vd[i]-vmix[i]);
      for (int k = 0; k < 6; k++) ll += l[k]*l[k];
      eexp += 0.5*s.mass*(dd + eb*eb*ll);

      // rotational energy, Milstein scheme, Kim and Jun (2025a) Eq. (110)

      if (s.xirot) {
        ktr = MAX(ktr,0.0);
        double g = random->gaussian();
        double ar = b[MS_AROT], br = b[MS_BROT];
        double r = sqrt(MAX(p->erot,0.0))*ar + sqrt(0.5*ktr)*br*g;
        p->erot = 0.5*(s.xirot-1)*ktr*br*br + r*r;
      }

      // vibrational level, Gillespie's direct method, Kim and Jun (2025a)
      //   Sec. V.A with the rates of Kim and Jun (2025a) Eqs. (69), (82),
      //   or the relaxation time of mix_internal() for a mode at its
      //   limit, or for scheme usp the tau-leaping of a single species

      if (s.vibflag) {
        int lev;
        if (scheme == USP)
          lev = vib_tauleap(lev_old[m],q,b[MS_B2VIB],b[MS_TAUVIB]);
        else lev = vib_ssa(lev_old[m],q,b[MS_TAUVIB],dt);
        p->evib = lev*kthetav;
        if (vibmode) vibmode[fplist[m]][0] = lev;
      }
    }
    s.etrexp = eexp;
  }

  eold[0] = etrold;
  eold[1] = erotold;
  eold[2] = evibold;
}

/* ----------------------------------------------------------------------
   conservative correction of the cell after mix_advance(), Kim and Jun (2025a)
     Sec. V.B, preceded by a correction of the translational energy of
     each species to etrexp of mix_advance()
   eold = energies before the update, from mix_advance()
------------------------------------------------------------------------- */

void CollideFP::mix_correct(int np, double *eold)
{
  Particle::OnePart *particles = particle->particles;
  Particle::Species *species = particle->species;
  double boltz = update->boltz;

  double etrold = eold[0], erotold = eold[1], evibold = eold[2];
  int **vibmode = NULL;
  if (vibstyle == DISCRETE && index_vibmode >= 0)
    vibmode = particle->eiarray[particle->ewhich[index_vibmode]];

  // conservative correction, Kim and Jun (2025a) Sec. V.B
  // rotation: scale each species to its expected energy, Kim and Jun (2025a)
  //   Eq. (116)
  // vibration: add or remove quanta at random particles of each species
  //   until its total level is the expected one, Kim and Jun (2025a)
  //   Eqs. (117)-(118)

  double erotnew = 0.0, evibnew = 0.0;
  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    if (s.np == 0) continue;

    if (s.xirot) {
      double esum = 0.0;
      for (int n = 0; n < s.np; n++)
        esum += particles[fplist[s.first+n]].erot;
      double target = s.np*s.erotexp;
      if (esum > 0.0) {
        double f = target/esum;
        for (int n = 0; n < s.np; n++)
          particles[fplist[s.first+n]].erot *= f;
        erotnew += target;
      } else erotnew += esum;
    } else {
      for (int n = 0; n < s.np; n++)
        erotnew += particles[fplist[s.first+n]].erot;
    }

    if (s.vibflag) {
      double kthetav = boltz*s.thetav;
      int itotal = 0;
      for (int n = 0; n < s.np; n++)
        itotal += static_cast<int>
          (floor(particles[fplist[s.first+n]].evib/kthetav + 0.5));
      int itarget = static_cast<int> (s.np*s.levexp + random->uniform());
      int idelta = itarget - itotal;
      while (idelta != 0) {
        if (idelta < 0 && itotal == 0) break;
        int n = static_cast<int> (s.np*random->uniform());
        if (n >= s.np) n = s.np-1;
        Particle::OnePart *p = &particles[fplist[s.first+n]];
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
        if (vibmode) vibmode[fplist[s.first+n]][0] = lev;
      }
      evibnew += itotal*kthetav;
    } else {
      for (int n = 0; n < s.np; n++)
        evibnew += particles[fplist[s.first+n]].evib;
    }
  }

  // translation of each species: its thermal velocities, relative to
  //   its mean, are scaled so that its translational energy relative to
  //   vmix is the expected value etrexp of mix_advance(), the mean over
  //   the Gaussian increments given the old velocities
  // the increments of a species change its energy at random by a
  //   fraction of order 1/sqrt(np) per step; the correction of all
  //   species below would pass that change on to the other species,
  //   and a species that exchanges energy slowly with the others, as a
  //   heavy one with light ones, would accumulate it: its temperature
  //   would random-walk away from that of the Boltzmann production
  //   terms, and on average upwards, since the common scale factor,
  //   the square root of the ratio of the target energy to a random
  //   sum, is on average larger than at the mean of that sum; the
  //   more so for fewer particles per cell; so each species keeps its
  //   own energy, as each of its internal modes above
  // SPARTA's own addition to the correction of Kim and Jun (2025a)
  //   Sec. V.B, which then takes up the rest: the internal energy
  //   release and the change of the mixture momentum

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    if (s.np < 2) continue;
    double vbar[3] = {0.0,0.0,0.0};
    for (int n = 0; n < s.np; n++) {
      double *v = particles[fplist[s.first+n]].v;
      vbar[0] += v[0];
      vbar[1] += v[1];
      vbar[2] += v[2];
    }
    for (int i = 0; i < 3; i++) vbar[i] /= s.np;
    double eth = 0.0;
    for (int n = 0; n < s.np; n++) {
      double *v = particles[fplist[s.first+n]].v;
      double dx = v[0]-vbar[0], dy = v[1]-vbar[1], dz = v[2]-vbar[2];
      eth += 0.5*s.mass*(dx*dx + dy*dy + dz*dz);
    }
    double dvx = vbar[0]-vmix[0], dvy = vbar[1]-vmix[1],
      dvz = vbar[2]-vmix[2];
    double target = s.etrexp -
      0.5*s.np*s.mass*(dvx*dvx + dvy*dvy + dvz*dvz);
    if (target <= 0.0 || eth <= 0.0) continue;
    double f = sqrt(target/eth);
    for (int n = 0; n < s.np; n++) {
      double *v = particles[fplist[s.first+n]].v;
      for (int i = 0; i < 3; i++) v[i] = vbar[i] + f*(v[i]-vbar[i]);
    }
  }

  // translation: shift to the old mixture velocity and scale the
  //   velocities relative to it so that the total energy is conserved,
  //   Kim and Jun (2025a) Eqs. (113), (119)
  // if the internal modes took more energy than the translational mode
  //   holds, or there is no thermal motion to take their change, undo
  //   their change in this cell

  double mv[3] = {0.0,0.0,0.0}, mtot = 0.0;
  for (int m = 0; m < np; m++) {
    Particle::OnePart *p = &particles[fplist[m]];
    double mass = species[p->ispecies].mass;
    mv[0] += mass*p->v[0];
    mv[1] += mass*p->v[1];
    mv[2] += mass*p->v[2];
    mtot += mass;
  }
  double vstar[3] = {mv[0]/mtot, mv[1]/mtot, mv[2]/mtot};
  double etrstar = 0.0;
  for (int m = 0; m < np; m++) {
    Particle::OnePart *p = &particles[fplist[m]];
    double mass = species[p->ispecies].mass;
    double dx = p->v[0]-vstar[0], dy = p->v[1]-vstar[1], dz = p->v[2]-vstar[2];
    etrstar += 0.5*mass*(dx*dx + dy*dy + dz*dz);
  }

  double etrnew = etrold + (erotold + evibold) - (erotnew + evibnew);
  if (etrnew <= 0.0 || etrstar <= 0.0) {
    for (int a = 0; a < nmix; a++) {
      MixSpecies &s = msp[a];
      for (int n = 0; n < s.np; n++) {
        int m = s.first + n;
        Particle::OnePart *p = &particles[fplist[m]];
        p->erot = erot_old[m];
        p->evib = evib_old[m];
        if (s.vibflag && vibmode) vibmode[fplist[m]][0] = lev_old[m];
      }
    }
    etrnew = etrold;
  }

  double alpha = (etrstar > 0.0) ? sqrt(etrnew/etrstar) : 1.0;
  for (int m = 0; m < np; m++) {
    double *v = particles[fplist[m]].v;
    for (int k = 0; k < 3; k++)
      v[k] = vmix[k] + alpha*(v[k]-vstar[k]);
  }
}

/* ----------------------------------------------------------------------
   nonlinear drift coefficients chi_ij (symmetric) and gamma_i of
     species S for ESFPM+, Kim and Jun (2025a) Eqs. (98)-(102)
   N_i = chi_ij (C^_j - <C^_j>) + gamma_i (C^2 - <C^2>), with particle
     means <>, so that N adds no momentum
   the 9 unknowns solve Kim and Jun (2025a) Eqs. (101)-(102):
     P_N(C^_i C^_j) = P_Boltz(C^_i C^_j) - P_ESFPM(C^_i C^_j)
     P_N(C^_i C^2)  = P_Boltz(C^_i C^2) - P_ESFPM(C^_i C^2)
   P_ESFPM from the drift and diffusion coefficients actually used,
     Kim and Jun (2025a) Eqs. (30)-(33), so that it includes the positivity
     fixes, as Kim and Jun (2025a) Sec. V.E prescribes for ESFPM+
   s.nlflag = 1 if the system is solved and the drift kept; nl_solve()
     then lowers s.lam and s.chol by the second order of the drift
   a species whose tau mix_coeffs_es() lowered for its cooling keeps the
     ESFPM update, as one of small decay factor in mix_nonlinear_usp()
------------------------------------------------------------------------- */

void CollideFP::mix_nonlinear(MixSpecies &s)
{
  if (s.lowflag) return;
  double rho = s.rho;
  double tau = s.tau;
  double dt = update->dt;
  double *u = s.r1;

  // p^_ij = rho <C^_i C^_j>, q^_i from <C^_i C^2> = 2 q^_i / rho

  double ph[6];
  for (int k = 0; k < 6; k++) ph[k] = rho*s.r2[k];
  double phkk = ph[0] + ph[1] + ph[2];
  double qh[3];
  for (int i = 0; i < 3; i++)
    qh[i] = 0.5*rho*(s.r3[i][0][0] + s.r3[i][1][1] + s.r3[i][2][2]);
  // D_ij = lam_ij / tau, Kim and Jun (2025a) Eq. (66)

  double d[6];
  for (int k = 0; k < 6; k++) d[k] = s.lam[k]/tau;
  double dkk = d[0] + d[1] + d[2];

  // right-hand sides: Boltzmann minus ESFPM production terms
  // P_ESFPM(C^_i C^_j) = <A_i C^_j + A_j C^_i> + 2 rho D_ij,
  //   Kim and Jun (2025a) Eqs. (31)-(32), with A of Kim and Jun (2025a)
  //   Eq. (65)
  // P_ESFPM(C^_i C^2) = <A_i C^2> + 2 <A_j C^_i C^_j>
  //   + 2 rho u^_i D_jj + 4 rho u^_j D_ij, Kim and Jun (2025a) Eq. (33)
  // P_Boltz(C^_i C^_j) = traceless Kim and Jun (2025a) Eq. (49)
  //   + delta_ij/3 Eq. (48)
  // the diffusion velocity part rho (K_i u^_j + K_j u^_i) of P_ESFPM is
  //   taken as rho duu, the change of the update over the step, as in
  //   ttil and sigt of mix_coeffs_es()
  // the trace of the right-hand side is removed, so that the drift adds
  //   no energy: T~_tr already gives the species its change of T_tr over
  //   the step for any tau, while ptr and duu are per dte of tau0, so
  //   that the trace vanishes by itself only for tau = tau0
  // the heat flux rows keep K = (u^(n+1) - u^)/dt, as set in
  //   mix_production() in place of P(C^_i)/rho of Kim and Jun (2025a)
  //   Eq. (70); SPARTA's own choice

  double rhs[9];
  for (int i = 0; i < 3; i++)
    for (int j = i; j < 3; j++) {
      int k = SYM[i][j];
      double pe = -2.0/tau*(ph[k] - rho*u[i]*u[j]) +
        rho*s.duu[k] + 2.0*rho*d[k];
      double pb = s.psig[k] + ((i == j) ? s.ptr/3.0 : 0.0);
      rhs[k] = pb - pe;
    }
  double tr3 = (rhs[0] + rhs[1] + rhs[2])/3.0;
  for (int k = 0; k < 3; k++) rhs[k] -= tr3;

  // the heat flux rows are moments about vmix, to which a trace 3 tr3 of
  //   the rows above adds 2 u_j tr3 delta_ij + 3 u_i tr3 = 5 u_i tr3

  for (int i = 0; i < 3; i++) {
    double pe = -6.0*qh[i]/tau + phkk*(s.kvel[i] + u[i]/tau);
    for (int j = 0; j < 3; j++)
      pe += 2.0*ph[SYM[i][j]]*(s.kvel[j] + u[j]/tau) +
        4.0*rho*u[j]*d[SYM[i][j]];
    pe += 2.0*rho*u[i]*dkk;
    rhs[6+i] = s.pheat[i] - pe - 5.0*u[i]*tr3;
  }

  // the drift changes a velocity by up to wn |N| over the step,
  //   wn = tau (1 - exp(-dt/tau)) of Kim and Jun (2025a) Eq. (108)

  nl_solve(s,rhs,-tau*expm1(-dt/tau),-expm1(-2.0*dt/tau),0);
}

/* ----------------------------------------------------------------------
   solve Kim and Jun (2025a) Eqs. (101)-(102) for the nonlinear drift
     coefficients chi, gam of species S with right-hand sides RHS
     (overwritten), for a drift of weight WN over the step and a
     diffusion of weight BB, the factor of lam in the variance that
     the update adds over the step
   a drift that is not small is dropped, or with CLIP = 1 scaled down
     to the largest allowed size
   sets s.chi, s.gam and s.nlflag = 1 if solved and kept, and lowers
     s.lam and s.chol by the second order of the drift
------------------------------------------------------------------------- */

void CollideFP::nl_solve(MixSpecies &s, double *rhs, double wn,
                         double bb, int clip)
{
  if (bb <= SMALL) return;

  double rho = s.rho;
  double *u = s.r1;

  // covariances of the particle velocities
  // cv[jk] = cov(C^_j,C^_k), cq[j] = cov(C^2,C^_j), vq = var(C^2)
  // t3[k][i][j] = cov(C^_k, C^_i C^_j), w[ij] = cov(C^2, C^_i C^_j)

  double cv[6], cq[3], w[6], t3[3][3][3];
  for (int j = 0; j < 3; j++)
    for (int k = j; k < 3; k++)
      cv[SYM[j][k]] = s.r2[SYM[j][k]] - u[j]*u[k];
  for (int j = 0; j < 3; j++)
    cq[j] = s.r3[j][0][0] + s.r3[j][1][1] + s.r3[j][2][2] - s.c2avg*u[j];
  double vq = s.r4[0] + s.r4[1] + s.r4[2] - s.c2avg*s.c2avg;
  for (int k = 0; k < 6; k++) w[k] = s.r4[k] - s.c2avg*s.r2[k];
  for (int k = 0; k < 3; k++)
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        t3[k][i][j] = s.r3[k][i][j] - u[k]*s.r2[SYM[i][j]];

  // matrix of the linear map x = (chi xx,yy,zz,xy,xz,yz, gamma x,y,z)
  //   -> left-hand sides of Kim and Jun (2025a) Eqs. (101)-(102), column by
  //   column
  // <N_i C^_j f> = rho (chi_ik cv_kj + gamma_i cq_j)
  // <N_i C^2 f> = rho (chi_ik cq_k + gamma_i vq)
  // <N_j C^_i C^_j f> = rho sum_j (chi_jk t3_kij + gamma_j w_ij)

  double mat[81];
  for (int col = 0; col < 9; col++) {
    double chi[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    double gam[3] = {0.0,0.0,0.0};
    if (col < 6) {
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          if (SYM[i][j] == col) chi[i][j] = 1.0;
    } else gam[col-6] = 1.0;

    double en[3][3];
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        double sum = gam[i]*cq[j];
        for (int k = 0; k < 3; k++) sum += chi[i][k]*cv[SYM[k][j]];
        en[i][j] = sum;
      }
    for (int i = 0; i < 3; i++)
      for (int j = i; j < 3; j++)
        mat[SYM[i][j]*9 + col] = rho*(en[i][j] + en[j][i]);
    for (int i = 0; i < 3; i++) {
      double sum = gam[i]*vq;
      for (int k = 0; k < 3; k++) sum += chi[i][k]*cq[k];
      for (int j = 0; j < 3; j++) {
        sum += 2.0*gam[j]*w[SYM[i][j]];
        for (int k = 0; k < 3; k++) sum += 2.0*chi[j][k]*t3[k][i][j];
      }
      mat[(6+i)*9 + col] = rho*sum;
    }
  }

  // rows and columns scaled to unit size before the solve

  for (int row = 0; row < 9; row++) {
    double smax = 0.0;
    for (int col = 0; col < 9; col++)
      smax = MAX(smax,fabs(mat[row*9+col]));
    if (smax <= 0.0) return;
    for (int col = 0; col < 9; col++) mat[row*9+col] /= smax;
    rhs[row] /= smax;
  }

  double scale[9];
  for (int col = 0; col < 9; col++) {
    double smax = 0.0;
    for (int row = 0; row < 9; row++)
      smax = MAX(smax,fabs(mat[row*9+col]));
    if (smax <= 0.0) return;
    scale[col] = 1.0/smax;
    for (int row = 0; row < 9; row++) mat[row*9+col] *= scale[col];
  }

  double x[9];
  if (!solve_linear(9,mat,rhs,x)) return;
  for (int k = 0; k < 9; k++) {
    x[k] *= scale[k];
    if (!(fabs(x[k]) < BIG)) return;
  }

  // the drift changes a velocity by up to wn |N| over the step
  // Eqs. (101)-(102) match production rates, i.e. the linear response
  //   of the moments to N; where wn N is not small against the thermal
  //   velocity, that response is not linear and the drift would distort
  //   the distribution, so the species keeps the ESFPM model this step

  double cth = sqrt(MAX(s.c2avg - (u[0]*u[0]+u[1]*u[1]+u[2]*u[2]),0.0));
  double nchi = 0.0, ngam = 0.0;
  for (int k = 0; k < 6; k++) nchi += ((k < 3) ? 1.0 : 2.0)*x[k]*x[k];
  for (int k = 0; k < 3; k++) ngam += x[6+k]*x[6+k];
  double amp = wn*(sqrt(nchi) + sqrt(ngam)*cth);
  if (amp > NLMAX) {
    if (!clip) return;
    for (int k = 0; k < 9; k++) x[k] *= NLMAX/amp;
  }

  // second order of the drift: wn N adds wn^2 <N_i N_j> to <C^_i C^_j>
  //   over the step, which Eqs. (101)-(102) do not see; it is taken
  //   from the diffusion, lam -> lam - wn^2 <N_i N_j>/bb, so that this
  //   part changes neither the stresses nor the energy of the species;
  //   a drift that leaves lam not positive definite is halved until it
  //   does, or dropped
  // the gain wn^2 <N^2>/2 per unit mass would otherwise go to
  //   mix_correct(), which shares it among all species, so that a
  //   species whose drift is large would heat the others
  // SPARTA's own addition to the ESFPM+ model of
  //   Kim and Jun (2025a) Eqs. (98)-(102)
  // <N_i N_j> = chi_ik chi_jl cv_kl + chi_ik gam_j cq_k
  //   + gam_i chi_jl cq_l + gam_i gam_j vq

  double chi[3][3];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) chi[i][j] = x[SYM[i][j]];
  double nn[6];
  for (int i = 0; i < 3; i++)
    for (int j = i; j < 3; j++) {
      double sum = x[6+i]*x[6+j]*vq;
      for (int k = 0; k < 3; k++) {
        sum += chi[i][k]*x[6+j]*cq[k] + x[6+i]*chi[j][k]*cq[k];
        for (int l = 0; l < 3; l++)
          sum += chi[i][k]*chi[j][l]*cv[SYM[k][l]];
      }
      nn[SYM[i][j]] = sum;
    }

  double lam[6],chol[6];
  double f = 1.0;
  int ok = 0;
  for (int itry = 0; itry < 6; itry++, f *= 0.5) {
    double c = f*f*wn*wn/bb;
    for (int k = 0; k < 6; k++) lam[k] = s.lam[k] - c*nn[k];
    if (cholesky3(lam,chol)) {
      ok = 1;
      break;
    }
  }
  if (!ok) return;

  for (int k = 0; k < 6; k++) {
    s.lam[k] = lam[k];
    s.chol[k] = chol[k];
  }
  for (int k = 0; k < 6; k++) s.chi[k] = f*x[k];
  for (int k = 0; k < 3; k++) s.gam[k] = f*x[6+k];
  s.nlflag = 1;
}

/* ----------------------------------------------------------------------
   solve the N x N system A x = b by Gaussian elimination with partial
     pivoting, A row-major, A and b are overwritten
   return 0 if A is singular to working precision
------------------------------------------------------------------------- */

int CollideFP::solve_linear(int n, double *a, double *b, double *x)
{
  double amax = 0.0;
  for (int k = 0; k < n*n; k++) amax = MAX(amax,fabs(a[k]));
  if (amax <= 0.0) return 0;
  double tiny = 1.0e-10*amax;

  for (int k = 0; k < n; k++) {
    int piv = k;
    for (int i = k+1; i < n; i++)
      if (fabs(a[i*n+k]) > fabs(a[piv*n+k])) piv = i;
    if (fabs(a[piv*n+k]) <= tiny) return 0;
    if (piv != k) {
      for (int j = 0; j < n; j++) {
        double t = a[k*n+j];
        a[k*n+j] = a[piv*n+j];
        a[piv*n+j] = t;
      }
      double t = b[k];
      b[k] = b[piv];
      b[piv] = t;
    }
    for (int i = k+1; i < n; i++) {
      double f = a[i*n+k]/a[k*n+k];
      for (int j = k; j < n; j++) a[i*n+j] -= f*a[k*n+j];
      b[i] -= f*b[k];
    }
  }
  for (int i = n-1; i >= 0; i--) {
    double sum = b[i];
    for (int j = i+1; j < n; j++) sum -= a[i*n+j]*x[j];
    x[i] = sum/a[i*n+i];
  }
  return 1;
}
