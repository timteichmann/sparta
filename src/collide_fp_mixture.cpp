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
#include "random_xoshiro.h"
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
#define NLMIN 10     // fewest particles of a species for ESFPM+ drift of
                     //   scheme first
#define F3MIN 0.2    // least f3, for 2 or 3 particles
#define STRAINMAX 0.25   // same as collide_fp.cpp
#define ATOL 1.0e-3      // same as collide_fp.cpp
#define FSMAX 2.0        // largest heating by a scaling of the velocities
#define GDMIN 4          // usp_drift(): fewest particles of the species
#define GDMAX 0.1        //   largest drift per thermal velocity
#define MAPMIN 0.25      // usp_map(): smallest alpha^2 and energy ratio
#define MAPNOISE 0.9     //   anisotropy of the noise relative to its bound
#define MAPMAX 2.0       //   largest stretch of the velocities
#define NLMAX 0.2    // largest relative velocity change by the drift

// symmetric 3x3 storage: xx,yy,zz,xy,xz,yz

static const int SYM[3][3] = {{0,3,4},{3,1,5},{4,5,2}};
static const int IX[6] = {0,1,2,0,0,1};
static const int JX[6] = {0,1,2,1,2,2};

/* ----------------------------------------------------------------------
   constants of the pairs of mixture species in mixpair
------------------------------------------------------------------------- */

void CollideFP::mix_init()
{
  Particle::Species *species = particle->species;
  double boltz = update->boltz;

  for (int a = 0; a < nmix; a++)
    for (int b = 0; b < nmix; b++) {
      int isp = mixture->species[a];
      int jsp = mixture->species[b];
      Params &pp = params[isp][jsp];
      MixPair &mp = mixpair[a][b];
      double ma = species[isp].mass, mb = species[jsp].mass;
      double om = pp.omega;
      double mt = mb/ma;
      double muf = mb/(ma+mb);
      double mufba = ma/(ma+mb);

      mp.omega = om;
      mp.tref = pp.tref;
      mp.mt = mt;
      mp.muf = muf;
      mp.mufba = mufba;
      mp.mr1 = ma/mb - 1.0;
      mp.nuref = 2.0*pp.diam*pp.diam *
        sqrt(2.0*MY_PI*boltz*pp.tref*(ma+mb)/(ma*mb));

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

      double muref = 5.0*(pp.alpha+1.0)*(pp.alpha+2.0) /
        (4.0*pp.alpha*(5.0-2.0*om)*(7.0-2.0*om)) *
        sqrt(ma*boltz*pp.tref/MY_PI * pow(1.0+mt,5.0)/(32.0*mt*mt*mt)) /
        (pp.diam*pp.diam);
      mp.pmu = 0.5*boltz/muref;

      double g = 1.0/(3.5-om);         // Gamma(7/2-om) / Gamma(9/2-om)
      double h1 = 3.0*g;
      double h2 = 6.0 - 15.0*g;
      double h3 = 7.5*g - 1.5;
      double h4 = -(10.0*mufba*(7.5*g-3.0) +
                    4.0*muf*(11.5 - 22.5*g - 3.0*(4.5-om))) /
        (5.0+27.0*muf);
      double h5 = (15.0*mufba*g + 6.0*muf)/(5.0+muf);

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
      // factors of the terms of mix_production(), per nu(ab)

      double kap = (pp.alpha+2.0)/(3.0*pp.alpha);
      double eg = 5.0*g - 2.0;
      mp.fric = 5.0/(12.0*muf)*kap*h1;
      mp.kheat = kap*h2/(24.0*muf);
      mp.texch = 2.5*kap*h1/(3.0*mt);
      mp.tdmat = 5.0/6.0*kap*h1*mp.mr1*ma/(3.0*boltz);
      mp.s0 = kap*5.0/6.0*h1*mp.mr1;
      mp.sa = 0.5*(kap-1.0) + kap*h3/3.0;
      mp.sd = kap*eg/(4.0*muf);
      mp.h0 = kap*2.5*h1*mp.mr1;
      mp.hb = kap*(5.0+27.0*muf)/12.0*h4 + 4.0/3.0*(kap-1.0)*muf;
      mp.hu = kap*(25.0+5.0*muf)/6.0*h5;
      mp.dha = kap*eg*(32.0*muf-27.0)/(8.0*muf) - eg/(3.0*g);
      mp.dhb = -kap*eg*(32.0*muf-5.0)/(8.0*muf) + eg/(3.0*g);
      mp.dua = -kap*25.0*g*(4.0*muf-3.0)/(4.0*muf) + 10.0/3.0;
      mp.dub = kap*25.0*g*(4.0*muf-1.0)/(4.0*muf) - 10.0/3.0;
      mp.dq = 1.0/(16.0*muf);
      mp.cqh = -3.0*kap*eg*(7.0*g-2.0)/g;
      mp.cqu = -30.0*kap*eg;
    }
}

/* ----------------------------------------------------------------------
   particles of cell Icell sorted by mixture species into fplist, their
     velocities, internal energies and vibrational levels in pv, erot_old,
     evib_old, lev_old, as cell_gather() for one species,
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
    double sum[3] = {0.0,0.0,0.0};
    for (int i = 0; i < s.np; i++) {
      int m = s.first+i;
      Particle::OnePart *p = &particles[fplist[m]];
      pv[0][m] = p->v[0];
      pv[1][m] = p->v[1];
      pv[2][m] = p->v[2];
      erot_old[m] = p->erot;
      evib_old[m] = p->evib;
      sum[0] += p->v[0];
      sum[1] += p->v[1];
      sum[2] += p->v[2];
    }
    for (int d = 0; d < 3; d++) mv[d] += s.mass*sum[d];
    mtot += s.np*s.mass;
    if (s.vibflag) {
      double fac = 1.0/(boltz*s.thetav);
      for (int m = s.first; m < s.first+s.np; m++)
        lev_old[m] = static_cast<int> (evib_old[m]*fac + 0.5);
    }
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
  double boltz = update->boltz;

  mix_sort(icell,np);

  // particle means of C^ products up to 4th order, per species
  // r3 is accumulated for i <= j <= k, r4[ij] = <C^2 C^_i C^_j>

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    double sum[25];
    mix_sums(s.first,s.np,sum);
    double *s1 = &sum[0], *s2 = &sum[3], *s3 = &sum[9], *s4 = &sum[19];
    double serot = 0.0;
    bigint slev = 0;
    for (int m = s.first; m < s.first+s.np; m++) serot += erot_old[m];
    if (s.vibflag)
      for (int m = s.first; m < s.first+s.np; m++) slev += lev_old[m];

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

  // finite number of particles, for scheme usp, SPARTA's own, see
  //   mix_production()
  // hn = 1/N of the species, qm = m / (sum_b N_b m_b), the share of one of
  //   its particles in the mass of the cell
  // for N particles that are independent samples of the gas, the second
  //   moments about vmix are 1 - qm of those of the gas, the third ones
  //   f3 = (1-qm)^3 - (N-1) qm^3, bounded since it is 0 for 2 particles

  double mcell = 0.0;
  for (int a = 0; a < nmix; a++) mcell += msp[a].np*msp[a].mass;
  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    s.hn = s.qm = 0.0;
    s.f3 = 1.0;
    if (scheme != USP || s.np == 0) continue;
    s.hn = 1.0/s.np;
    s.qm = s.mass/mcell;
    double p = 1.0 - s.qm;
    s.f3 = MAX(p*p*p - (s.np-1)*s.qm*s.qm*s.qm,F3MIN);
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

  // powlast = temperature factor of the last pair, often that of the next

  double omlast = -1.0, treflast = -1.0, powlast = 0.0;
  double rate = 0.0, lambda = 0.0;
  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    double sum = 0.0;
    for (int b = 0; b < nmix; b++) {
      if (msp[b].np == 0) continue;
      MixPair &mp = mixpair[a][b];
      if (mp.omega != omlast || mp.tref != treflast) {
        omlast = mp.omega;
        treflast = mp.tref;
        powlast = pow(tsafe/mp.tref,1.0-mp.omega);
      }
      double nu = mp.nuref*msp[b].ndens*powlast;
      sum += nu;
      if (a == b) s.rateself = nu;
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
   sums over the products of the velocities C^ of the N particles from index
     FIRST on, relative to vmix:
   S[0-2] = C_i, S[3-8] = C_i C_j, S[9-18] = C_i C_j C_k with i <= j <= k,
     in the order xxx,xxy,xxz,xyy,xyz,xzz,yyy,yyz,yzz,zzz, S[19-24] =
     C^2 C_i C_j
------------------------------------------------------------------------- */

void CollideFP::mix_sums(int first, int n, double *s)
{
  double *vx = &pv[0][first], *vy = &pv[1][first], *vz = &pv[2][first];

  double t[25];
  for (int m = 0; m < 25; m++) t[m] = 0.0;

  for (int i = 0; i < n; i++) {
    double x = vx[i]-vmix[0], y = vy[i]-vmix[1], z = vz[i]-vmix[2];
    double xx = x*x, yy = y*y, zz = z*z;
    double xy = x*y, xz = x*z, yz = y*z;
    double c2 = xx + yy + zz;
    t[0] += x; t[1] += y; t[2] += z;
    t[3] += xx; t[4] += yy; t[5] += zz;
    t[6] += xy; t[7] += xz; t[8] += yz;
    t[9] += xx*x; t[10] += xx*y; t[11] += xx*z;
    t[12] += yy*x; t[13] += xy*z; t[14] += zz*x;
    t[15] += yy*y; t[16] += yy*z; t[17] += zz*y; t[18] += zz*z;
    t[19] += c2*xx; t[20] += c2*yy; t[21] += c2*zz;
    t[22] += c2*xy; t[23] += c2*xz; t[24] += c2*yz;
  }

  for (int m = 0; m < 25; m++) s[m] = t[m];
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

void CollideFP::mix_update(int icell)
{
  mix_coeffs(icell);
  mix_step(icell);
}

/* ----------------------------------------------------------------------
   coefficients of all species of cell Icell, with the moments of
     mix_moments(), stored in mcoef[icell]
------------------------------------------------------------------------- */

void CollideFP::mix_coeffs(int icell)
{
  mix_production(icell);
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
    double *t = &c[mghost + MT_N*a];
    for (int k = 0; k < MT_N; k++) t[k] = 0.0;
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
    t[MT_EROT] = s.erotexp;
    t[MT_LEV] = s.levexp;
    if (scheme == USP) {
      t[MT_LEVRAN] = s.levran;
      t[MT_LEVVAR] = s.levvar;
      t[MT_ERAN] = s.eran;
      for (int i = 0; i < 3; i++) t[MT_URAN+i] = s.uran[i];
      for (int k = 0; k < 9; k++) t[MT_EM+k] = s.em[k];
      for (int i = 0; i < 3; i++) t[MT_U+i] = s.r1[i];
      for (int i = 0; i < 3; i++) t[MT_GD+i] = s.gd[i];
      t[MT_C2] = 3.0*s.rgas*s.ttr;
      t[MT_ESTR] = s.estr;
    }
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
    double *t = &c[mghost + MT_N*a];
    msp[a].erotexp = t[MT_EROT];
    msp[a].levexp = t[MT_LEV];
    if (scheme != USP) continue;
    msp[a].levran = t[MT_LEVRAN];
    msp[a].levvar = t[MT_LEVVAR];
    msp[a].eran = t[MT_ERAN];
    for (int i = 0; i < 3; i++) msp[a].uran[i] = t[MT_URAN+i];
  }
}

/* ----------------------------------------------------------------------
   stochastic update and conservative correction of cell Icell, with
     the particles sorted by mix_sort() or mix_moments() and the
     coefficients of mcoef
------------------------------------------------------------------------- */

void CollideFP::mix_step(int icell)
{
  double eold[3];
  mix_advance(icell,eold);
  mix_correct(eold);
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

void CollideFP::mix_production(int icell)
{
  Particle::Species *species = particle->species;
  double boltz = update->boltz;
  double dt = update->dt;

  double ntot = 0.0;
  for (int a = 0; a < nmix; a++)
    if (msp[a].np) ntot += msp[a].ndens;

  // collision frequencies nu(ab) = p^(ab) / mu^(ab), Kim and Jun (2025a)
  //   Eqs. (56)-(59)
  // reference viscosity mu_ref(ab): see mix_init()

  // the effective temperature is the same for a,b and b,a

  for (int a = 0; a < nmix; a++) {
    MixSpecies &sa = msp[a];
    for (int b = a; b < nmix; b++) {
      MixSpecies &sb = msp[b];
      nupair[a][b] = nupair[b][a] = 0.0;
      if (sa.np == 0 || sb.np == 0) continue;
      MixPair &mp = mixpair[a][b];
      double teff = MAX(mp.muf*sa.that + mp.mufba*sb.that,SMALL);
      double f = pow(teff/mp.tref,-mp.omega);
      nupair[a][b] = f*mp.pmu*sb.ndens*MAX(mp.mt*sa.that + sb.that,SMALL);
      if (a != b) {
        MixPair &mq = mixpair[b][a];
        nupair[b][a] = f*mq.pmu*sa.ndens*MAX(mq.mt*sb.that + sa.that,SMALL);
      }

      // N_a (N_a-1)/2 pairs of the same species collide, as in DSMC, so
      //   that their collision frequency is that of N_a - 1 particles

      if (a == b) nupair[a][b] *= 1.0 - sa.hn;
    }
  }

  // Boltzmann production terms and model coefficients per species

  // scheme usp: temperatures of the gas from those of the cell, T^_a/(1-qm)
  //   and T_mix N/(N-1), so that the exchange vanishes in the mean in
  //   equilibrium, as in cell_props() for one species

  int ncell = 0;
  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    ncell += s.np;
    s.tgas = (s.qm < 1.0) ? s.that/(1.0-s.qm) : s.that;

    // mean of the reduced heat flux of the cell relative to that of the gas:
    //   f3 is the part of <C C^2> about vmix, the rest that of the product
    //   of theta and the diffusion velocity, which are correlated
    // it is (1-h) (1-2h) for one species; bounded since that is 0 for 2
    //   particles

    double h = s.hn;
    s.fhred = 1.0/MAX(s.f3 - 5.0/3.0*h*(1.0-h)*(1.0-s.np*s.qm),0.4);
  }
  double tgasmix = (scheme == USP) ? tmix*ncell/(ncell-1.0) : tmix;
  double tsafe = MAX(tgasmix,SMALL);

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    if (s.np == 0) continue;

    // internal relaxation times, Kim and Jun (2025a), below Eq. (39):
    //   tau_rot = Z_rot tau_c, tau_vib = Z_vib tau_c
    // xi_vib for the Prandtl number of Kim and Jun (2025a) Eq. (120) at T^_tr,
    //   as in the single-species model

    double rate = 1.0/s.tauc - s.hn*s.rateself;
    s.taurot = s.xirot ? 1.0/(rate*species[s.isp].rotrel) : 0.0;
    s.tauvib = s.vibflag ? 1.0/(rate*species[s.isp].vibrel[0]) : 0.0;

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
    ctr += 1.5*boltz*s.ndens*(1.0-s.qm);

    // T_mix varies between cells and the exchange rate as T_mix^(1-omega):
    //   its mean is zero in equilibrium for the driving temperature te, see
    //   cell_props()

    double te = tsafe;
    double shape = 1.5*(ncell-1.0) + 1.0-params[s.isp][s.isp].omega;
    if (scheme == USP) te *= 1.5*(ncell-1.0)/shape;
    s.tdrive = te;
    if (s.xirot) {
      s.crot = 0.5*s.xirot*boltz;
      s.trot = s.erot/s.crot;
      s.wr = MIN(dt/(dt + 2.0*s.taurot),0.5);
    }
    if (s.vibflag) {
      s.wv = MIN(dt/(dt + 2.0*s.tauvib),0.5);
      double lev_eq,tev;
      if (scheme == USP) {
        lev_eq = vib_level_cell(te,s.thetav,shape);
        tev = tvib_from_level(lev_eq,s.thetav);
      } else {
        lev_eq = evib_level(te,s.thetav);
        tev = te;
      }
      double lt = s.lev - s.wv/(1.0-s.wv)*(lev_eq - s.lev);
      lt = MAX(lt,0.0);
      double tvt = tvib_from_level(lt,s.thetav);
      double tevsafe = MAX(tev,SMALL);
      if (fabs(tev - tvt) > SMALL*tevsafe)
        s.cvib = boltz*s.thetav*(lev_eq - lt)/(tev - tvt);
      else s.cvib = cv_vib(tevsafe,s.thetav);
      if (s.cvib < 0.0) s.cvib = cv_vib(tevsafe,s.thetav);

      // shifted by te - tev, so that the mode relaxes toward lev_eq

      s.tvib = tvib_from_level(s.lev,s.thetav);
      if (scheme == USP) s.tvib += te - tev;
    }
    ssum += 2.0*s.ndens*(s.wr*s.crot*(te - s.trot) +
                         s.wv*s.cvib*(te - s.tvib));
    wsum += s.ndens*(s.wr*s.crot + s.wv*s.cvib);
  }
  double sint = ssum/(1.0 + wsum/ctr);

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    s.derot = s.wr*s.crot*(2.0*(s.tdrive - s.trot) - sint/ctr);
    s.dlev = 0.0;
    if (s.vibflag)
      s.dlev = s.wv*s.cvib*(2.0*(s.tdrive - s.tvib) - sint/ctr) /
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

  // random part of the exchange of each mode, scheme usp
  // the fluctuations of the energies in equilibrium, of the order of
  //   k T^2 c / N, are kept if each exchange has a random part: the
  //   trapezoidal rule keeps them for any dt if a random energy of
  //   variance 2 k T^2 (c N / tau_m) dt is added to that of the mean rate
  //   c N / tau_m (T - T_m), cf. exchange_noise() for one species
  // w/(1-w) = dt/(2 tau_m); per particle of the species; SPARTA's own
  // rotvar, levvar = variances of rotran, levran, with the part of srand

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    s.eran = s.rotran = s.levran = 0.0;
    s.rotvar = s.levvar = 0.0;
    for (int i = 0; i < 3; i++) s.uran[i] = 0.0;
  }
  if (scheme == USP) {
    double srand = 0.0, svar = 0.0;
    for (int a = 0; a < nmix; a++) {
      MixSpecies &s = msp[a];
      if (s.np == 0) continue;
      if (s.wr > 0.0) {
        s.rotvar = 4.0*tsafe*tsafe*boltz*s.crot*s.hn*s.wr*(1.0-s.wr);
        s.rotran = sqrt(s.rotvar)*rng->gaussian();
        srand += s.np*s.rotran;
        svar += s.np*s.np*s.rotvar;
      }
      if (s.wv > 0.0 && s.cvib > 0.0) {
        s.levvar = 4.0*tsafe*tsafe*boltz*s.cvib*s.hn*s.wv*(1.0-s.wv);
        s.levran = sqrt(s.levvar)*rng->gaussian();
        srand += s.np*s.levran;
        svar += s.np*s.np*s.levvar;
      }
    }
    srand /= 1.0 + wsum/ctr;
    double fn = update->fnum*grid->cinfo[icell].weight /
      grid->cinfo[icell].volume;
    for (int a = 0; a < nmix; a++) {
      MixSpecies &s = msp[a];
      if (s.np == 0) continue;
      double share = fn/(ctr+wsum);
      if (s.wr > 0.0) {
        double f = s.wr*s.crot*share;
        s.rotran -= s.wr*s.crot*srand*fn/ctr;
        s.rotvar += f*f*svar - 2.0*f*s.np*s.rotvar;
      }
      if (s.wv > 0.0 && s.cvib > 0.0) {
        double f = s.wv*s.cvib*share;
        double kthetav = boltz*s.thetav;
        s.levran -= s.wv*s.cvib*srand*fn/ctr;
        s.levran /= kthetav;
        s.levvar += f*f*svar - 2.0*f*s.np*s.levvar;
        s.levvar /= kthetav*kthetav;
      }
      s.eran = -srand*s.np/ncell;
    }
  }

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
      MixPair &mp = mixpair[a][b];
      double thab = 0.5*(s.theta + t.theta);
      double dth = (thab > 0.0) ?
        (mp.mufba*s.theta - mp.muf*t.theta)/thab : 0.0;
      double rr = s.rho/t.rho;

      fric[a][b] = nu*mp.fric;
      if (thab > 0.0) {
        double f = nu*mp.kheat/thab;
        for (int i = 0; i < 3; i++)
          kheat[i] -= f*(s.fhred*s.hred[i]/s.rho - t.fhred*t.hred[i]/t.rho);
      }

      texch[a][b] = nu*mp.texch;
      tdmat[a][b] = nu*mp.tdmat;

      double ca = mp.s0 + mp.sa - mp.sd*dth;
      double cb = -rr*(mp.sa + mp.sd*dth);
      for (int k = 0; k < 6; k++) {
        double sm = nu*(ca*s.sig[k] + cb*t.sig[k]);
        smix[k] += sm;
        psig[k] -= nu*s.sig[k] + sm;
      }
      smat[a][a] += nu*(1.0 + ca);
      smat[a][b] += nu*cb;

      // heat flux as -hmat(ab) hred_b - wmat(ab) u^_b, for ESFPM+

      if (model != ESFPMPLUS) continue;
      double dq = mp.dq*dth*dth;
      double c4 = mp.hb - mp.cqh*dq;
      double c5 = mp.hu + mp.cqu*dq;
      double ha = nu*(2.0*s.prandtl + mp.h0 + c4 + dth*mp.dha);
      double hb = nu*rr*(-c4 + dth*mp.dhb);
      double wa = nu*s.rho*thab*(c5 + dth*mp.dua);
      double wb = nu*s.rho*thab*(-c5 + dth*mp.dub);
      hmat[a][a] += ha;
      hmat[a][b] += hb;
      wmat[a][a] += wa;
      wmat[a][b] += wb;
      for (int i = 0; i < 3; i++)
        pheat[i] -= ha*s.hred[i] + hb*t.hred[i] + wa*s.r1[i] + wb*t.r1[i];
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
  // right-hand sides: u^ + dt kheat with the explicit part of the friction, 3
  //   columns; for scheme usp also the random part, 3 columns, and the matrix
  //   1 - (dt-dtf) R', R' x = sum_b fric(ab) (x_a - x_b), for the matrix
  //   ustep that takes u^ to u^ after the step
  // random part uran of the diffusion velocities after the step, scheme
  //   usp: the random momentum of variance 2 k T N_a m_a fric(ab) dt that
  //   the pairs of species exchange, the same with opposite sign for both,
  //   keeps the fluctuations of the diffusion velocities in equilibrium
  //   for the trapezoidal rule, as that of the internal modes above
  // for theta > 1/2, the variance (2 theta - 1) dt^2 F S F^T is missing, F the
  //   matrix of the friction and S the covariance kT/(N_a m_a) delta_ab:
  //   F applied to one random velocity per species

  int usp = (scheme == USP);
  int nrhs = usp ? 6+nmix : 3;
  for (int a = 0; a < nmix; a++)
    for (int i = 0; i < 3; i++) {
      double r = msp[a].r1[i] + dt*msp[a].kheat[i];
      if (usp)
        for (int b = 0; b < nmix; b++)
          r -= (dt-dtf)*fric[a][b]*(msp[a].r1[i] - msp[b].r1[i]);
      multirhs[a*nrhs+i] = r;
    }

  if (usp) {
    for (int i = 0; i < 3; i++) {
      for (int a = 0; a < nmix; a++) fricrhs[a] = 0.0;
      for (int a = 0; a < nmix; a++)
        for (int b = a+1; b < nmix; b++) {
          if (fric[a][b] <= 0.0) continue;
          double p = rng->gaussian() *
            sqrt(2.0*boltz*tsafe*msp[a].np*msp[a].mass*fric[a][b]*dt);
          fricrhs[a] += p/(msp[a].np*msp[a].mass);
          fricrhs[b] -= p/(msp[b].np*msp[b].mass);
        }
      if (dtf > 0.5*dt) {
        for (int a = 0; a < nmix; a++)
          fricsol[a] = msp[a].np ? rng->gaussian() *
            sqrt((2.0*dtf-dt)*dt*boltz*tsafe/(msp[a].np*msp[a].mass)) : 0.0;
        for (int a = 0; a < nmix; a++)
          for (int b = 0; b < nmix; b++)
            fricrhs[a] -= fric[a][b]*(fricsol[a]-fricsol[b]);
      }
      for (int a = 0; a < nmix; a++) multirhs[a*nrhs+3+i] = fricrhs[a];
    }
    explicit_part(fric,dt-dtf,nrhs,&multirhs[6]);
  }

  int ok = solve_multi(nmix,nrhs,fricmat,multirhs);
  for (int a = 0; a < nmix; a++) {
    double *r = &multirhs[a*nrhs];
    for (int i = 0; i < 3; i++) {
      msp[a].unew[i] = ok ? r[i] : msp[a].r1[i];
      msp[a].kvel[i] = (msp[a].unew[i] - msp[a].r1[i])/dt;
      if (usp && ok) msp[a].uran[i] = r[3+i];
    }
    if (usp)
      for (int b = 0; b < nmix; b++)
        ustep[a*nmix+b] = ok ? r[6+b] : ((a == b) ? 1.0 : 0.0);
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

      // less its mean by the fluctuations of the diffusion velocities in
      //   equilibrium, <u^_a.u^_c> =
      //   3 k T [delta_ac/(N_a m_a) - 1/(sum_b N_b m_b)] before the step

      if (scheme == USP)
        uu -= 1.5*boltz*tsafe*(ustep[b*nmix+a]*s.hn/s.mass +
                               ustep[a*nmix+b]*t.hn/t.mass -
                               2.0*s.qm/s.mass);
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
      fricmat[a*nmix+b] = v;
    }
  }

  // right-hand sides as for the friction: T^, then for scheme usp the
  //   random part and the matrix of the explicit part, for tstep
  // random energy exchanged by the pairs of species, as the momentum above,
  //   of variance 2 k T^2 (3/2 k N_a texch(ab)) dt, and that for theta > 1/2
  //   from S = 2 T^2/(3 N_a) delta_ab

  nrhs = usp ? 2+nmix : 1;
  double dto = dt - thx*dt;
  for (int a = 0; a < nmix; a++) {
    double r = msp[a].tgas + dt*msp[a].tdiff;
    if (usp)
      for (int b = 0; b < nmix; b++)
        r -= dto*texch[a][b]*(msp[a].tgas - msp[b].tgas);
    multirhs[a*nrhs] = r;
  }
  if (usp) {
    double *trand = fricrhs;
    for (int a = 0; a < nmix; a++) trand[a] = 0.0;
    for (int a = 0; a < nmix; a++)
      for (int b = a+1; b < nmix; b++) {
        if (texch[a][b] <= 0.0) continue;
        double e = rng->gaussian()*boltz*tsafe *
          sqrt(3.0*msp[a].np*texch[a][b]*dt);
        trand[a] += e/(1.5*boltz*msp[a].np);
        trand[b] -= e/(1.5*boltz*msp[b].np);
      }
    if (thx > 0.5) {
      for (int a = 0; a < nmix; a++)
        fricsol[a] = msp[a].np ? rng->gaussian()*tsafe*dt *
          sqrt((2.0*thx-1.0)*2.0/(3.0*msp[a].np)) : 0.0;
      for (int a = 0; a < nmix; a++)
        for (int b = 0; b < nmix; b++)
          trand[a] -= texch[a][b]*(fricsol[a]-fricsol[b]);
    }
    for (int a = 0; a < nmix; a++) multirhs[a*nrhs+1] = trand[a];
    explicit_part(texch,dto,nrhs,&multirhs[2]);
  }

  ok = solve_multi(nmix,nrhs,fricmat,multirhs);
  for (int a = 0; a < nmix; a++) {
    double *r = &multirhs[a*nrhs];
    msp[a].dthat = ok ? r[0]-msp[a].tgas : 0.0;
    if (!usp) continue;
    if (ok) msp[a].eran += 1.5*boltz*msp[a].np*r[1];
    for (int b = 0; b < nmix; b++)
      tstep[a*nmix+b] = ok ? r[2+b] : ((a == b) ? 1.0 : 0.0);
  }

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    if (s.np == 0) continue;
    s.ptrmix = 3.0*s.rho*s.rgas*s.dthat/s.dte;
    s.qstep = qfrac*s.ndens;
    s.qint = s.qstep/s.dte;
    s.ptr = s.ptrmix + 2.0*s.qint;
    for (int i = 0; i < 3; i++)
      for (int j = i; j < 3; j++)
        s.duu[SYM[i][j]] = (s.unew[i]*s.unew[j] - s.r1[i]*s.r1[j])/s.dte;
  }
}

/* ----------------------------------------------------------------------
   explicit part 1 - DTO R' of a step of the exchange dx_a/dt =
     -R' x = -sum_b R(ab) (x_a - x_b), as the last nmix of NRHS columns of
     the right-hand sides, X the first of them
   the solutions are the matrix that takes the x_a to those after the step
------------------------------------------------------------------------- */

void CollideFP::explicit_part(double **rate, double dto, int nrhs, double *x)
{
  for (int i = 0; i < nmix; i++) {
    double row = 0.0;
    for (int j = 0; j < nmix; j++) {
      if (j == i) continue;
      x[i*nrhs+j] = dto*rate[i][j];
      row += rate[i][j];
    }
    x[i*nrhs+i] = 1.0 - dto*row;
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
   also sets rrvar, dmv and muv, the parts of the old stresses and third
     moments in the new state, for the finite number of particles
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

  // right-hand sides: 6 stress components, then the matrix of the old
  //   stresses, whose solutions are the columns of the matrix that takes
  //   sigma^ to sigma^'
  // sigma^/(1-qm) is the stress of the gas

  int nrhs = 6 + nmix;
  for (int a = 0; a < nmix; a++) {
    double *r = &multirhs[a*nrhs];
    for (int k = 0; k < nrhs; k++) r[k] = 0.0;
    if (msp[a].np) {
      for (int b = 0; b < nmix; b++) {
        if (msp[b].np == 0) continue;
        double v = ((a == b) ? 1.0 : 0.0) - hdt*smat[a][b];
        double f = (msp[b].qm < 1.0) ? v/(1.0-msp[b].qm) : v;
        for (int k = 0; k < 6; k++) r[k] += f*msp[b].sig[k];
        r[6+b] = v;
      }
    }
  }
  int ok = solve_multi(nmix,nrhs,fricmat,multirhs);

  // stress about vmix after the step: its change is that of the gas
  // rrvar = variance of sigma_ij/rho, i != j, that the old stresses of all
  //   species leave, relative to that in equilibrium, 3 (RT)^2/(3N-1)

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    double *r = &multirhs[a*nrhs];
    for (int k = 0; k < 6; k++) {
      s.sigtrap[k] = s.sig[k];
      if (ok && s.qm < 1.0) s.sigtrap[k] += r[k] - s.sig[k]/(1.0-s.qm);
    }
    s.rrvar = 0.0;
    if (s.np == 0) continue;
    for (int b = 0; b < nmix; b++) {
      if (msp[b].np == 0) continue;
      double f = ok ? r[6+b]*msp[b].rho*msp[b].rgas/(s.rho*s.rgas) :
        ((a == b) ? 1.0 : 0.0);
      s.rrvar += f*f*(3.0*s.np-1.0)/(3.0*msp[b].np-1.0);
    }

    // the mean velocities of N particles correlate with their energy and
    //   stress by 1/N of the third moment, of which vmix and u^_a carry a
    //   part each, relative to the third moment of the gas
    //     5/3 <x_i C^2/3> + 4/3 <x_j sig_ij>, x = vmix or u^_a
    // dmv = change over the step of the part of vmix, muv = that of u^_a
    //   after the step, relative to the one before
    // the mean velocity of species b correlates only with its own energy
    //   and stress, so that <u^_a T_c> before the step is
    //   (delta_ac - Y_c) K_c with the mass fraction Y_c and K_c the third
    //   moment over N_c, taken as that of a common temperature gradient

    double sumv = 0.0, sumu = 0.0;
    for (int b = 0; b < nmix; b++) {
      MixSpecies &t = msp[b];
      if (t.np == 0) continue;
      double k = pow(t.rgas/s.rgas,1.5)*s.np/t.np;
      double f = ok ? r[6+b]*t.rho/s.rho : ((a == b) ? 1.0 : 0.0);
      double st = 5.0*tstep[a*nmix+b]*s.rgas/t.rgas + 4.0*f;
      sumv += st*k*t.np*t.qm;
      sumu += st*k*(ustep[a*nmix+b] - t.np*t.qm);
    }
    s.dmv = sumv/(3.0*s.np) - 3.0*s.qm;
    s.muv = (s.qm*s.np < 1.0-SMALL) ? sumu/(9.0*(1.0-s.np*s.qm)) : 0.0;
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
   for a single species at rest and N >> 1 this is M' = alpha^3 M, the decay
     of the velocity update of mix_coeffs_usp()
   sets mtrapok = 0 for all species if the system is singular, which
     drops their nonlinear drift for the step
   usp_drift() gives the species this moment
   sets raq = factor of M_a by the old M_a alone
   SPARTA's own extension of Kim and Jun (2025b) Sec. 3.1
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

  // raq = factor of the third moment of the species by its own old one, for
  //   the decay factor alpha of mix_coeffs_usp()

  double *x = &multirhs[0];
  for (int k = 0; k < nmix*nmix; k++) {
    fricwork[k] = fricmat[k];
    x[k] = ((k % (nmix+1)) ? 0.0 : 2.0) - fricmat[k];
  }
  int ok = solve_multi(nmix,nmix,fricwork,x);
  for (int a = 0; a < nmix; a++)
    msp[a].raq = ok ? x[a*nmix+a] : 1.0;

  for (int i = 0; i < 3; i++) {
    for (int a = 0; a < nmix; a++) {
      MixSpecies &s = msp[a];
      double r = 0.0;
      if (s.np) {
        r = s.rho*(s.r3[i][0][0] + s.r3[i][1][1] + s.r3[i][2][2])/s.f3;
        for (int b = 0; b < nmix; b++) {
          MixSpecies &t = msp[b];
          if (t.np == 0) continue;
          double mb = t.rho*(t.r3[i][0][0] + t.r3[i][1][1] + t.r3[i][2][2]) /
            t.f3;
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

    // the third moment about vmix changes by that of the gas, less the
    //   change of 2 <vmix_j C_i C_j>, of the order of qm

    for (int a = 0; a < nmix; a++) {
      MixSpecies &s = msp[a];
      if (s.np == 0) continue;
      double m = s.rho*(s.r3[i][0][0] + s.r3[i][1][1] + s.r3[i][2][2]);
      s.mtrap[i] = fricsol[a] + m*(1.0 - 1.0/s.f3 -
                                   (1.0-s.qm)*s.dmv/s.f3);
    }
  }
}

/* ----------------------------------------------------------------------
   ESFPM coefficients of species S for scheme usp, from the production
     terms and the exchange of mix_production() and sigtrap of
     mix_stress_trap()
   sets alpha, b2, tau, taui, lam, chol, em, gd, estr, pth, and through
     mix_internal() ktrot, erotexp, qvib, levexp, arot, brot, b2vib,
     tauvupd, and nlflag = 0
   this extension of the USP scheme of Kim and Jun (2025b) Sec. 3.1 to the
     ESFPM mixture model of Kim and Jun (2025a) is SPARTA's own:
   - for N >> 1 the thermal velocity decays per step by alpha, Kim and Jun
     (2025b) Eq. (15) with 2 mu/p replaced by r0 = 2/sum_b nu(ab), so that
     the heat flux decays by alpha^3 = (r0 - Pr dt)/(r0 + Pr dt), the
     trapezoidal rule for the rate Pr sum_b nu(ab) of Kim and Jun (2025a)
     Eq. (95); the exchange parts of Eq. (50) stay as in the ESFPM model;
     for ESFPM+ it is the factor raq of mix_heat_trap()
   - the noise covariance b2 lam is chosen so that the stress after the step
     is sigtrap and the temperature that of the exchange between species,
     the internal energy release Q and the diffusion velocity
   for N particles, the conservation of the momentum and energy of each
     species, the exchange of random momentum and energy, and the third
     moment that vmix and u^ carry change these relations at the order of
     1/N, as for one species, see coeffs_fpm()
------------------------------------------------------------------------- */

void CollideFP::mix_coeffs_usp(MixSpecies &s)
{
  int a = &s - msp;
  double dt = update->dt;
  double np = s.np;
  double h = s.hn;

  double r0 = 2.0/s.sumnu;
  double rq = s.prandtl*dt/r0;
  double aq = (1.0-rq)/(1.0+rq);
  if (model == ESFPMPLUS && s.mtrapok && s.raq < 1.0) aq = MAX(s.raq,-1.0);
  s.nlflag = 0;
  s.estr = 0.0;
  for (int k = 0; k < 9; k++) s.em[k] = 0.0;
  for (int i = 0; i < 3; i++) s.gd[i] = 0.0;

  // change of the temperature over the step: exchange between species,
  //   internal energy release, diffusion velocity
  // the thermal velocities also take the change of the energy of the
  //   random part of the diffusion velocity, of which the part that is
  //   linear in uran goes to eran

  double *u = s.r1, *un = s.unew, *ur = s.uran;
  double u2 = u[0]*u[0] + u[1]*u[1] + u[2]*u[2];
  double un2 = un[0]*un[0] + un[1]*un[1] + un[2]*un[2];
  double ur2 = ur[0]*ur[0] + ur[1]*ur[1] + ur[2]*ur[2];
  double dtemp = s.dthat - (un2+ur2-u2)/(3.0*s.rgas) +
    2.0*s.qstep/(3.0*s.rho*s.rgas);
  s.eran -= s.mass*np*(un[0]*ur[0] + un[1]*ur[1] + un[2]*ur[2]);

  // a single particle has no thermal velocity

  double rt = s.rgas*s.ttr;
  if (s.np < 2) {
    s.alpha = 0.0;
    s.b2 = 1.0;
    s.tau = s.taui = r0;
    for (int k = 0; k < 6; k++) s.lam[k] = s.chol[k] = s.pth[k] = 0.0;
    mix_internal(s,0.0,1.0,r0);
    return;
  }

  // ta = traceless part of <C~_i C~_j>, C~ = C^ - u^, tb = that after the
  //   step

  double ta[6],tb[6];
  for (int i = 0; i < 3; i++)
    for (int j = i; j < 3; j++) {
      int k = SYM[i][j];
      double d = (i == j) ? 1.0 : 0.0;
      ta[k] = s.sig[k]/s.rho - (u[i]*u[j] - d*u2/3.0);
      tb[k] = s.sigtrap[k]/s.rho - (un[i]*un[j] - d*un2/3.0);
    }

  double dlim = 0.0;
  double gtar = aq;

  // factor aq of the third moment <C~_i C~^2> over the step, for which that
  //   of the gas changes by its factor, gq: the moment about vmix, f3 of
  //   that of the gas, changes as in mix_heat_trap(), and the part fu of
  //   it that the diffusion velocity carries by the factor muv
  // for one species this is the factor of coeffs_fpm()

  if (s.np > 2) {
    double fc = (1.0-h)*(1.0-2.0*h);
    double fu = s.f3 - fc;
    double gc = (s.f3 + aq - 1.0 -
                 (1.0-s.qm)*s.dmv - fu*s.muv) / fc;

    gtar = MAX(gc,0.5*(aq-1.0));
    aq = MIN(gtar,1.0-0.1*(1.0-aq));
    dlim = 0.5*(1.0 - cbrt(aq*aq));
  }

  // the noise supplies the exchange of thermal energy up to a fraction
  //   dlim of that energy, about half of its own; the rest scales the relaxed
  //   velocities, decayed ones and noise, by fs, which keeps their
  //   distribution in equilibrium and is possible for any temperature after
  //   the step
  // the noise alone could not supply an energy loss of more than its own, as
  //   is frequent for few particles; dlim is the same for a loss and a
  //   gain, so that the scaling is as often larger as smaller than 1
  // heating by more than a factor of FSMAX, which would amplify the
  //   velocities, is left to the noise
  // from here on tb and dtemp are those of the state before the scaling

  double fs2 = 1.0;
  double tnew = s.ttr + dtemp;
  if (s.ttr > 0.0 && tnew > 0.0) {
    double dn = MIN(MAX(dtemp,-dlim*s.ttr),dlim*s.ttr);
    fs2 = MIN(tnew/(s.ttr+dn),FSMAX);
  }
  double drest = (tnew > 0.0) ? tnew/fs2 - s.ttr : dtemp;
  double fs = sqrt(fs2);
  double pnew[6];
  for (int k = 0; k < 6; k++) {
    pnew[k] = tb[k] + ((k < 3) ? MAX(s.rgas*tnew,0.0) : 0.0);
    tb[k] /= fs2;
  }
  dtemp = drest;

  // decay factor alpha of the thermal velocity and variance e2 of the
  //   random strain, as in coeffs_fpm(), with the fraction dq of the
  //   thermal energy that the species gives away

  double dq = (s.ttr > 0.0) ? -dtemp/s.ttr : 0.0;
  dq = MAX(dq,-1.0);
  dq = MIN(dq,1.0);
  double fran = 1.0;
  if (s.ttr > 0.0)
    fran = 1.0 + 0.375*s.eran*s.eran/pow(1.5*np*s.mass*rt,2.0);
  aq /= fran;
  gtar /= fran;
  double e2 = 0.0;
  double aabs = strain_decay(aq,s.rrvar,np,dq,e2);

  // if the noise cannot give the changes of the thermal energy and stress,
  //   since T~ < 0 or its covariance is not positive definite, the
  //   decayed velocities take what is missing, see usp_map()
  // for few particles this is frequent: the exchange with the diffusion
  //   velocity, whose energy is of the order of k T/2 per species, is not
  //   small against the noise of a species that relaxes slowly, as a heavy
  //   one in a light gas
  // if that is not possible either, the largest alpha^2 below that succeeds,
  //   by bisection, as in Kim and Jun (2025b) Sec. 3.1.2; it raises b2, so
  //   that it covers a temperature decrease dT below -b2 T_tr
  // alpha = 0 samples the state after the step itself, which succeeds
  //   unless that state is unphysical; then the diffusion is isotropic
  //   with T~ = max(T_tr + dT, 0) and the stress is not kept

  double e2max = e2;
  double a2 = aabs*aabs;
  double mp[9] = {1.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0};
  int domap = 0;
  if (!usp_trial(s,dtemp,ta,tb,a2,e2max,e2)) {
    double lo = 0.0, hi = a2;
    if (usp_map(s,dtemp,ta,tb,a2,e2max,e2,mp)) domap = 1;
    else if (usp_trial(s,dtemp,ta,tb,0.0,e2max,e2)) {
      while (hi-lo > ATOL*(1.0-lo)) {
        double mid = 0.5*(lo+hi);
        if (usp_trial(s,dtemp,ta,tb,mid,e2max,e2)) lo = mid;
        else hi = mid;
      }
      usp_trial(s,dtemp,ta,tb,lo,e2max,e2);
      a2 = lo;
    } else {
      a2 = e2 = 0.0;
      fs2 = fs = 1.0;
      s.ttil = MAX(tnew,0.0);
      double rtil = s.rgas*s.ttil;
      s.lam[0] = s.lam[1] = s.lam[2] = rtil;
      s.lam[3] = s.lam[4] = s.lam[5] = 0.0;
      s.chol[0] = s.chol[2] = s.chol[5] = sqrt(rtil);
      s.chol[1] = s.chol[3] = s.chol[4] = 0.0;
      for (int k = 0; k < 6; k++)
        pnew[k] = (k < 3) ? s.rgas*s.ttil : 0.0;
    }
  }

  s.b2 = 1.0 - a2;
  s.alpha = (aq < 0.0) ? -sqrt(a2) : sqrt(a2);
  s.tau = s.taui = r0;
  mix_internal(s,s.alpha,s.b2,s.tau);

  // energy per particle of the random strain and map, second moments after
  //   the step

  s.estr = 5.0*e2*fs2*s.mass*rt;
  if (domap) s.estr += 1.5*s.mass*s.rgas*fs2*dtemp;
  for (int k = 0; k < 6; k++) s.pth[k] = pnew[k];

  // random strain, then the map of usp_map(): the thermal velocities decay
  //   with alpha + em

  double es[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
  if (e2 > 0.0) random_strain(s.alpha,sqrt(e2),rt,ta,es);
  if (domap) {
    for (int k = 0; k < 3; k++) es[k] += s.alpha;
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++)
        s.em[i*3+j] = fs*(mp[i*3]*es[SYM[0][j]] + mp[i*3+1]*es[SYM[1][j]] +
                          mp[i*3+2]*es[SYM[2][j]]);
      s.em[i*3+i] -= fs*s.alpha;
    }
  } else if (e2 > 0.0)
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) s.em[i*3+j] = fs*es[SYM[i][j]];

  s.alpha *= fs;
  for (int i = 0; i < 3; i++) s.gd[i] = 0.0;
  for (int k = 0; k < 6; k++) {
    s.lam[k] *= fs2;
    s.chol[k] *= fs;
  }
  if (s.np >= GDMIN && (model == ESFPMPLUS || domap || fs2 != 1.0 || gtar > aq))
    usp_drift(s,gtar,e2*fs2,mp);
}

/* ----------------------------------------------------------------------
   trial of mix_coeffs_usp() for alpha^2 = A2 of species S and the variance
     E2 <= E2MAX of the random strain: the noise covariance b2 lam
     is isotropic with the energy that the step leaves for the noise, plus
     the traceless part gn for which the stress after the step is TB, see
     coeffs_fpm()
   returns 1 if it is positive definite, else 0
------------------------------------------------------------------------- */

int CollideFP::usp_trial(MixSpecies &s, double dtemp, double *ta, double *tb,
                         double a2, double e2max, double &e2)
{
  double np = s.np;
  double b2 = 1.0 - a2;
  double e = b2*s.ttr + dtemp;
  if (e <= 0.0) return 0;
  e2 = (s.ttr > 0.0) ? MIN(e2max,STRAINMAX*e/s.ttr) : 0.0;
  e -= 10.0/3.0*e2*s.ttr;
  double bn = (s.ttr > 0.0) ? e/s.ttr : 0.0;
  double rt = s.rgas*e;

  for (int k = 0; k < 6; k++) {
    double gn = (tb[k] - (a2 - 7.0/3.0*e2 - bn/(3.0*np-4.0))*ta[k]) *
      (3.0*np-2.0)/(3.0*np-5.0);
    s.lam[k] = (gn + ((k < 3) ? rt : 0.0)) / b2;
  }
  return cholesky3(s.lam,s.chol);
}

/* ----------------------------------------------------------------------
   drift gd_i (C~^2 - <C~^2>) of species S that gives its third moment
     q_i = <C~_i C~^2> the factor GTAR over the step, if the decay of the
     thermal velocities with H = alpha MP does not, since it also changes
     their energy and stress by the linear map MP
   the random strain, of variance E2, changes q by the mean factor gs; its
     random changes of q belong to the fluctuations in equilibrium
   the noise, orthogonal to the thermal velocities, takes
     kn alpha (lam_ij q_j + 2 lam_jk <C~_i C~_j C~_k>)
   the drift adds alpha^2 B gd to q, with
     B_ij = (<C~^4> - <C~^2>^2) delta_ij +
       2 (<C~^2 C~_i C~_j> - <C~^2> <C~_i C~_j>)
     of the cell, 10 (RT)^2 delta_ij for N >> 1 in equilibrium; it changes
     stress and energy only in second order
   SPARTA's own; a small part of the nonlinear drift of ESFPM+
------------------------------------------------------------------------- */

void CollideFP::usp_drift(MixSpecies &s, double gtar, double e2, double *mp)
{
  double *u = s.r1;
  double rt = s.rgas*s.ttr;
  if (rt <= 0.0 || s.alpha*s.alpha < MAPMIN) return;
  double gs = 1.0 + 6.0*e2/(s.alpha*s.alpha);
  double kn = s.b2/((3.0*s.np-4.0)*rt);

  // t = <C~_i C~_j C~_k>, q its contraction, hm = H, hh = H^T H
  // p_i = t_ijk hh_jk, qn = noise part, as sums over j <= k

  double hm[3][3],hh[6];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      hm[i][j] = s.alpha*mp[i*3+j];
  for (int m = 0; m < 6; m++) {
    int j = IX[m], k = JX[m];
    hh[m] = hm[0][j]*hm[0][k] + hm[1][j]*hm[1][k] + hm[2][j]*hm[2][k];
  }

  double q[3],p[3],qn[3];
  double *r2 = s.r2;
  for (int l = 0; l < 3; l++) {
    double t[6];
    for (int m = 0; m < 6; m++) {
      int j = IX[m], k = JX[m];
      t[m] = s.r3[l][j][k] - u[l]*r2[m] - u[j]*r2[SYM[l][k]] -
        u[k]*r2[SYM[l][j]] + 2.0*u[l]*u[j]*u[k];
    }
    q[l] = t[0] + t[1] + t[2];
    p[l] = t[0]*hh[0] + t[1]*hh[1] + t[2]*hh[2] +
      2.0*(t[3]*hh[3] + t[4]*hh[4] + t[5]*hh[5]);
    qn[l] = 2.0*(t[0]*s.lam[0] + t[1]*s.lam[1] + t[2]*s.lam[2] +
                 2.0*(t[3]*s.lam[3] + t[4]*s.lam[4] + t[5]*s.lam[5]));
  }
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) qn[i] += s.lam[SYM[i][j]]*q[j];

  // qt = q after the step: ESFPM+ takes the third moment about vmix of
  //   mix_heat_trap(), less the part that the new diffusion velocity carries

  double qt[3];
  for (int i = 0; i < 3; i++) qt[i] = gtar*q[i];
  if (model == ESFPMPLUS && s.mtrapok) {
    double *un = s.unew;
    double e = s.pth[0] + s.pth[1] + s.pth[2] +
      un[0]*un[0] + un[1]*un[1] + un[2]*un[2];
    for (int i = 0; i < 3; i++) {
      qt[i] = s.mtrap[i]/s.rho - un[i]*e;
      for (int j = 0; j < 3; j++) qt[i] -= 2.0*s.pth[SYM[i][j]]*un[j];
    }
  }

  double c2 = 3.0*rt;
  double u2 = u[0]*u[0] + u[1]*u[1] + u[2]*u[2];
  double m[3];
  for (int i = 0; i < 3; i++)
    m[i] = s.r3[i][0][0] + s.r3[i][1][1] + s.r3[i][2][2];
  double b[6];
  for (int n = 0; n < 6; n++) {
    int i = IX[n], j = JX[n];
    double w = s.r4[n] - u[j]*m[i] - u[i]*m[j] + u[i]*u[j]*s.c2avg +
      u2*(r2[n] - 3.0*u[i]*u[j]);
    for (int k = 0; k < 3; k++)
      w -= 2.0*u[k]*(s.r3[k][i][j] - u[i]*r2[SYM[k][j]] -
                     u[j]*r2[SYM[k][i]]);
    b[n] = 2.0*w;
  }
  double w4 = 0.5*(b[0]+b[1]+b[2]);
  for (int n = 0; n < 6; n++) b[n] -= 2.0*c2*(r2[n] - u[IX[n]]*u[JX[n]]);
  // hd = decayed <C~_i C~^2> without the drift, eh its energy,
  //   kn alpha qn the part that the noise takes

  double hd[3],hq[3],eh = 0.0;
  for (int i = 0; i < 3; i++) {
    b[i] += w4 - c2*c2;
    hd[i] = gs*(hm[i][0]*p[0] + hm[i][1]*p[1] + hm[i][2]*p[2]);
    hq[i] = hm[i][0]*q[0] + hm[i][1]*q[1] + hm[i][2]*q[2];
    for (int j = 0; j < 3; j++)
      eh += hh[SYM[i][j]]*(r2[SYM[i][j]] - u[i]*u[j]);
  }

  // the decayed velocities are scaled by fe to keep the energy eh, else the
  //   noise would supply that of the drift
  // fe^3 changes q, which the 2nd pass accounts for
  // the drift stays below a fraction GDMAX of the thermal velocity

  // bi = inverse of B times its determinant

  double bi[6];
  bi[0] = b[1]*b[2] - b[5]*b[5];
  bi[1] = b[0]*b[2] - b[4]*b[4];
  bi[2] = b[0]*b[1] - b[3]*b[3];
  bi[3] = b[4]*b[5] - b[3]*b[2];
  bi[4] = b[3]*b[5] - b[4]*b[1];
  bi[5] = b[3]*b[4] - b[5]*b[0];
  double det = b[0]*bi[0] + b[3]*bi[3] + b[4]*bi[4];
  double bmax = MAX(fabs(b[0]),MAX(fabs(b[1]),fabs(b[2])));
  if (fabs(det) <= 1.0e-10*bmax*bmax*bmax) return;

  double fe = 1.0;
  for (int pass = 0; pass < 2; pass++) {
    double rhs[3];
    for (int i = 0; i < 3; i++)
      rhs[i] = ((qt[i] + kn*s.alpha*qn[i])/(fe*fe*fe) - hd[i]) /
        (s.alpha*s.alpha);
    for (int i = 0; i < 3; i++)
      s.gd[i] = (bi[SYM[i][0]]*rhs[0] + bi[SYM[i][1]]*rhs[1] +
                 bi[SYM[i][2]]*rhs[2]) / det;
    double amp = sqrt(3.0*rt*(s.gd[0]*s.gd[0] + s.gd[1]*s.gd[1] +
                              s.gd[2]*s.gd[2]));
    double eg = 0.0;
    if (amp < BIG)
      for (int i = 0; i < 3; i++) {
        if (amp > GDMAX) s.gd[i] *= GDMAX/amp;
        eg += s.gd[i]*(2.0*hq[i] + s.gd[i]*(w4 - c2*c2));
      }
    if (!(amp < BIG) || eh <= 0.0 || eh+eg <= 0.0) {
      s.gd[0] = s.gd[1] = s.gd[2] = 0.0;
      return;
    }
    fe = sqrt(eh/(eh+eg));
  }
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      double d = (i == j) ? s.alpha : 0.0;
      s.em[i*3+j] = fe*(s.em[i*3+j] + d) - d;
    }
    s.gd[i] *= fe;
  }

  // the noise takes back the change of the stress by the drift, as far as its
  //   covariance stays positive definite

  if (model != ESFPMPLUS || s.b2 <= SMALL) return;
  double lnew[6],cnew[6];
  double tr = 2.0/3.0*(s.gd[0]*hq[0] + s.gd[1]*hq[1] + s.gd[2]*hq[2]);
  for (int i = 0; i < 3; i++)
    for (int j = i; j < 3; j++) {
      int k = SYM[i][j];
      lnew[k] = s.lam[k] -
        fe*(s.gd[i]*hq[j] + s.gd[j]*hq[i] - ((i == j) ? tr : 0.0))/s.b2;
    }
  if (cholesky3(lnew,cnew))
    for (int k = 0; k < 6; k++) {
      s.lam[k] = lnew[k];
      s.chol[k] = cnew[k];
    }
}

/* ----------------------------------------------------------------------
   for a species S for which usp_trial() fails: noise of the energy b2 T_tr
     without the change DTEMP, with as much of its traceless part as keeps
     it positive definite, and a linear map MP of the decayed velocities
     alpha C~ that gives the rest of the energy and stress after the step
   with p = <C~_i C~_j> and the second moments p' that the decayed velocities
     have to take, MP = L' L^-1 for the Cholesky factors of p' and
     alpha^2 p, so that these moments are exact for the velocities of the
     cell
   for less than 5 particles, or if p' is not positive definite, MP scales
     the velocities to the energy, and the stress is not exact
   returns 0 if the decayed velocities cannot take the change
   SPARTA's own
------------------------------------------------------------------------- */

int CollideFP::usp_map(MixSpecies &s, double dtemp, double *ta, double *tb,
                       double a2, double e2max, double &e2, double *mp)
{
  if (s.ttr <= 0.0 || a2 < MAPMIN) return 0;
  double np = s.np;
  double b2 = 1.0 - a2;
  double rt = s.rgas*s.ttr;
  double fs = 1.0 + dtemp/(s.ttr*a2);
  if (fs < MAPMIN) return 0;

  e2 = MIN(e2max,STRAINMAX*b2);
  double bn = b2 - 10.0/3.0*e2;
  double gn[6],neg[6];
  for (int k = 0; k < 6; k++) {
    gn[k] = (tb[k] - (a2 - 7.0/3.0*e2 - bn/(3.0*np-4.0))*ta[k]) *
      (3.0*np-2.0)/(3.0*np-5.0);
    neg[k] = -gn[k];
  }
  double gmax = eigmax3(neg);
  if (gmax > MAPNOISE*bn*rt)
    for (int k = 0; k < 6; k++) gn[k] *= MAPNOISE*bn*rt/gmax;
  for (int k = 0; k < 6; k++)
    s.lam[k] = (gn[k] + ((k < 3) ? bn*rt : 0.0)) / b2;
  if (!cholesky3(s.lam,s.chol)) return 0;

  // pn = second moments that the decayed velocities have to take, less the
  //   mean change by the random strain
  // MP = Lnew Lold^-1, by forward substitution

  if (s.np >= 5) {
    double po[6],pn[6],lo[6],ln[6];
    for (int k = 0; k < 6; k++) {
      double d = (k < 3) ? 1.0 : 0.0;
      po[k] = a2*(ta[k] + d*rt);
      pn[k] = tb[k] - (3.0*np-5.0)/(3.0*np-2.0)*gn[k] +
        (bn/(3.0*np-4.0) + 7.0/3.0*e2)*ta[k] + d*(a2*rt + s.rgas*dtemp);
    }
    if (cholesky3(po,lo) && cholesky3(pn,ln)) {
      mp[0] = ln[0]/lo[0];
      mp[4] = ln[2]/lo[2];
      mp[8] = ln[5]/lo[5];
      mp[3] = (ln[1] - mp[4]*lo[1])/lo[0];
      mp[7] = (ln[4] - mp[8]*lo[4])/lo[2];
      mp[6] = (ln[3] - mp[7]*lo[1] - mp[8]*lo[3])/lo[0];
      mp[1] = mp[2] = mp[5] = 0.0;
      if (mp[0] < MAPMAX && mp[4] < MAPMAX && mp[8] < MAPMAX) return 1;
    }
  }

  fs = sqrt(fs);
  for (int k = 0; k < 9; k++) mp[k] = (k % 4) ? 0.0 : fs;
  return 1;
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
  //   relaxation of the rotational and Gillespie updates over the step moves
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
    s.erotexp = positive_random(s.erot+de,s.rotran,s.rotvar);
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
    s.levexp = MAX(s.lev + dl,0.0);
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
   with polynomial interpolation, see poly_velocities_mix(); if a stencil
     cell has fewer than that many particles of the species, it
     uses the values of its own cell; this extension of Kim, Kim and Jun
     (2024) to mixtures is SPARTA's own
   eold = translational energy relative to vmix, rotational and
     vibrational energy of the cell before the update
   sets etrexp of each species, its expected translational energy
     relative to vmix after the update
------------------------------------------------------------------------- */

void CollideFP::mix_advance(int icell, double *eold)
{
  Particle::OnePart *particles = particle->particles;
  double *cown = mcoef[icell];
  int usp = (scheme == USP);

  double etrold = 0.0, erotold = 0.0, evibold = 0.0;

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    int np = s.np;
    if (np == 0) continue;
    int boff = MH_N + MS_N*a;
    double *b = &cown[boff];
    double *t = &cown[mghost + MT_N*a];
    int internal = (s.xirot || s.vibflag);

    double *vx = &pv[0][s.first], *vy = &pv[1][s.first], *vz = &pv[2][s.first];
    double *wx = &pw[0][s.first], *wy = &pw[1][s.first], *wz = &pw[2][s.first];
    double *dx = &pd[0][s.first], *dy = &pd[1][s.first], *dz = &pd[2][s.first];
    double *er = &erot_old[s.first], *ev = &evib_old[s.first];

    // with interpolation: minimum # of particles of the species in the
    //   cell whose coefficients are used

    double npmin = MAX(2,MIN(nmin,np));

    // drift part of the new velocity in pd and noise in pw, for the
    //   velocity in pv, all relative to vmix
    // Hepp's scheme, Kim and Jun (2025a) Eq. (108), or for scheme usp Kim
    //   and Jun (2025b) Eq. (14) with the alpha of mix_coeffs_usp()
    // ewn = sum of the expected squared noise

    double e = 0.0;
    for (int i = 0; i < np; i++) {
      vx[i] -= vmix[0];
      vy[i] -= vmix[1];
      vz[i] -= vmix[2];
      e += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
      erotold += er[i];
      evibold += ev[i];
    }
    etrold += 0.5*s.mass*e;

    double ea = b[MS_A], eb = b[MS_B];
    double ewn = 0.0;
    int perpart = 0;

    if (interp == RANDOM) {
      perpart = internal;
      for (int i = 0; i < np; i++) {
        double *c = cown;
        int jcell = target_cell(icell,particles[fplist[s.first+i]].x);
        if (jcell >= 0 && jcell != icell && coefvalid[jcell] &&
            mcoef[jcell][boff+MS_NP] >= npmin) c = mcoef[jcell];
        double *bj = &c[boff];
        double u0 = c[MH_VX]-vmix[0], u1 = c[MH_VY]-vmix[1],
          u2 = c[MH_VZ]-vmix[2];
        double ch[3] = {vx[i]-u0,vy[i]-u1,vz[i]-u2};
        double nl[3] = {0.0,0.0,0.0};
        if (bj[MS_NL] > 0.0) mix_drift(bj,ch,nl);
        double *r1 = &bj[MS_R1];
        double *unew = &bj[MS_UNEW];
        double aj = bj[MS_A];
        dx[i] = u0 + unew[0] + aj*(ch[0]-r1[0]) + bj[MS_FN]*nl[0];
        dy[i] = u1 + unew[1] + aj*(ch[1]-r1[1]) + bj[MS_FN]*nl[1];
        dz[i] = u2 + unew[2] + aj*(ch[2]-r1[2]) + bj[MS_FN]*nl[2];
        double g0 = bj[MS_B]*rng->gaussian();
        double g1 = bj[MS_B]*rng->gaussian();
        double g2 = bj[MS_B]*rng->gaussian();
        double *l = &bj[MS_CHOL];
        wx[i] = l[0]*g0;
        wy[i] = l[1]*g0 + l[2]*g1;
        wz[i] = l[3]*g0 + l[4]*g1 + l[5]*g2;
        double ll = 0.0;
        for (int k = 0; k < 6; k++) ll += l[k]*l[k];
        ewn += bj[MS_B]*bj[MS_B]*ll;
        if (perpart) {
          int m = s.first + i;
          pint[0][m] = bj[MS_KTROT];
          pint[1][m] = bj[MS_QVIB];
          pint[2][m] = bj[MS_AROT];
          pint[3][m] = bj[MS_BROT];
          pint[4][m] = bj[MS_B2VIB];
          pint[5][m] = bj[MS_TAUVIB];
        }
      }

    } else {

      // values of the own cell

      double *r1 = &b[MS_R1];
      double *unew = &b[MS_UNEW];
      double u0 = unew[0]-ea*r1[0], u1 = unew[1]-ea*r1[1],
        u2 = unew[2]-ea*r1[2];
      for (int i = 0; i < np; i++) {
        dx[i] = u0 + ea*vx[i];
        dy[i] = u1 + ea*vy[i];
        dz[i] = u2 + ea*vz[i];
      }
      if (b[MS_NL] > 0.0)
        for (int i = 0; i < np; i++) {
          double ch[3] = {vx[i],vy[i],vz[i]};
          double nl[3];
          mix_drift(b,ch,nl);
          dx[i] += b[MS_FN]*nl[0];
          dy[i] += b[MS_FN]*nl[1];
          dz[i] += b[MS_FN]*nl[2];
        }

      rng->gaussian(np,wx);
      rng->gaussian(np,wy);
      rng->gaussian(np,wz);

      if (interp == POLY && poly_gather_mix(icell,boff,npmin)) {
        perpart = internal;
        poly_velocities_mix(icell,s,b,ewn);
      } else {
        double l[6];
        for (int k = 0; k < 6; k++) {
          l[k] = eb*b[MS_CHOL+k];
          ewn += np*l[k]*l[k];
        }
        for (int i = 0; i < np; i++) {
          double g0 = wx[i], g1 = wy[i], g2 = wz[i];
          wx[i] = l[0]*g0;
          wy[i] = l[1]*g0 + l[2]*g1;
          wz[i] = l[3]*g0 + l[4]*g1 + l[5]*g2;
        }
      }
    }

    // expected translational energy after the update, relative to
    //   vmix of the own cell, for mix_correct()
    // scheme usp: that of the decay by alpha plus the mean energy of the
    //   random strain and map, estr, so that the small energy of the
    //   drift gd and the random one of the strain do not heat the species

    e = 0.0;
    for (int i = 0; i < np; i++)
      e += dx[i]*dx[i] + dy[i]*dy[i] + dz[i]*dz[i];
    s.etrexp = 0.5*s.mass*(e+ewn);

    // scheme usp: the random strain and map of the own cell and the drift of
    //   usp_drift(); the noise is added in mix_correct()

    if (usp) {
      s.etrexp += np*t[MT_ESTR];
      double *em = &t[MT_EM], *u = &t[MT_U], *gd = &t[MT_GD];
      double c2 = t[MT_C2];
      for (int i = 0; i < np; i++) {
        double x = vx[i]-u[0], y = vy[i]-u[1], z = vz[i]-u[2];
        double d2 = x*x + y*y + z*z - c2;
        vx[i] = dx[i] + em[0]*x + em[1]*y + em[2]*z + gd[0]*d2;
        vy[i] = dy[i] + em[3]*x + em[4]*y + em[5]*z + gd[1]*d2;
        vz[i] = dz[i] + em[6]*x + em[7]*y + em[8]*z + gd[2]*d2;
      }
    } else
      for (int i = 0; i < np; i++) {
        vx[i] = dx[i] + wx[i];
        vy[i] = dy[i] + wy[i];
        vz[i] = dz[i] + wz[i];
      }

    // internal modes, the vibrational levels by Gillespie's direct method, Kim
    //   and Jun (2025a) Sec. V.A with the rates of Kim and Jun (2025a)
    //   Eqs. (69), (82), or the relaxation time of mix_internal() for a mode
    //   at its limit, or for scheme usp the tau-leaping of a single species

    if (internal)
      fp_internal(s.first,np,s.xirot,s.vibflag,perpart,b[MS_KTROT],b[MS_QVIB],
                  b[MS_AROT],b[MS_BROT],b[MS_B2VIB],b[MS_TAUVIB]);
  }

  eold[0] = etrold;
  eold[1] = erotold;
  eold[2] = evibold;
}

/* ----------------------------------------------------------------------
   nonlinear drift N_i of Kim and Jun (2025a) Eq. (99) for the velocity CH
     relative to the mixture velocity, with the coefficients B of a species
------------------------------------------------------------------------- */

void CollideFP::mix_drift(double *b, double *ch, double *nl)
{
  double *chi = &b[MS_CHI];
  double *gam = &b[MS_GAM];
  double *r1 = &b[MS_R1];
  double dc[3] = {ch[0]-r1[0], ch[1]-r1[1], ch[2]-r1[2]};
  double ds = ch[0]*ch[0] + ch[1]*ch[1] + ch[2]*ch[2] - b[MS_C2];
  for (int i = 0; i < 3; i++)
    nl[i] = chi[SYM[i][0]]*dc[0] + chi[SYM[i][1]]*dc[1] +
      chi[SYM[i][2]]*dc[2] + gam[i]*ds;
}

/* ----------------------------------------------------------------------
   changes of pd, pw and EWN of mix_advance() with polynomial
     interpolation, for species S of cell Icell with the polynomials of
     poly_gather_mix(), and the targets of its internal modes in pint
   the mean velocity of the species before and after the step, tau D_ij and
     the relaxation targets k T~_rot and q_vib are those at the particle
     position, the other coefficients those of the own cell B, as for
     a single species
   the own cell's velocities and tau D_ij if tau D_ij is not positive
     definite, its target if that is negative or the own cell's is 0, as
     when mix_internal() drains the mode with enlarged decay factors of the
     own cell; SPARTA's own choices
------------------------------------------------------------------------- */

void CollideFP::poly_velocities_mix(int icell, MixSpecies &s, double *b,
                                    double &ewn)
{
  Particle::OnePart *particles = particle->particles;
  double ea = b[MS_A], eb = b[MS_B];
  int internal = (s.xirot || s.vibflag);
  double *x[NBLOCK];
  double val[NPOLYMAX][NBLOCK];
  double l[6];

  for (int m = s.first; m < s.first+s.np; m += NBLOCK) {
    int n = MIN(NBLOCK,s.first+s.np-m);
    for (int i = 0; i < n; i++) x[i] = particles[fplist[m+i]].x;
    poly_eval(icell,n,x,internal ? NPOLYMAX : NPOLYMAX-2,val);

    for (int i = 0; i < n; i++) {
      double lam[6];
      for (int k = 0; k < 6; k++) lam[k] = val[6+k][i];
      if (cholesky3(lam,l)) {
        for (int d = 0; d < 3; d++)
          pd[d][m+i] += (val[3+d][i]-vmix[d]-b[MS_UNEW+d]) -
            ea*(val[d][i]-vmix[d]-b[MS_R1+d]);
      } else
        for (int k = 0; k < 6; k++) l[k] = b[MS_CHOL+k];

      double g0 = eb*pw[0][m+i], g1 = eb*pw[1][m+i], g2 = eb*pw[2][m+i];
      pw[0][m+i] = l[0]*g0;
      pw[1][m+i] = l[1]*g0 + l[2]*g1;
      pw[2][m+i] = l[3]*g0 + l[4]*g1 + l[5]*g2;
      double ll = 0.0;
      for (int k = 0; k < 6; k++) ll += l[k]*l[k];
      ewn += eb*eb*ll;
    }

    if (!internal) continue;
    for (int i = 0; i < n; i++) {
      double q = qvib_from_level(val[13][i]);
      pint[0][m+i] = (b[MS_KTROT] > 0.0 && val[12][i] >= 0.0) ?
        val[12][i] : b[MS_KTROT];
      pint[1][m+i] = (b[MS_QVIB] > 0.0 && q >= 0.0) ? q : b[MS_QVIB];
      pint[2][m+i] = b[MS_AROT];
      pint[3][m+i] = b[MS_BROT];
      pint[4][m+i] = b[MS_B2VIB];
      pint[5][m+i] = b[MS_TAUVIB];
    }
  }
}

/* ----------------------------------------------------------------------
   conservative correction of the cell after mix_advance(), Kim and Jun (2025a)
     Sec. V.B, preceded by a correction of the translational energy of
     each species to etrexp of mix_advance()
   eold = energies before the update, from mix_advance()
   writes the new state of the particles
------------------------------------------------------------------------- */

void CollideFP::mix_correct(double *eold)
{
  Particle::OnePart *particles = particle->particles;
  double boltz = update->boltz;
  double etrold = eold[0], erotold = eold[1], evibold = eold[2];

  // conservative correction, Kim and Jun (2025a) Sec. V.B
  // rotation: scale each species to its expected energy, Kim and Jun (2025a)
  //   Eq. (116)
  // vibration: add or remove quanta at random particles of each species
  //   until its total level is the expected one, Kim and Jun (2025a)
  //   Eqs. (117)-(118)

  // erandom = energy that vibration takes beyond that of its linear random
  //   part, by the rounding to whole quanta and positive_random()

  double erotnew = 0.0, evibnew = 0.0, erandom = 0.0;
  int nptotal = 0;
  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    if (s.np == 0) continue;
    int m2 = s.first + s.np;
    nptotal += s.np;

    s.frot = 1.0;
    if (s.xirot) {
      double esum = 0.0;
      for (int m = s.first; m < m2; m++) esum += erot_new[m];
      double target = s.np*s.erotexp;
      if (esum > 0.0) {
        s.frot = target/esum;
        erotnew += target;
      } else erotnew += esum;
    } else
      for (int m = s.first; m < m2; m++) erotnew += erot_old[m];

    if (s.vibflag) {
      int itotal = 0;
      for (int m = s.first; m < m2; m++) itotal += lev_new[m];

      // the rounding to whole quanta adds a variance of f (1-f) for a
      //   fractional part f, which is taken from the random part of the
      //   exchange, as in fp_update_cell()

      double level = s.np*s.levexp;
      if (scheme == USP && s.levran != 0.0) {
        double f = level - floor(level);
        double fvar = f*(1.0-f);
        double lvar = static_cast<double> (s.np)*s.np*s.levvar;
        if (lvar > fvar)
          level = positive_random(level,s.np*s.levran*sqrt(1.0-fvar/lvar),
                                  lvar-fvar);
      }
      int itarget = static_cast<int> (level + rng->uniform());
      itotal = fix_quanta(s.np,&lev_new[s.first],itotal,itarget);
      evibnew += itotal*(boltz*s.thetav);
      if (scheme == USP)
        erandom += (itotal - s.np*(s.levexp+s.levran))*(boltz*s.thetav);
    } else
      for (int m = s.first; m < m2; m++) evibnew += evib_old[m];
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

  // scheme usp: mix_correct_usp() does this without a scaling of the
  //   decayed velocities

  if (scheme == USP) {
    if (erandom != 0.0)
      for (int a = 0; a < nmix; a++) msp[a].eran -= erandom*msp[a].np/nptotal;
    mix_correct_usp();
  } else for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    if (s.np < 2) continue;
    int m2 = s.first + s.np;
    double vbar[3] = {0.0,0.0,0.0};
    double eth = 0.0, u2 = 0.0;
    for (int d = 0; d < 3; d++) {
      double *v = pv[d];
      for (int m = s.first; m < m2; m++) vbar[d] += v[m];
      vbar[d] /= s.np;
      for (int m = s.first; m < m2; m++)
        eth += 0.5*s.mass*(v[m]-vbar[d])*(v[m]-vbar[d]);
      u2 += vbar[d]*vbar[d];
    }
    double target = s.etrexp - 0.5*s.np*s.mass*u2;
    if (target <= 0.0 || eth <= 0.0) continue;
    double f = sqrt(target/eth);
    for (int d = 0; d < 3; d++) {
      double *v = pv[d];
      for (int m = s.first; m < m2; m++) v[m] = vbar[d] + f*(v[m]-vbar[d]);
    }
  }

  // translation: shift to the old mixture velocity and scale the
  //   velocities relative to it so that the total energy is conserved,
  //   Kim and Jun (2025a) Eqs. (113), (119)
  // if the internal modes took more energy than the translational mode
  //   holds, or there is no thermal motion to take their change, undo
  //   their change in this cell

  double mv[3] = {0.0,0.0,0.0}, mtot = 0.0, etrstar = 0.0;
  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    double t[3] = {0.0,0.0,0.0}, e = 0.0;
    for (int m = s.first; m < s.first+s.np; m++) {
      double x = pv[0][m], y = pv[1][m], z = pv[2][m];
      t[0] += x; t[1] += y; t[2] += z;
      e += x*x + y*y + z*z;
    }
    for (int d = 0; d < 3; d++) mv[d] += s.mass*t[d];
    mtot += s.mass*s.np;
    etrstar += 0.5*s.mass*e;
  }
  double vstar[3] = {mv[0]/mtot, mv[1]/mtot, mv[2]/mtot};
  double estar = 0.5*(mv[0]*vstar[0] + mv[1]*vstar[1] + mv[2]*vstar[2]);
  etrstar = (etrstar-estar > SMALL*estar) ? etrstar-estar : 0.0;

  double etrnew = etrold + (erotold + evibold) - (erotnew + evibnew);
  int undo = 0;
  if (etrnew <= 0.0 || etrstar <= 0.0) {
    undo = 1;
    etrnew = etrold;
  }

  // new state of the particles

  double alpha = (etrstar > 0.0) ? sqrt(etrnew/etrstar) : 1.0;
  double v0[3];
  for (int d = 0; d < 3; d++) v0[d] = vmix[d] - alpha*vstar[d];
  int **vibmode = NULL;
  if (vibstyle == DISCRETE && index_vibmode >= 0)
    vibmode = particle->eiarray[particle->ewhich[index_vibmode]];

  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    int rot = s.xirot && !undo;
    int vib = s.vibflag && !undo;
    double kthetav = boltz*s.thetav;
    for (int m = s.first; m < s.first+s.np; m++) {
      Particle::OnePart *p = &particles[fplist[m]];
      p->v[0] = v0[0] + alpha*pv[0][m];
      p->v[1] = v0[1] + alpha*pv[1][m];
      p->v[2] = v0[2] + alpha*pv[2][m];
      if (rot) p->erot = s.frot*erot_new[m];
      if (vib) {
        p->evib = lev_new[m]*kthetav;
        if (vibmode) vibmode[fplist[m]][0] = lev_new[m];
      }
    }
  }
}

/* ----------------------------------------------------------------------
   add the noise to the decayed velocities of mix_advance() for scheme usp
   the noise of each species adds no momentum, is orthogonal to its decayed
     thermal velocities and has the energy that is missing to etrexp of
     mix_advance(), see fp_update_cell()
   the random parts of the diffusion velocities, uran, and of the energy
     exchange, eran, are of the order of sqrt(dt), but the energy of the
     noise of the order of dt, so that the decayed thermal velocities
     supply them by a scaling with fr
------------------------------------------------------------------------- */

void CollideFP::mix_correct_usp()
{
  for (int a = 0; a < nmix; a++) {
    MixSpecies &s = msp[a];
    if (s.np == 0) continue;
    double np = s.np;
    double hm = 0.5*s.mass;

    double *v[3],*w[3];
    for (int d = 0; d < 3; d++) {
      v[d] = &pv[d][s.first];
      w[d] = &pw[d][s.first];
    }
    double sv[3],sw[3],svv,svw,sww;
    fp_sums(s.np,v,w,sv,sw,svv,svw,sww);

    // c2 = sum of the squared thermal velocities after the step
    // a target that is not positive is left to the correction of the cell

    double fv = 1.0, fw = 1.0;
    if (s.np > 1) {
      double u2 = sv[0]*sv[0] + sv[1]*sv[1] + sv[2]*sv[2];
      double c2 = s.etrexp/hm - np*u2;
      double fr = 1.0;
      if (svv > 0.0) {
        double f2 = 1.0 + s.eran/(hm*svv);
        if (f2 > 0.25) {
          fr = sqrt(f2);
          svv *= f2;
          svw *= fr;
        }
      }
      c2 += s.eran/hm;
      double tot = svv + 2.0*svw + sww;
      c2 = MAX(c2,SMALL*tot);
      double kap = (svv > SMALL*c2) ? svw/svv : 0.0;
      double wperp = sww - kap*svw;
      if (c2 > svv && wperp > SMALL*sww) {
        fw = sqrt((c2-svv)/wperp);
        fv = fr*(1.0 - fw*kap);
        if (kap == 0.0) {
          double disc = svw*svw + sww*(c2-svv);
          fw = (sqrt(disc)-svw)/sww;
        }
      } else {
        fw = (tot > 0.0) ? sqrt(c2/tot) : 0.0;
        fv = fr*fw;
      }
    }

    for (int d = 0; d < 3; d++) {
      double u = sv[d]*(1.0-fv) + s.uran[d] - fw*sw[d];
      double *vd = v[d], *wd = w[d];
      for (int n = 0; n < s.np; n++) vd[n] = u + fv*vd[n] + fw*wd[n];
    }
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
     ESFPM update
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

  nl_solve(s,rhs,-tau*expm1(-dt/tau),-expm1(-2.0*dt/tau));
}

/* ----------------------------------------------------------------------
   solve Kim and Jun (2025a) Eqs. (101)-(102) for the nonlinear drift
     coefficients chi, gam of species S with right-hand sides RHS
     (overwritten), for a drift of weight WN over the step and a
     diffusion of weight BB, the factor of lam in the variance that
     the update adds over the step
   a drift that is not small is dropped
   sets s.chi, s.gam and s.nlflag = 1 if solved and kept, and lowers
     s.lam and s.chol by the second order of the drift
------------------------------------------------------------------------- */

void CollideFP::nl_solve(MixSpecies &s, double *rhs, double wn,
                         double bb)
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
  if (amp > NLMAX) return;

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
   solve the N x N system A X = B for NRHS right-hand sides, B row-major
     with NRHS columns, by Gaussian elimination with partial pivoting
   A and B are overwritten, B with X
   return 0 if A is singular to working precision
------------------------------------------------------------------------- */

int CollideFP::solve_multi(int n, int nrhs, double *a, double *b)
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
      for (int j = 0; j < nrhs; j++) {
        double t = b[k*nrhs+j];
        b[k*nrhs+j] = b[piv*nrhs+j];
        b[piv*nrhs+j] = t;
      }
    }
    for (int i = k+1; i < n; i++) {
      double f = a[i*n+k]/a[k*n+k];
      for (int j = k; j < n; j++) a[i*n+j] -= f*a[k*n+j];
      for (int j = 0; j < nrhs; j++) b[i*nrhs+j] -= f*b[k*nrhs+j];
    }
  }
  for (int i = n-1; i >= 0; i--) {
    for (int m = i+1; m < n; m++)
      for (int j = 0; j < nrhs; j++) b[i*nrhs+j] -= a[i*n+m]*b[m*nrhs+j];
    double f = 1.0/a[i*n+i];
    for (int j = 0; j < nrhs; j++) b[i*nrhs+j] *= f;
  }
  return 1;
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
