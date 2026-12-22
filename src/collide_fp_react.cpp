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
   gas-phase reactions in the Fokker-Planck cells of collide fp

   As in Basov et al. (2025), reactions are a separate process in each
   cell, before the velocity update of the Fokker-Planck model, and their
   times are drawn with the direct method of Gillespie as described there.

   The choice of the reacting particles is our own work.  Basov et al.
   (2025) let single particles react with the mean state of the cell at
   the Arrhenius rate of the cell temperature, and restore the energy by
   scaling the thermal velocities.  Here pairs of particles react with
   the probability P of the react style, so that
   - each reaction conserves mass, momentum and energy by itself
   - Fokker-Planck and DSMC cells have the same reaction rates, also out
     of equilibrium, and the same distribution of the product energy
   A pair reacts at the rate P sigma g fnum/volume.  Candidate pairs are
   drawn at the rate W fnum/volume with a bound W on P sigma g for each
   pair of species, and accepted with the probability P sigma g / W, so
   that the cost scales with the reaction rate instead of the collision
   rate.  Two parts keep this true, and the rate correct:
   - Only pairs that have enough energy are candidates.  The relative
     energy of a pair is at most the sum of the kinetic energies of its
     particles in any frame, so particles sorted by their kinetic energy
     relative to the cell plus internal energy show which pairs can
     reach the threshold.  At Ea = 14 kT these are few, and random pairs
     would rarely find one.
   - P sigma g has no useful maximum, e.g. without activation energy it
     grows toward zero energy for most rate coefficients.  W is therefore
     exceeded by some pairs.  Their missing reactions are counted, W is
     raised if they are more than a small fraction, and the rate of the
     candidates is raised by this fraction.
   Two effects of collisions within the step, which the velocity update
   only makes at its end, matter if the step is longer than the mean
   collision time tau_c:
   - A product would keep the energy released by its reaction.  Particles
     react only once per step, as in Basov et al. (2025).
   - Reactions would use up the few energetic particles.  In the gas,
     collisions replace them within about tau_c.  The state of a particle
     that reacted is therefore given to a random particle of its species
     after a time drawn from an exponential distribution with mean tau_c,
     and the energy and momentum it gains are taken from all particles of
     the cell.  For steps well below tau_c this is rare, and reactions
     deplete the energetic particles as in DSMC.

   Basov et al. (2025), doi:10.1063/5.0271908:
     L. Basov, G. Oblapenko, M. Grabe, Phys. Fluids 37, 066126 (2025)
------------------------------------------------------------------------- */

#include "math.h"
#include "string.h"
#include "collide_fp.h"
#include "react.h"
#include "compute.h"
#include "grid.h"
#include "update.h"
#include "particle.h"
#include "mixture.h"
#include "random_knuth.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;

#define DELTADELETE 1024
#define NLEARN 100     // pairs evaluated for the first bound W of a cell
#define PROBE 0.2      // fewest candidate pairs per step, relative to the
                       //   particles of the rarer species
#define EXCESS 0.02    // largest fraction of the reactions above W
#define WGROW 1.5      // largest factor by which W is raised at once
#define NFEW 10.0      // # of reactions below which W is raised fully
#define NSUM 1000.0    // # of reactions the fraction above W refers to
#define EBIN 0.15      // width of an energy bin / mean particle energy
#define REFILL 0.5     // largest fraction of the translational energy of
                       //   a cell given to refilled states per step

/* ----------------------------------------------------------------------
   set up the pairs of mixture species with reactions
   called by init() after the react style is initialized
------------------------------------------------------------------------- */

void CollideFP::chem_init()
{
  chem_free();
  if (!react || nmix < 2) return;

  chan = new ChemPair[nmix*(nmix+1)/2];
  for (int a = 0; a < nmix; a++)
    for (int b = a; b < nmix; b++) {
      int isp = mixture->species[a];
      int jsp = mixture->species[b];
      double ethresh = react->pair_threshold(isp,jsp);
      if (ethresh < 0.0) continue;
      chan[nchan].a = a;
      chan[nchan].b = b;
      chan[nchan].isp = isp;
      chan[nchan].jsp = jsp;
      chan[nchan].ethresh = ethresh;
      nchan++;
    }
  if (!nchan) return;

  nmixchem = nmix;
  chemlist = new ChemList[nmix];
  for (int a = 0; a < nmix; a++) {
    chemlist[a].n = chemlist[a].max = 0;
    chemlist[a].list = NULL;
  }

  memory->create(chemw,maxcell,nchan*CH_N,"collide:chemw");
  chem_reset(0);
}

/* ---------------------------------------------------------------------- */

void CollideFP::chem_free()
{
  for (int a = 0; a < nmixchem; a++) memory->destroy(chemlist[a].list);
  delete [] chemlist;
  delete [] chan;
  memory->destroy(chemw);
  memory->destroy(chemused);
  chemused = NULL;
  nused = maxused = 0;
  chemlist = NULL;
  chan = NULL;
  chemw = NULL;
  nchan = nmixchem = 0;
}

/* ----------------------------------------------------------------------
   random integer from 0 to N-1
   not MIN(N*uniform(),N-1), the macro would draw a second random number
------------------------------------------------------------------------- */

int CollideFP::chem_random(int n)
{
  int i = static_cast<int> (n*random->uniform());
  return MIN(i,n-1);
}

/* ----------------------------------------------------------------------
   thermal translational energy of particle IP, relative to the mean
     velocity of the cell at the start of the reactions
------------------------------------------------------------------------- */

double CollideFP::chem_etherm(int ip)
{
  Particle::OnePart *p = &particle->particles[ip];
  double dx = p->v[0]-chemv[0], dy = p->v[1]-chemv[1], dz = p->v[2]-chemv[2];
  return 0.5*particle->species[p->ispecies].mass*(dx*dx + dy*dy + dz*dz);
}

/* ----------------------------------------------------------------------
   mark the bounds W of cells from Istart on as unknown
   W is not migrated with a grid cell: any value is allowed at the start
     of a step, since a too low one is raised by the pairs it is used for
     and a too high one only costs candidate pairs
------------------------------------------------------------------------- */

void CollideFP::chem_reset(int istart)
{
  for (int icell = istart; icell < maxcell; icell++)
    for (int m = 0; m < nchan*CH_N; m++) chemw[icell][m] = -1.0;
}

/* ----------------------------------------------------------------------
   energy bin of particle IP: kinetic energy relative to the cell plus
     internal energy, the last bin has no upper end
------------------------------------------------------------------------- */

int CollideFP::chem_bin(int ip)
{
  Particle::OnePart *p = &particle->particles[ip];
  double dx = p->v[0]-chemv[0], dy = p->v[1]-chemv[1], dz = p->v[2]-chemv[2];
  double e = 0.5*particle->species[p->ispecies].mass*(dx*dx+dy*dy+dz*dz) +
    p->erot + p->evib;
  if (e >= (NBIN-1)*chemde) return NBIN-1;
  return static_cast<int> (e/chemde);
}

/* ----------------------------------------------------------------------
   add particle IP to the list of mixture species A
   the first particle of each higher bin moves to the end of its bin
------------------------------------------------------------------------- */

void CollideFP::chem_add(int a, int ip)
{
  ChemList &l = chemlist[a];
  if (l.n == l.max) {
    l.max += DELTAPART;
    memory->grow(l.list,l.max,"collide:chemlist");
  }
  int bin = chem_bin(ip);
  int hole = l.n++;
  for (int q = NBIN-1; q > bin; q--) {
    l.list[hole] = l.list[l.start[q]];
    hole = l.start[q]++;
  }
  l.list[hole] = ip;
  l.start[NBIN] = l.n;
}

/* ----------------------------------------------------------------------
   remove entry I from the list of mixture species A
   the last particle of each higher bin moves to the start of its bin
------------------------------------------------------------------------- */

void CollideFP::chem_remove(int a, int i)
{
  ChemList &l = chemlist[a];
  int bin = 0;
  while (l.start[bin+1] <= i) bin++;
  int hole = i;
  for (int q = bin; q < NBIN; q++) {
    int last = l.start[q+1]-1;
    l.list[hole] = l.list[last];
    hole = last;
    if (q > bin) l.start[q]--;
  }
  l.start[NBIN] = --l.n;
}

/* ----------------------------------------------------------------------
   sort the NP particles of cell Icell by species and energy, and set
     which bins of two species can react
------------------------------------------------------------------------- */

void CollideFP::chem_sort(int icell, int np)
{
  Particle::OnePart *particles = particle->particles;
  Particle::Species *species = particle->species;
  int *next = particle->next;
  int *s2s = mixture->species2species;
  int first = grid->cinfo[icell].first;

  // mean velocity and mean particle energy relative to it

  double mv[3] = {0.0,0.0,0.0}, mtot = 0.0, e = 0.0, eint = 0.0;
  for (int a = 0; a < nmix; a++) {
    chemlist[a].n = 0;
    for (int q = 0; q <= NBIN; q++) chemlist[a].start[q] = 0;
  }
  for (int ip = first; ip >= 0; ip = next[ip]) {
    Particle::OnePart *p = &particles[ip];
    double m = species[p->ispecies].mass;
    double *v = p->v;
    mtot += m;
    for (int k = 0; k < 3; k++) mv[k] += m*v[k];
    e += 0.5*m*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
    eint += p->erot + p->evib;
    chemlist[s2s[p->ispecies]].n++;
  }
  for (int k = 0; k < 3; k++) chemv[k] = mv[k]/mtot;
  e -= 0.5*mtot*(chemv[0]*chemv[0]+chemv[1]*chemv[1]+chemv[2]*chemv[2]);
  chemeth = e;
  chemde = MAX(EBIN*(e+eint)/np,1.0e-10*update->boltz);

  // counting sort: start[q+1] = # of particles in bin q, then their sums,
  //   then the bins are filled from their ends

  for (int a = 0; a < nmix; a++) {
    ChemList &l = chemlist[a];
    if (l.n <= l.max) continue;
    while (l.max < l.n) l.max += DELTAPART;
    memory->destroy(l.list);
    memory->create(l.list,l.max,"collide:chemlist");
  }
  for (int ip = first; ip >= 0; ip = next[ip])
    chemlist[s2s[particles[ip].ispecies]].start[chem_bin(ip)]++;
  for (int a = 0; a < nmix; a++) {
    int *start = chemlist[a].start;
    for (int q = 1; q <= NBIN; q++) start[q] += start[q-1];
  }
  for (int ip = first; ip >= 0; ip = next[ip]) {
    ChemList &l = chemlist[s2s[particles[ip].ispecies]];
    l.list[--l.start[chem_bin(ip)]] = ip;
  }

  // bins p and q can react if the sum of their upper ends reaches the
  //   threshold, a small margin allows for round-off

  for (int m = 0; m < nchan; m++) {
    double x = chan[m].ethresh/chemde - 1.0e-6;
    for (int p = 0; p < NBIN; p++) {
      double q = x - (p+2);
      if (p == NBIN-1 || q < 0.0) chan[m].qmin[p] = 0;
      else if (q >= NBIN-2) chan[m].qmin[p] = NBIN-1;
      else chan[m].qmin[p] = static_cast<int> (q) + 1;
    }
  }
}

/* ----------------------------------------------------------------------
   draw a pair of particles of channel C, out of those with enough energy
   i,j = entries in the lists of its two species
   return sigma g of the pair, 0 if it cannot collide
------------------------------------------------------------------------- */

double CollideFP::chem_pair(ChemPair &c, int &i, int &j)
{
  ChemList &la = chemlist[c.a];
  ChemList &lb = chemlist[c.b];
  int same = (c.a == c.b);

  // bin of the first particle, proportional to its number of pairs

  double select = c.npair*random->uniform();
  int p = -1, nq = 0;
  for (int bin = 0; bin < NBIN; bin++) {
    int n = la.start[bin+1]-la.start[bin];
    if (!n) continue;
    int m = lb.n - lb.start[c.qmin[bin]];
    if (same && bin >= c.qmin[bin]) m--;
    if (m <= 0) continue;
    p = bin;
    nq = m;
    select -= (double) n*m;
    if (select < 0.0) break;
  }

  int n = la.start[p+1]-la.start[p];
  i = la.start[p] + chem_random(n);
  int j0 = lb.start[c.qmin[p]];
  j = j0 + chem_random(nq);
  if (same && i >= j0 && j >= i) j++;

  double *vi = particle->particles[la.list[i]].v;
  double *vj = particle->particles[lb.list[j]].v;
  double du = vi[0]-vj[0], dv = vi[1]-vj[1], dw = vi[2]-vj[2];
  double vr2 = du*du + dv*dv + dw*dw;
  if (vr2 == 0.0) return 0.0;
  precoln.vr2 = vr2;
  return prefactor[c.isp][c.jsp] * pow(vr2,1.0-params[c.isp][c.jsp].omega);
}

/* ----------------------------------------------------------------------
   attempt a reaction of entries I,J of channel C, which reacts if the
     random number U <= 1 times RATIO is below its probability P
   RATIO = W / (sigma g) of the pair
   return the reaction, 0 if none, see React::attempt()
------------------------------------------------------------------------- */

int CollideFP::chem_attempt(ChemPair &c, int i, int j, double u,
                            double ratio, int np, double fnum_vol,
                            int &kspecies)
{
  Particle::OnePart *particles = particle->particles;
  int ip = chemlist[c.a].list[i];
  int jp = chemlist[c.b].list[j];

  // 3rd particle of a recombination, any other one that has not reacted
  // no boost factor is needed, since W adapts to the low probability

  chemepair = chem_etherm(ip) + chem_etherm(jp);
  chemethird = 0.0;
  react->recomb_species = -1;
  if (recombflag && nfree > 2 && recomb_ijflag[c.isp][c.jsp]) {
    int k = -1;
    while (k < 0 || k == ip || k == jp) {
      int m = chem_random(nfree);
      int a = 0;
      while (m >= chemlist[a].n) m -= chemlist[a++].n;
      k = chemlist[a].list[m];
    }
    react->recomb_part3 = &particles[k];
    react->recomb_species = particles[k].ispecies;
    react->recomb_density = np*fnum_vol;
    chemethird = chem_etherm(k);
  }

  setup_collision(&particles[ip],&particles[jp]);

  // P > RATIO: the pair always reacts, see ReactTCE::attempt()
  // only P is computed if the particles of the pair may take up all energy
  //   that is left besides that owed for chem_refill(), so that
  //   chem_conserve() always finds enough

  react->given_random = u;
  react->given_ratio = ratio;
  if (chemdeth > 0.0 && chemeth-chemdeth <= chemepair+chemethird)
    react->given_random = react->given_ratio = 1.0;

  return react->attempt(&particles[ip],&particles[jp],precoln.etrans,
                        precoln.erot,precoln.evib,postcoln.etotal,kspecies);
}

/* ----------------------------------------------------------------------
   rates of the candidate pairs of all channels, per timestep, for the
     current particles of the cell
   sets the bound W of a channel when it has pairs for the first time in
     the step
   wcell = values of the cell in chemw
------------------------------------------------------------------------- */

void CollideFP::chem_rates(int np, double *wcell, double fnum_vol)
{
  double dt = update->dt;

  for (int m = 0; m < nchan; m++) {
    ChemPair &c = chan[m];
    ChemList &la = chemlist[c.a];
    ChemList &lb = chemlist[c.b];
    double *wc = &wcell[m*CH_N];

    c.npair = 0.0;
    c.rate = 0.0;
    if (la.n == 0 || lb.n == 0) continue;
    for (int p = 0; p < NBIN; p++) {
      int n = la.start[p+1]-la.start[p];
      if (!n) continue;
      int nq = lb.n - lb.start[c.qmin[p]];
      if (c.a == c.b && p >= c.qmin[p]) nq--;
      c.npair += (double) n*nq;
    }
    if (c.npair <= 0.0) continue;

    // first use of the channel in this cell: largest P sigma g of a
    //   sample of pairs, which do not react

    if (wc[CH_W] < 0.0) {
      int i,j,kspecies;
      double sum = 0.0;
      double wmax = 0.0;
      for (int n = 0; n < NLEARN; n++) {
        double sg = chem_pair(c,i,j);
        if (sg <= 0.0) continue;
        chem_attempt(c,i,j,1.0,1.0,np,fnum_vol,kspecies);
        sum += sg*react->prob_sum;
        wmax = MAX(wmax,sg*react->prob_sum);
      }
      wc[CH_W] = wmax;
      wc[CH_SUM] = (wmax > 0.0) ? sum/wmax : 0.0;
      wc[CH_EXCESS] = 0.0;
    }

    // at least PROBE candidate pairs per particle of the rarer species,
    //   to find reacting pairs where the known W gives few of them

    double scale = c.npair*fnum_vol*dt;
    if (c.a == c.b) scale *= 0.5;
    if (c.w < 0.0) c.w = MAX(wc[CH_W],PROBE*MIN(la.n,lb.n)/scale);

    c.rate = scale*c.w;
    if (wc[CH_EXCESS] > 0.0) c.rate *= 1.0 + wc[CH_EXCESS]/wc[CH_SUM];
  }
}

/* ----------------------------------------------------------------------
   store the state of particle IP of mixture species A, which reacts, for
     chem_refill()
------------------------------------------------------------------------- */

void CollideFP::chem_store(int a, int ip)
{
  if (nused == maxused) {
    maxused += DELTAPART;
    memory->grow(chemused,maxused,"collide:chemused");
  }
  Particle::OnePart *p = &particle->particles[ip];
  ChemState &u = chemused[nused++];
  u.a = a;
  for (int k = 0; k < 3; k++) u.v[k] = p->v[k];
  u.erot = p->erot;
  u.evib = p->evib;
}

/* ----------------------------------------------------------------------
   give a random one of the stored states to a random particle of its
     species that has not reacted
   chemdesum, chemdp = energy and momentum added to the cell by this
   not done if the particles of the cell would lose too much energy
------------------------------------------------------------------------- */

void CollideFP::chem_refill()
{
  int n = chem_random(nused);
  ChemState u = chemused[n];
  chemused[n] = chemused[--nused];

  ChemList &l = chemlist[u.a];
  if (l.n == 0) return;
  int i = chem_random(l.n);
  int ip = l.list[i];
  Particle::OnePart *p = &particle->particles[ip];
  double mass = particle->species[p->ispecies].mass;
  double *v = p->v;

  double de = 0.5*mass*(u.v[0]*u.v[0]+u.v[1]*u.v[1]+u.v[2]*u.v[2]-
                        v[0]*v[0]-v[1]*v[1]-v[2]*v[2]) +
    u.erot-p->erot + u.evib-p->evib;
  double dp[3];
  for (int k = 0; k < 3; k++) dp[k] = mass*(u.v[k]-v[k]);
  double deth = de - (chemv[0]*dp[0]+chemv[1]*dp[1]+chemv[2]*dp[2]);
  double eth = chemeth - chem_etherm(ip);
  for (int k = 0; k < 3; k++)
    eth += 0.5*mass*(u.v[k]-chemv[k])*(u.v[k]-chemv[k]);
  if (chemdeth+deth > REFILL*eth) return;
  chemeth = eth;
  chemdeth += deth;
  chemdesum += de;
  for (int k = 0; k < 3; k++) chemdp[k] += dp[k];

  chem_remove(u.a,i);
  for (int k = 0; k < 3; k++) v[k] = u.v[k];
  p->erot = u.erot;
  p->evib = u.evib;
  chem_add(u.a,ip);
}

/* ----------------------------------------------------------------------
   take the energy and momentum added by chem_refill() from all particles
     of cell Icell: shift their velocities and scale them relative to
     their mean, the internal energies stay
------------------------------------------------------------------------- */

void CollideFP::chem_conserve(int icell)
{
  Particle::OnePart *particles = particle->particles;
  Particle::Species *species = particle->species;
  int *next = particle->next;
  int first = grid->cinfo[icell].first;

  double mv[3] = {0.0,0.0,0.0}, mtot = 0.0, e = 0.0;
  for (int ip = first; ip >= 0; ip = next[ip]) {
    double *v = particles[ip].v;
    double m = species[particles[ip].ispecies].mass;
    mtot += m;
    for (int k = 0; k < 3; k++) mv[k] += m*v[k];
    e += 0.5*m*(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
  }

  double vold[3],vnew[3];
  double eold = e, enew = e - chemdesum;
  for (int k = 0; k < 3; k++) {
    vold[k] = mv[k]/mtot;
    vnew[k] = (mv[k]-chemdp[k])/mtot;
    eold -= 0.5*mtot*vold[k]*vold[k];
    enew -= 0.5*mtot*vnew[k]*vnew[k];
  }
  if (eold <= 0.0 || enew <= 0.0)
    error->one(FLERR,"Collide fp cell has no energy left after reactions");

  double f = sqrt(enew/eold);
  for (int ip = first; ip >= 0; ip = next[ip]) {
    double *v = particles[ip].v;
    for (int k = 0; k < 3; k++) v[k] = vnew[k] + f*(v[k]-vold[k]);
  }
}

/* ----------------------------------------------------------------------
   reactions of the NP particles in cell Icell during one timestep
   return the number of reactions
   the linked list and the count of the cell hold the products afterwards,
     deleted particles are in dellist of the parent class
------------------------------------------------------------------------- */

int CollideFP::chem_cell(int icell, int np)
{
  int *s2s = mixture->species2species;
  Grid::ChildInfo *cinfo = grid->cinfo;

  double volume = cinfo[icell].volume / cinfo[icell].weight;
  if (volume == 0.0) error->one(FLERR,"Collision cell volume is zero");
  double fnum_vol = update->fnum / volume;

  double boost = react->recomb_boost;
  react->recomb_boost = 1.0;

  nused = 0;
  chemdeth = chemdesum = 0.0;
  nfree = np;
  chem_sort(icell,np);
  for (int m = 0; m < nchan; m++) chan[m].w = -1.0;
  chem_rates(np,chemw[icell],fnum_vol);

  // t = time in units of the timestep
  // rates of the channels are those of the current composition

  // particles that took part in a reaction leave the lists: they react
  //   again only after the update of the Fokker-Planck model, as in
  //   Basov et al. (2025), since a product keeps the energy released by
  //   its reaction for the rest of the step, but loses it within a few
  //   collision times in the gas

  int nreaction = 0;
  int nlocal0 = particle->nlocal;
  for (int k = 0; k < 3; k++) chemdp[k] = 0.0;
  double taurate = dt_tauc[icell];
  double t = 0.0;

  while (1) {
    double total = 0.0;
    for (int m = 0; m < nchan; m++) total += chan[m].rate;
    if (total <= 0.0 && nused == 0) break;
    total += nused*taurate;
    t -= log(random->uniform()) / total;
    if (t > 1.0) break;

    // channel of the candidate pair, proportional to its rate

    int m = -1;
    double select = total*random->uniform();
    for (int n = 0; n < nchan; n++) {
      if (chan[n].rate <= 0.0) continue;
      m = n;
      select -= chan[n].rate;
      if (select < 0.0) break;
    }

    // or the refill of a state

    if (select >= 0.0 && nused) {
      chem_refill();
      chem_rates(np,chemw[icell],fnum_vol);
      continue;
    }
    if (m < 0) continue;
    ChemPair &c = chan[m];
    double *wc = &chemw[icell][m*CH_N];

    // accept with probability P sigma g / W, i.e. react if a random
    //   number times W / (sigma g) is below P
    // skip the evaluation of P if P <= 1 rules out a reaction and a
    //   larger bound

    int i,j,kspecies;
    double sg = chem_pair(c,i,j);
    if (sg <= 0.0) continue;
    double u = random->uniform();
    double r = u*c.w/sg;
    if (r >= 1.0 && sg <= c.w && sg <= wc[CH_W]) continue;
    int reaction = chem_attempt(c,i,j,u,c.w/sg,np,fnum_vol,
                                kspecies);
    double wpair = sg*react->prob_sum;

    // CH_SUM = # of reactions of the candidates up to the bound, as mean
    //   values, where a pair with sg <= W is evaluated with probability
    //   sg/W; CH_EXCESS = # of reactions above it, which are missing

    if (sg <= c.w) {
      if (r < 1.0) wc[CH_SUM] += react->prob_sum;
    } else {
      wc[CH_SUM] += MIN(wpair/c.w,1.0);
      wc[CH_EXCESS] += MAX(wpair/c.w-1.0,0.0);
    }

    // raise the bound of this step if too many reactions are above it, to
    //   the value of this pair as long as few reactions are known
    // c.w above the bound of the cell, to get enough candidate pairs,
    //   becomes that of the cell only as far as pairs reach it

    if (wpair > c.w &&
        wc[CH_EXCESS] > EXCESS*(wc[CH_SUM]+wc[CH_EXCESS])) {
      c.w = (wc[CH_SUM] < NFEW) ? wpair : MIN(wpair,WGROW*c.w);
      wc[CH_EXCESS] = 0.0;
      wc[CH_W] = c.w;
      if (!reaction) chem_rates(np,chemw[icell],fnum_vol);
    } else if (wpair > wc[CH_W] && c.w > wc[CH_W])
      wc[CH_W] = MIN(wpair,c.w);

    // forget old reactions, since the state of the cell changes

    if (wc[CH_SUM] > NSUM) {
      wc[CH_SUM] *= 0.5;
      wc[CH_EXCESS] *= 0.5;
    }

    if (!reaction) continue;

    // perform the reaction, as Collide::collisions_one() does
    // attempt() has changed only the species of I and J

    nreaction++;
    int ip = chemlist[c.a].list[i];
    int jp = chemlist[c.b].list[j];
    Particle::OnePart *ipart = &particle->particles[ip];
    Particle::OnePart *jpart = &particle->particles[jp];
    Particle::OnePart *kpart;

    Particle::OnePart iorig,jorig;
    if (update->ngas_tally) {
      memcpy(&iorig,ipart,sizeof(Particle::OnePart));
      memcpy(&jorig,jpart,sizeof(Particle::OnePart));
      iorig.ispecies = c.isp;
      jorig.ispecies = c.jsp;
    }

    chem_store(c.a,ip);
    chem_store(c.b,jp);
    perform_reaction(ipart,jpart,kpart,kspecies);

    for (int n = 0; n < update->ngas_tally; n++)
      glist_active[n]->gas_tally(icell,reaction,&iorig,&jorig,
                                 ipart,jpart,kpart);

    // change of the thermal energy of the cell

    chemeth += chem_etherm(ip) - chemepair;
    if (jpart) chemeth += chem_etherm(jp);
    else chemeth += chem_etherm(react->recomb_part3 - particle->particles) -
           chemethird;
    if (kpart) chemeth += chem_etherm(particle->nlocal-1);

    // for equal species remove the later entry first, which leaves the
    //   other one in its place

    if (c.a == c.b && i > j) {
      chem_remove(c.a,i);
      chem_remove(c.b,j);
    } else {
      chem_remove(c.b,j);
      chem_remove(c.a,i);
    }
    nfree -= 2;

    if (!jpart) {
      if (ndelete == maxdelete) {
        maxdelete += DELTADELETE;
        memory->grow(dellist,maxdelete,"collide:dellist");
      }
      dellist[ndelete++] = jp;
      np--;

      // the 3rd particle has taken up part of the energy

      ChemList &l = chemlist[s2s[react->recomb_species]];
      int k = react->recomb_part3 - particle->particles;
      int n = 0;
      while (l.list[n] != k) n++;
      chem_remove(s2s[react->recomb_species],n);
      nfree--;
    }
    if (kpart) np++;

    chem_rates(np,chemw[icell],fnum_vol);
  }

  react->recomb_boost = boost;
  react->given_random = -1.0;
  react->given_ratio = 1.0;

  if (!nreaction) return 0;

  // linked list of the cell: without the deleted particles, whose species
  //   is -1, and with the new ones, which are at the end of the particles

  particle->grow_next();
  Particle::OnePart *particles = particle->particles;
  int *next = particle->next;
  int first = -1;
  for (int ip = particle->nlocal-1; ip >= nlocal0; ip--) {
    next[ip] = first;
    first = ip;
  }
  int nextp;
  for (int ip = cinfo[icell].first; ip >= 0; ip = nextp) {
    nextp = next[ip];
    if (particles[ip].ispecies < 0) continue;
    next[ip] = first;
    first = ip;
  }
  cinfo[icell].first = first;
  cinfo[icell].count = np;

  if (chemdesum != 0.0) chem_conserve(icell);

  return nreaction;
}
