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

#include "math.h"
#include "collide_fp_kernels.h"
#include "simd4.h"

using namespace SPARTA_NS;
using namespace FPKernels;

#define TINY 1.0e-300

// > 0 for the particles of a block from I on, 0 for the padding, for keep4()

static SIMD_INLINE vec4 lanes(int i, int n)
{
  vec4 m;
  for (int l = 0; l < NLANE; l++) m[l] = (i+l < n) ? 1.0 : 0.0;
  return m;
}

/* ----------------------------------------------------------------------
   sums S of the N vectors V
------------------------------------------------------------------------- */

SIMD_CLONES
void FPKernels::sum3(int n, const double * const *v, double *s)
{
  vec4 a = set4(0.0), b = set4(0.0), c = set4(0.0);
  for (int i = 0; i < n; i += NLANE) {
    vec4 x = load4(&v[0][i]), y = load4(&v[1][i]), z = load4(&v[2][i]);
    if (i+NLANE > n) {
      vec4 m = lanes(i,n);
      x = keep4(x,m); y = keep4(y,m); z = keep4(z,m);
    }
    a += x; b += y; c += z;
  }
  s[0] = add4(a); s[1] = add4(b); s[2] = add4(c);
}

/* ----------------------------------------------------------------------
   subtract V0 from the N vectors V and set the padding to 0
------------------------------------------------------------------------- */

SIMD_CLONES
void FPKernels::shift(int n, double * const *v, const double *v0)
{
  for (int d = 0; d < 3; d++) {
    double *x = v[d];
    vec4 a = set4(v0[d]);
    for (int i = 0; i < n; i += NLANE) store4(&x[i],load4(&x[i])-a);
    for (int i = n; i < padded(n); i++) x[i] = 0.0;
  }
}

/* ----------------------------------------------------------------------
   sums S over the N vectors V relative to V0: x,y,z,xx,yy,zz,xy,xz,yz
------------------------------------------------------------------------- */

SIMD_CLONES
void FPKernels::moments(int n, const double * const *v, const double *v0,
                        double *s)
{
  vec4 t[9];
  for (int k = 0; k < 9; k++) t[k] = set4(0.0);
  vec4 a = set4(v0[0]), b = set4(v0[1]), c = set4(v0[2]);
  for (int i = 0; i < n; i += NLANE) {
    vec4 x = load4(&v[0][i])-a, y = load4(&v[1][i])-b, z = load4(&v[2][i])-c;
    if (i+NLANE > n) {
      vec4 m = lanes(i,n);
      x = keep4(x,m); y = keep4(y,m); z = keep4(z,m);
    }
    t[0] += x; t[1] += y; t[2] += z;
    t[3] += x*x; t[4] += y*y; t[5] += z*z;
    t[6] += x*y; t[7] += x*z; t[8] += y*z;
  }
  for (int k = 0; k < 9; k++) s[k] = add4(t[k]);
}

/* ----------------------------------------------------------------------
   sums S over the products up to 4th order of the N vectors V, whose padding
     is 0: x,y,z, xx,yy,zz,xy,xz,yz, xxx,xxy,xxz,xyy,xyz,xzz,yyy,yyz,yzz,zzz,
     and c^2 times xx,yy,zz,xy,xz,yz
------------------------------------------------------------------------- */

SIMD_CLONES
void FPKernels::moments4(int n, const double * const *v, double *s)
{
  vec4 t[25];
  for (int k = 0; k < 25; k++) t[k] = set4(0.0);
  for (int i = 0; i < n; i += NLANE) {
    vec4 x = load4(&v[0][i]), y = load4(&v[1][i]), z = load4(&v[2][i]);
    vec4 xx = x*x, yy = y*y, zz = z*z;
    vec4 xy = x*y, xz = x*z, yz = y*z;
    vec4 c2 = xx+yy+zz;
    t[0] += x; t[1] += y; t[2] += z;
    t[3] += xx; t[4] += yy; t[5] += zz;
    t[6] += xy; t[7] += xz; t[8] += yz;
    t[9] += xx*x; t[10] += xx*y; t[11] += xx*z;
    t[12] += yy*x; t[13] += xy*z; t[14] += zz*x;
    t[15] += yy*y; t[16] += yy*z; t[17] += zz*y; t[18] += zz*z;
    t[19] += c2*xx; t[20] += c2*yy; t[21] += c2*zz;
    t[22] += c2*xy; t[23] += c2*xz; t[24] += c2*yz;
  }
  for (int k = 0; k < 25; k++) s[k] = add4(t[k]);
}

/* ----------------------------------------------------------------------
   Sums for blocks of vectors, whose padding is 0
------------------------------------------------------------------------- */

struct Sums4 {
  vec4 t[9];

  SIMD_INLINE Sums4() {for (int k = 0; k < 9; k++) t[k] = set4(0.0);}

  SIMD_INLINE void add(const vec4 &x, const vec4 &y, const vec4 &z,
                       const vec4 &a, const vec4 &b, const vec4 &c) {
    t[0] += x; t[1] += y; t[2] += z;
    t[3] += a; t[4] += b; t[5] += c;
    t[6] += x*x + y*y + z*z;
    t[7] += x*a + y*b + z*c;
    t[8] += a*a + b*b + c*c;
  }

  SIMD_INLINE void get(Sums &s) {
    for (int d = 0; d < 3; d++) {
      s.v[d] = add4(t[d]);
      s.w[d] = add4(t[3+d]);
    }
    s.vv = add4(t[6]);
    s.vw = add4(t[7]);
    s.ww = add4(t[8]);
  }
};

/* ----------------------------------------------------------------------
   Sums S of the N vectors V and W
------------------------------------------------------------------------- */

SIMD_CLONES
void FPKernels::sums(int n, const double * const *v, const double * const *w,
                     Sums &s)
{
  Sums4 t;
  for (int i = 0; i < n; i += NLANE) {
    vec4 x = load4(&v[0][i]), y = load4(&v[1][i]), z = load4(&v[2][i]);
    vec4 a = load4(&w[0][i]), b = load4(&w[1][i]), c = load4(&w[2][i]);
    if (i+NLANE > n) {
      vec4 m = lanes(i,n);
      x = keep4(x,m); y = keep4(y,m); z = keep4(z,m);
      a = keep4(a,m); b = keep4(b,m); c = keep4(c,m);
    }
    t.add(x,y,z,a,b,c);
  }
  t.get(s);
}

/* ----------------------------------------------------------------------
   decayed velocities, from and to V, and noise, from the Gaussian random
     numbers in W, to W, with the coefficients U, for N particles
   S = their sums
------------------------------------------------------------------------- */

SIMD_CLONES
void FPKernels::update(int n, double * const *v, double * const *w,
                       const Update &u, Sums &s)
{
  Sums4 t;
  const double *h = u.map, *l = u.chol;
  for (int i = 0; i < n; i += NLANE) {
    vec4 x = load4(&v[0][i])-u.uref[0], y = load4(&v[1][i])-u.uref[1],
      z = load4(&v[2][i])-u.uref[2];
    vec4 d2 = x*x + y*y + z*z - u.c2;
    vec4 vx = u.shift[0] + h[0]*x + h[1]*y + h[2]*z + u.gd[0]*d2;
    vec4 vy = u.shift[1] + h[3]*x + h[4]*y + h[5]*z + u.gd[1]*d2;
    vec4 vz = u.shift[2] + h[6]*x + h[7]*y + h[8]*z + u.gd[2]*d2;
    vec4 g0 = load4(&w[0][i]), g1 = load4(&w[1][i]), g2 = load4(&w[2][i]);
    vec4 wx = l[0]*g0;
    vec4 wy = l[1]*g0 + l[2]*g1;
    vec4 wz = l[3]*g0 + l[4]*g1 + l[5]*g2;
    if (i+NLANE > n) {
      vec4 m = lanes(i,n);
      vx = keep4(vx,m); vy = keep4(vy,m); vz = keep4(vz,m);
      wx = keep4(wx,m); wy = keep4(wy,m); wz = keep4(wz,m);
    }
    store4(&v[0][i],vx); store4(&v[1][i],vy); store4(&v[2][i],vz);
    store4(&w[0][i],wx); store4(&w[1][i],wy); store4(&w[2][i],wz);
    t.add(vx,vy,vz,wx,wy,wz);
  }
  t.get(s);
}

/* ----------------------------------------------------------------------
   the same with the polynomials of U at the positions X of the particles
   KTR = k T_rot, QVIB = q_vib of each particle
   ED = sum of d^2, EW = sum of the expected w^2
------------------------------------------------------------------------- */

SIMD_CLONES
void FPKernels::update_poly(int n, const double * const *x0,
                            double * const *v, double * const *w,
                            const PolyUpdate &p, double *ktr, double *qvib,
                            double &ed, double &ew, Sums &s)
{
  const Update &u = p.u;
  const double *h = u.map, *lc = u.chol;
  int nx = p.ord[0]+1, ny = p.ord[1]+1, nz = p.ord[2]+1;
  int nk = nx*ny*nz;
  double trc = 0.0;
  for (int k = 0; k < 6; k++) trc += lc[k]*lc[k];

  Sums4 t;
  vec4 esum = set4(0.0), wsum = set4(0.0);
  vec4 zero = set4(0.0), tiny = set4(TINY);

  for (int i = 0; i < n; i += NLANE) {

    // products of the powers of the position, phi[k]

    vec4 phi[125];
    phi[0] = set4(1.0);
    int m = 1;
    if (nx > 1) {
      vec4 xi = (load4(&x0[0][i])-p.mid[0])*p.hinv[0];
      for (; m < nx; m++) phi[m] = phi[m-1]*xi;
    }
    if (ny > 1) {
      vec4 xi = (load4(&x0[1][i])-p.mid[1])*p.hinv[1];
      for (; m < nx*ny; m++) phi[m] = phi[m-nx]*xi;
    }
    if (nz > 1) {
      vec4 xi = (load4(&x0[2][i])-p.mid[2])*p.hinv[2];
      for (; m < nk; m++) phi[m] = phi[m-nx*ny]*xi;
    }

    vec4 val[NPQ];
    for (int q = 0; q < p.nq; q++) {
      const double *c = p.poly[q];
      vec4 f = phi[0]*c[0];
      for (int k = 1; k < nk; k++) f += phi[k]*c[k];
      val[q] = f;
    }

    // Cholesky factors of Lambda, xx,yy,zz,xy,xz,yz

    vec4 *lam = &val[NPU];
    vec4 l0 = sqrt4(max4(lam[0],tiny));
    vec4 inv = 1.0/l0;
    vec4 l1 = lam[3]*inv;
    vec4 d1 = lam[1] - l1*l1;
    vec4 l2 = sqrt4(max4(d1,tiny));
    vec4 l3 = lam[4]*inv;
    vec4 l4 = (lam[5] - l3*l1)/l2;
    vec4 d2 = lam[2] - l3*l3 - l4*l4;
    vec4 l5 = sqrt4(max4(d2,tiny));
    vec4 tr = lam[0]+lam[1]+lam[2];
    vec4 ux = val[0]+u.shift[0], uy = val[1]+u.shift[1],
      uz = val[2]+u.shift[2];

    vec4 dmin = min4(lam[0],min4(d1,d2));
    if (i+NLANE > n) dmin = where_gt4(lanes(i,n),zero,dmin,set4(1.0));
    if (any_le4(dmin,zero)) {
      l0 = where_gt4(dmin,zero,l0,set4(lc[0]));
      l1 = where_gt4(dmin,zero,l1,set4(lc[1]));
      l2 = where_gt4(dmin,zero,l2,set4(lc[2]));
      l3 = where_gt4(dmin,zero,l3,set4(lc[3]));
      l4 = where_gt4(dmin,zero,l4,set4(lc[4]));
      l5 = where_gt4(dmin,zero,l5,set4(lc[5]));
      tr = where_gt4(dmin,zero,tr,set4(trc));
      ux = where_gt4(dmin,zero,ux,set4(p.ushift[0]));
      uy = where_gt4(dmin,zero,uy,set4(p.ushift[1]));
      uz = where_gt4(dmin,zero,uz,set4(p.ushift[2]));
    }

    vec4 cx = load4(&v[0][i]), cy = load4(&v[1][i]), cz = load4(&v[2][i]);
    vec4 x = cx-u.uref[0], y = cy-u.uref[1], z = cz-u.uref[2];
    vec4 c2 = x*x + y*y + z*z - u.c2;
    vec4 dx = ux + p.a*cx, dy = uy + p.a*cy, dz = uz + p.a*cz;
    vec4 vx = dx + h[0]*x + h[1]*y + h[2]*z + u.gd[0]*c2;
    vec4 vy = dy + h[3]*x + h[4]*y + h[5]*z + u.gd[1]*c2;
    vec4 vz = dz + h[6]*x + h[7]*y + h[8]*z + u.gd[2]*c2;
    vec4 e = dx*dx + dy*dy + dz*dz;

    vec4 g0 = p.b*load4(&w[0][i]), g1 = p.b*load4(&w[1][i]),
      g2 = p.b*load4(&w[2][i]);
    vec4 wx = l0*g0;
    vec4 wy = l1*g0 + l2*g1;
    vec4 wz = l3*g0 + l4*g1 + l5*g2;

    if (i+NLANE > n) {
      vec4 mask = lanes(i,n);
      vx = keep4(vx,mask); vy = keep4(vy,mask); vz = keep4(vz,mask);
      wx = keep4(wx,mask); wy = keep4(wy,mask); wz = keep4(wz,mask);
      e = keep4(e,mask);
      tr = keep4(tr,mask);
    }
    store4(&v[0][i],vx); store4(&v[1][i],vy); store4(&v[2][i],vz);
    store4(&w[0][i],wx); store4(&w[1][i],wy); store4(&w[2][i],wz);
    t.add(vx,vy,vz,wx,wy,wz);
    esum += e;
    wsum += tr;

    if (p.nq > NPKTR) {
      vec4 k = val[NPKTR], own = set4(p.ktr);
      store4(&ktr[i],(p.fixed && p.ktr <= 0.0) ? own :
             where_gt4(zero,k,own,k));
    }
    if (p.nq > NPLEV) {
      vec4 f = val[NPLEV], own = set4(p.qvib);
      vec4 q = max4(f,zero);
      q = q/(1.0+q);
      store4(&qvib[i],(p.fixed && p.qvib <= 0.0) ? own :
             where_gt4(zero,f,own,q));
    }
  }

  t.get(s);
  ed = add4(esum);
  ew = p.b*p.b*add4(wsum);
}

/* ----------------------------------------------------------------------
   N vectors V = U + FV V + FW W
   S = sums of the new x, y, z and of their squares
------------------------------------------------------------------------- */

SIMD_CLONES
void FPKernels::combine(int n, double * const *v, const double * const *w,
                        const double *u, double fv, double fw, double *s)
{
  vec4 a = set4(0.0), b = set4(0.0), c = set4(0.0), e = set4(0.0);
  for (int i = 0; i < n; i += NLANE) {
    vec4 x = u[0] + fv*load4(&v[0][i]) + fw*load4(&w[0][i]);
    vec4 y = u[1] + fv*load4(&v[1][i]) + fw*load4(&w[1][i]);
    vec4 z = u[2] + fv*load4(&v[2][i]) + fw*load4(&w[2][i]);
    if (i+NLANE > n) {
      vec4 m = lanes(i,n);
      x = keep4(x,m); y = keep4(y,m); z = keep4(z,m);
    }
    store4(&v[0][i],x); store4(&v[1][i],y); store4(&v[2][i],z);
    a += x; b += y; c += z;
    e += x*x + y*y + z*z;
  }
  s[0] = add4(a); s[1] = add4(b); s[2] = add4(c); s[3] = add4(e);
}

/* ----------------------------------------------------------------------
   sum of the N values X
------------------------------------------------------------------------- */

SIMD_CLONES
double FPKernels::sum(int n, const double *x)
{
  vec4 a = set4(0.0);
  for (int i = 0; i < n; i += NLANE) {
    if (i+NLANE > n) a += keep4(load4(&x[i]),lanes(i,n));
    else a += load4(&x[i]);
  }
  return add4(a);
}

/* ----------------------------------------------------------------------
   rotational energies ENEW of N particles from EOLD, the sum of the squares
     of XIROT variables, see CollideFP::fp_internal()
   G = XIROT blocks of padded(N) Gaussian random numbers
   PKTR = k T_rot of each particle, or NULL if it is KTR for all
   A, B = decay and noise factor
   return the sum of ENEW
------------------------------------------------------------------------- */

SIMD_CLONES
double FPKernels::rotation(int n, int xirot, const double *eold,
                           const double *g, double *enew, const double *pktr,
                           double ktr, double a, double b)
{
  int np = padded(n);
  vec4 zero = set4(0.0), esum = zero;
  vec4 var = set4(0.5*((ktr > 0.0) ? ktr : 0.0)*b*b);
  vec4 sigma = sqrt4(var);
  for (int i = 0; i < n; i += NLANE) {
    if (pktr) {
      var = 0.5*b*b*max4(load4(&pktr[i]),zero);
      sigma = sqrt4(var);
    }
    vec4 r = a*sqrt4(max4(load4(&eold[i]),zero)) + sigma*load4(&g[i]);
    vec4 e = r*r;
    if (xirot > 1) {
      vec4 g2 = load4(&g[np+i]);
      vec4 q = g2*g2;
      for (int k = 2; k < xirot; k++) {
        g2 = load4(&g[k*np+i]);
        q += g2*g2;
      }
      e += var*q;
    }
    store4(&enew[i],e);
    if (i+NLANE > n) e = keep4(e,lanes(i,n));
    esum += e;
  }
  return add4(esum);
}
