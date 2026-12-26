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

#include "random_xoshiro.h"
#include "simd4.h"

using namespace SPARTA_NS;

// 256 layers of equal area AREA, the lowest one with the tail beyond TAIL,
//   Marsaglia and Tsang (2000)

#define TAIL 3.6541528853610088
#define AREA 0.00492867323399

/* ----------------------------------------------------------------------
   the state is filled by the splitmix64 generator, as Blackman and
     Vigna (2021) recommend
------------------------------------------------------------------------- */

RanXoshiro::RanXoshiro(uint64_t seed)
{
  for (int i = 0; i < 20; i++) {
    seed += 0x9e3779b97f4a7c15ULL;
    uint64_t z = seed;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z ^= z >> 31;
    if (i < 4) s[i] = z;
    else s4[i%4][i/4-1] = z;
  }

  edge[0] = AREA / exp(-0.5*TAIL*TAIL);
  edge[1] = TAIL;
  for (int i = 1; i < 255; i++)
    edge[i+1] = sqrt(-2.0*log(AREA/edge[i] + exp(-0.5*edge[i]*edge[i])));
  edge[256] = 0.0;
  for (int i = 0; i <= 256; i++) height[i] = exp(-0.5*edge[i]*edge[i]);
  for (int i = 0; i < 256; i++) width[i] = edge[i] * TWOM53;
}

/* ----------------------------------------------------------------------
   magnitude of a Gaussian number for a position X in layer I that is not
     inside the next layer: accept it below the density, else draw again
     from all layers; layer 0 returns a number from the tail
------------------------------------------------------------------------- */

double RanXoshiro::outside(int i, double x)
{
  while (1) {
    if (i == 0) {
      double a,b;
      do {
        a = -log(1.0-uniform()) / TAIL;
        b = -log(1.0-uniform());
      } while (2.0*b < a*a);
      return TAIL + a;
    }
    double y = height[i] + uniform()*(height[i+1]-height[i]);
    if (y < exp(-0.5*x*x)) return x;

    uint64_t u = next();
    i = static_cast<int> (u & 255);
    x = static_cast<double> (u >> 11) * width[i];
    if (x < edge[i+1]) return x;
  }
}

static SIMD_INLINE uvec4 rotl4(const uvec4 &x, int k)
{
  return (x << k) | (x >> (64-k));
}

/* ----------------------------------------------------------------------
   N Gaussian numbers in X, which has room for N rounded up to a multiple of 4
   as gaussian() for one number, but with the upper 52 bits as position,
     which become the fraction of a number in [1,2) without a conversion
------------------------------------------------------------------------- */

SIMD_CLONES
void RanXoshiro::gaussian(int n, double *x)
{
  uvec4 s0 = loadu4(s4[0]), s1 = loadu4(s4[1]), s2 = loadu4(s4[2]),
    s3 = loadu4(s4[3]);

  for (int k = 0; k < n; k += 4) {
    uvec4 u = rotl4(s0+s3,23) + s0;
    uvec4 t = s1 << 17;
    s2 = s2 ^ s0;
    s3 = s3 ^ s1;
    s1 = s1 ^ s2;
    s0 = s0 ^ s3;
    s2 = s2 ^ t;
    s3 = rotl4(s3,45);

    // edges of the layer and of the next one

    const double *e0 = &edge[u[0] & 255], *e1 = &edge[u[1] & 255];
    const double *e2 = &edge[u[2] & 255], *e3 = &edge[u[3] & 255];
    vec4 lo = make4(e0[0],e1[0],e2[0],e3[0]);
    vec4 hi = make4(e0[1],e1[1],e2[1],e3[1]);
    uint64_t one = 0x3ff0000000000000ULL;       // bits of 1.0
    vec4 y = (bits4((u >> 12) | one) - 1.0) * lo;
    store4(&x[k],bits4(bitsu4(y) | ((u & 256) << 55)));

    if (any_le4(hi,y))
      for (int l = 0; l < 4; l++)
        if (y[l] >= hi[l])
          x[k+l] = flip(outside(static_cast<int> (u[l] & 255),y[l]),u[l]);
  }

  storeu4(s4[0],s0); storeu4(s4[1],s1); storeu4(s4[2],s2); storeu4(s4[3],s3);
}
