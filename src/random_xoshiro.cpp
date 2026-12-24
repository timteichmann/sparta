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
  for (int i = 0; i < 4; i++) {
    seed += 0x9e3779b97f4a7c15ULL;
    uint64_t z = seed;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    s[i] = z ^ (z >> 31);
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

/* ----------------------------------------------------------------------
   N Gaussian numbers in X, the same as from N calls of gaussian()
   faster, since the state stays in local variables
------------------------------------------------------------------------- */

void RanXoshiro::gaussian(int n, double *x)
{
  uint64_t s0 = s[0], s1 = s[1], s2 = s[2], s3 = s[3];

  for (int k = 0; k < n; k++) {
    uint64_t u = rotl(s0+s3,23) + s0;
    uint64_t t = s1 << 17;
    s2 ^= s0;
    s3 ^= s1;
    s1 ^= s2;
    s0 ^= s3;
    s2 ^= t;
    s3 = rotl(s3,45);

    int i = static_cast<int> (u & 255);
    double y = static_cast<double> (static_cast<int64_t> (u >> 11)) * width[i];
    if (y >= edge[i+1]) {
      s[0] = s0; s[1] = s1; s[2] = s2; s[3] = s3;
      y = outside(i,y);
      s0 = s[0]; s1 = s[1]; s2 = s[2]; s3 = s[3];
    }
    x[k] = flip(y,u);
  }

  s[0] = s0; s[1] = s1; s[2] = s2; s[3] = s3;
}
