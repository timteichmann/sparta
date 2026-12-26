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

#ifndef SPARTA_RAN_XOSHIRO_H
#define SPARTA_RAN_XOSHIRO_H

#include "math.h"
#include "stdint.h"
#include "string.h"

namespace SPARTA_NS {

// fast random numbers for loops that need several per particle
// xoshiro256++ generator, Blackman and Vigna (2021),
//   doi:10.1145/3460772
// Gaussian numbers by the ziggurat method of Marsaglia and Tsang (2000),
//   doi:10.18637/jss.v005.i08, with 256 layers; the layer, the sign and
//   the position use separate bits of a 64-bit number
// arrays of Gaussian numbers come from 4 more generators, advanced together
//   with vector instructions, except those outside the next layer

class RanXoshiro {
 public:
  RanXoshiro(uint64_t);
  ~RanXoshiro() {}

  // uniform in [0,1)

  double uniform() {return static_cast<double> (next() >> 11) * TWOM53;}

  // Gaussian with zero mean and unit variance

  double gaussian() {
    uint64_t u = next();
    int i = static_cast<int> (u & 255);
    double x = static_cast<double> (static_cast<int64_t> (u >> 11)) * width[i];
    if (x >= edge[i+1]) x = outside(i,x);
    return flip(x,u);
  }

  // N Gaussian numbers, writes up to the next multiple of 4

  void gaussian(int, double *);

 private:
  static constexpr double TWOM53 = 1.0/9007199254740992.0;   // 2^-53
  uint64_t s[4];
  uint64_t s4[4][4];      // state of the 4 generators for arrays
  double edge[257];       // right edge of each layer, edge[1] = start of
                          //   the tail, edge[256] = 0
  double height[257];     // exp(-x^2/2) at the edges
  double width[256];      // edge / 2^53

  static uint64_t rotl(uint64_t x, int k) {return (x << k) | (x >> (64-k));}

  uint64_t next() {
    uint64_t r = rotl(s[0]+s[3],23) + s[0];
    uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3],45);
    return r;
  }

  // X >= 0 with the sign given by bit 8 of U, without a branch, which could
  //   not be predicted

  static double flip(double x, uint64_t u) {
    uint64_t b;
    memcpy(&b,&x,sizeof(double));
    b |= (u & 256) << 55;
    memcpy(&x,&b,sizeof(double));
    return x;
  }

  double outside(int, double);
};

}

#endif
