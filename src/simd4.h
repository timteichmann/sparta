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

#ifndef SPARTA_SIMD4_H
#define SPARTA_SIMD4_H

#include "math.h"
#include "stdint.h"
#include "string.h"
#ifdef __SSE2__
#include "emmintrin.h"
#endif

// vectors of 4 doubles and of 4 64-bit integers for loops that compilers do
//   not vectorize, such as sums
// with GCC and compatible compilers, their vector extension, which works for
//   any instruction set, else arrays
// SIMD_CLONES before a function: also compile it for AVX2 and select the
//   version when the program starts; the AVX2 version does not use the
//   fused multiply-add instructions, so both give the same results

#if defined(__GNUC__) && !defined(SPARTA_NO_SIMD4)

#define SIMD_INLINE inline __attribute__((always_inline))

#if !defined(__clang__) && defined(__x86_64__) && defined(__gnu_linux__) && \
  !defined(__AVX2__) && !defined(__SANITIZE_ADDRESS__) && \
  !defined(__SANITIZE_THREAD__) && !defined(__INTEL_COMPILER) && \
  !defined(__NVCOMPILER)
#define SIMD_CLONES __attribute__((target_clones("avx2","default")))
#else
#define SIMD_CLONES
#endif

// the functions below are always inlined, so their ABI does not matter

#pragma GCC diagnostic ignored "-Wpsabi"

namespace SPARTA_NS {

typedef double vec4 __attribute__((vector_size(32),aligned(8),may_alias));
typedef uint64_t uvec4 __attribute__((vector_size(32),aligned(8),may_alias));

static SIMD_INLINE vec4 set4(double a) {vec4 v = {a,a,a,a}; return v;}
static SIMD_INLINE vec4 make4(double a, double b, double c, double d) {
  vec4 v = {a,b,c,d}; return v;}
static SIMD_INLINE vec4 load4(const double *p) {return *(const vec4 *) p;}
static SIMD_INLINE void store4(double *p, const vec4 &v) {*(vec4 *) p = v;}
static SIMD_INLINE uvec4 loadu4(const uint64_t *p) {return *(const uvec4 *) p;}
static SIMD_INLINE void storeu4(uint64_t *p, const uvec4 &v) {
  *(uvec4 *) p = v;}

// the same bits as the other type

static SIMD_INLINE vec4 bits4(const uvec4 &a) {return (vec4) a;}
static SIMD_INLINE uvec4 bitsu4(const vec4 &a) {return (uvec4) a;}

// A > B ? X : Y

static SIMD_INLINE vec4 where_gt4(const vec4 &a, const vec4 &b,
                                  const vec4 &x, const vec4 &y) {
  uvec4 m = (uvec4) (a > b);
  return (vec4) ((m & (uvec4) x) | (~m & (uvec4) y));
}

}

#else

#define SIMD_INLINE inline
#define SIMD_CLONES

namespace SPARTA_NS {

template <typename T> struct Array4 {
  T a[4];
  T &operator[](int i) {return a[i];}
  const T &operator[](int i) const {return a[i];}
};

typedef Array4<double> vec4;
typedef Array4<uint64_t> uvec4;

#define SPARTA_OP4(OP) \
  static inline vec4 operator OP (const vec4 &x, const vec4 &y) { \
    vec4 r; for (int i = 0; i < 4; i++) r.a[i] = x.a[i] OP y.a[i]; return r;} \
  static inline vec4 operator OP (const vec4 &x, double y) { \
    vec4 r; for (int i = 0; i < 4; i++) r.a[i] = x.a[i] OP y; return r;} \
  static inline vec4 operator OP (double x, const vec4 &y) { \
    vec4 r; for (int i = 0; i < 4; i++) r.a[i] = x OP y.a[i]; return r;}
SPARTA_OP4(+)
SPARTA_OP4(-)
SPARTA_OP4(*)
SPARTA_OP4(/)
#undef SPARTA_OP4

#define SPARTA_OPU4(OP) \
  static inline uvec4 operator OP (const uvec4 &x, const uvec4 &y) { \
    uvec4 r; for (int i = 0; i < 4; i++) r.a[i] = x.a[i] OP y.a[i]; \
    return r;} \
  static inline uvec4 operator OP (const uvec4 &x, uint64_t y) { \
    uvec4 r; for (int i = 0; i < 4; i++) r.a[i] = x.a[i] OP y; return r;}
SPARTA_OPU4(+)
SPARTA_OPU4(^)
SPARTA_OPU4(|)
SPARTA_OPU4(&)
SPARTA_OPU4(<<)
SPARTA_OPU4(>>)
#undef SPARTA_OPU4

static inline uvec4 loadu4(const uint64_t *p) {
  uvec4 v = {{p[0],p[1],p[2],p[3]}}; return v;}
static inline void storeu4(uint64_t *p, const uvec4 &v) {
  for (int i = 0; i < 4; i++) p[i] = v[i];}
static inline vec4 bits4(const uvec4 &a) {
  vec4 r; memcpy(&r,&a,sizeof(vec4)); return r;}
static inline uvec4 bitsu4(const vec4 &a) {
  uvec4 r; memcpy(&r,&a,sizeof(vec4)); return r;}

static inline vec4 &operator+=(vec4 &x, const vec4 &y) {return x = x+y;}

static inline vec4 set4(double a) {vec4 v = {{a,a,a,a}}; return v;}
static inline vec4 make4(double a, double b, double c, double d) {
  vec4 v = {{a,b,c,d}}; return v;}
static inline vec4 load4(const double *p) {
  vec4 v = {{p[0],p[1],p[2],p[3]}}; return v;}
static inline void store4(double *p, const vec4 &v) {
  for (int i = 0; i < 4; i++) p[i] = v[i];}
static inline vec4 where_gt4(const vec4 &a, const vec4 &b,
                             const vec4 &x, const vec4 &y) {
  vec4 r; for (int i = 0; i < 4; i++) r[i] = (a[i] > b[i]) ? x[i] : y[i];
  return r;}

}

#endif

namespace SPARTA_NS {

static SIMD_INLINE vec4 max4(const vec4 &a, const vec4 &b) {
  return where_gt4(a,b,a,b);
}
static SIMD_INLINE vec4 min4(const vec4 &a, const vec4 &b) {
  return where_gt4(a,b,b,a);
}

// A where M > 0, else 0, also if A is not a number

static SIMD_INLINE vec4 keep4(const vec4 &a, const vec4 &m) {
  vec4 zero = set4(0.0);
  return where_gt4(m,zero,a,zero);
}

// 1 if A <= B, or is not a number, in any place

static SIMD_INLINE int any_le4(const vec4 &a, const vec4 &b) {
#if defined(__SSE2__) && defined(__GNUC__) && !defined(SPARTA_NO_SIMD4)
  uvec4 m = (uvec4) (a > b);
  __m128i lo = _mm_set_epi64x(m[1],m[0]), hi = _mm_set_epi64x(m[3],m[2]);
  return _mm_movemask_epi8(_mm_and_si128(lo,hi)) != 0xffff;
#else
  return !((a[0] > b[0]) & (a[1] > b[1]) & (a[2] > b[2]) & (a[3] > b[3]));
#endif
}

static SIMD_INLINE double add4(const vec4 &a) {
  return (a[0]+a[1]) + (a[2]+a[3]);
}

static SIMD_INLINE vec4 sqrt4(const vec4 &a) {
#if defined(__SSE2__) && defined(__GNUC__) && !defined(SPARTA_NO_SIMD4)
  __m128d lo = {a[0],a[1]}, hi = {a[2],a[3]};
  lo = _mm_sqrt_pd(lo);
  hi = _mm_sqrt_pd(hi);
  vec4 r = {lo[0],lo[1],hi[0],hi[1]};
#else
  vec4 r;
  for (int i = 0; i < 4; i++) r[i] = sqrt(a[i]);
#endif
  return r;
}

}

#endif
