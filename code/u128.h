// Minimal unsigned 128-bit integer for Microsoft C++ (nonnegative values only), used by gram.cpp and discount.cpp.
#pragma once
#include <intrin.h>
#include <cassert>
struct U128 {
  unsigned long long lo=0, hi=0;
  U128() {}
  U128(long long v){ assert(v>=0); lo=(unsigned long long)v; hi=0; }
  U128 operator*(long long m) const { assert(m>=0); unsigned long long h1; unsigned long long l=_umul128(lo,(unsigned long long)m,&h1);
    unsigned long long h2; unsigned long long l2=_umul128(hi,(unsigned long long)m,&h2); assert(h2==0); U128 r; r.lo=l; r.hi=h1+l2; assert(r.hi>=h1); return r; }
  U128& operator+=(const U128& o){ unsigned long long l=lo+o.lo; hi+=o.hi+(l<lo?1:0); lo=l; return *this; }
  bool operator>(const U128& o) const { return hi!=o.hi? hi>o.hi : lo>o.lo; }
};
