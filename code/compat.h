// MSVC compatibility for GCC builtins for building with Microsoft C++
#pragma once
#include <intrin.h>
static inline int __builtin_popcount(unsigned x){return (int)__popcnt(x);}
static inline int __builtin_ctz(unsigned x){unsigned long i;_BitScanForward(&i,x);return (int)i;}
static inline int __builtin_clz(unsigned x){unsigned long i;_BitScanReverse(&i,x);return 31-(int)i;}
static inline int __builtin_popcountll(unsigned long long x){return (int)__popcnt64(x);}
static inline int __builtin_ctzll(unsigned long long x){unsigned long i;_BitScanForward64(&i,x);return (int)i;}
