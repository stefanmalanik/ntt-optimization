#pragma once
#include <cstddef>
#include <cstdint>
#include <type_traits>

typedef unsigned long long ULL;
typedef long long LL;
typedef uint64_t DAT;

typedef std::size_t SIZ;
typedef unsigned __int128 __uint128_t;

using SIZ_SIGNED = std::make_signed<SIZ>::type;

#define FORCE_INLINE __attribute__((always_inline)) inline


SIZ constexpr ALIGNMENT = 256 / 8;

