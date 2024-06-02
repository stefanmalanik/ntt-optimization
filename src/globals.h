#pragma once
#include <cstddef>
#include <type_traits>

typedef unsigned long long ULL;
typedef unsigned long long DAT;

typedef std::size_t SIZ;

using SIZ_SIGNED = std::make_signed<SIZ>::type;

#define FORCE_INLINE __attribute__((always_inline)) inline


SIZ constexpr ALIGNMENT = 256 / 8;
