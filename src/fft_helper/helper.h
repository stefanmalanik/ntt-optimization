#pragma once

#include "globals.h"
#include <vector>

ULL modpow(ULL base, ULL exp, ULL modulus);

void bit_reverse_permute(DAT *a, SIZ n, SIZ bits);

void efficient_bit_reverse_permute(DAT *a, SIZ bits);

// std::vector<ll> get_roots_of_unity(SIZ n_exp, ll q, ll gg);

void roots_array(DAT w, DAT q, DAT* g, SIZ n);

ULL inverse(ULL x, ULL y);
