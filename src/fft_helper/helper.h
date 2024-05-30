#pragma once

#include "globals.h"
#include <vector>

ull modpow(ull base, ull exp, ull modulus);

void bit_reverse_permute(ll *a, int n, int bits);

// std::vector<ll> get_roots_of_unity(int n_exp, ll q, ll gg);

void roots_array(ll w, ll q, ll* g, int n);

ull inverse(ull x, ull y);
