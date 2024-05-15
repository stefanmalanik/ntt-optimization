#pragma once

#include "globals.h"
#include <vector>

ull modpow(ull base, ull exp, ull modulus);

void bit_reverse_permute(std::vector<ll> &a, int bits);

std::vector<ll> get_roots_of_unity(int n_exp, ll q, ll gg);

std::vector<ll> roots_array(ll w, ll q, int log2n);

ull inverse(ull x, ull y);
