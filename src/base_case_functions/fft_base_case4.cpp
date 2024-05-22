#include "../functions/base_cases.h"

void Base_cases::fft_base_case4(ll* curr_x, ll* curr_y, int stride)
{
	// Stage 1: 
	ll x0 = curr_x[0];
	ll x1 = curr_x[1 * stride];
	ll x2 = curr_x[2 * stride];
	ll x3 = curr_x[3 * stride];

	// Stage 2: 
	ll g4_1 = reduce(g[n >> 2] * r2);

	ll x0p = x0 + x2;
	ll x0m = x0 + 2*q - x2;
	ll x1p = x1 + x3;
	ll x1m = reduce((x1 + 2*q - x3) * g4_1);

	// Stage 3: 
	curr_y[0] = x0p + x1p;
	curr_y[1] = x0m + x1m;
	curr_y[2] = x0p + 2*q - x1p;
	curr_y[3] = x0m + 2*q - x1m;

}
