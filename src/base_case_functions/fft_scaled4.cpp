#include "../functions/base_cases.h"

void Base_cases::fft_scaled4(ll* curr_y, int stride, int k, int curr_n)
{
	// Stage 1: 
	ll x0 = curr_y[0];
	ll x1 = reduce(curr_y[1 * stride] * reduce(g[n/curr_n*k*1] * r2));
	ll x2 = reduce(curr_y[2 * stride] * reduce(g[n/curr_n*k*2] * r2));
	ll x3 = reduce(curr_y[3 * stride] * reduce(g[n/curr_n*k*3] * r2));

	// Stage 2: 
	ll g4_1 = reduce(g[n >> 2] * r2);

	ll x0p = x0 + x2;
	ll x0m = x0 + 2*q - x2;
	ll x1p = x1 + x3;
	ll x1m = reduce((x1 + 2*q - x3) * g4_1);

	// Stage 3: 
	curr_y[0] = x0p + x1p;
	curr_y[1 * stride] = x0m + x1m;
	curr_y[2 * stride] = x0p + 2*q - x1p;
	curr_y[3 * stride] = x0m + 2*q - x1m;

}
