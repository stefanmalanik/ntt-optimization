#include "../functions/base_cases.h"

void Base_cases::fft_scaled2(ll* curr_y, int stride, int k, int curr_n)
{
	// Stage 1: 
	ll x0 = curr_y[0];
	ll x1 = reduce(curr_y[1 * stride] * reduce(g[n/curr_n*k*1] * r2));

	// Stage 2: 
	curr_y[0] = x0 + x1;
	curr_y[1 * stride] = x0 + 2*q - x1;

}
