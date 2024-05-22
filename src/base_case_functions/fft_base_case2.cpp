#include "../functions/base_cases.h"

void Base_cases::fft_base_case2(ll* curr_x, ll* curr_y, int stride)
{
	// Stage 1: 
	ll x0 = curr_x[0];
	ll x1 = curr_x[1 * stride];

	// Stage 2: 
	curr_y[0] = x0 + x1;
	curr_y[1] = x0 + 2*q - x1;

}
