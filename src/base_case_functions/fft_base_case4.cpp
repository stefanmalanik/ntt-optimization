#include "../functions/base_cases.h"

void Base_cases::fft_base_case4(ll* curr_x, ll* curr_y, int stride)
{
	// The stride

	int curr_stride = 1 * stride;
	int s;

	// The g-s

	ll g0 = reduce(g[0] * r2);
	ll g4_1 = reduce(g[n >> 2] * r2);

	// The core

	s = 0;
	ll CASE4_1_CASE2_1_t1 = curr_x[s];
	s += curr_stride;
	ll CASE4_1_CASE2_2_t1 = curr_x[s];
	s += curr_stride;
	ll CASE4_1_CASE2_1_u1 = reduce(curr_x[s] * g0);
	s += curr_stride;
	ll CASE4_1_CASE2_2_u1 = reduce(curr_x[s] * g0);
	ll CASE4_1_t1 = CASE4_1_CASE2_1_t1 + CASE4_1_CASE2_1_u1;
	ll CASE4_1_t2 = CASE4_1_CASE2_1_t1 + 2*q - CASE4_1_CASE2_1_u1;
	ll CASE4_1_u1 = reduce((CASE4_1_CASE2_2_t1 + CASE4_1_CASE2_2_u1) * g0);
	ll CASE4_1_u2 = reduce((CASE4_1_CASE2_2_t1 + 2*q - CASE4_1_CASE2_2_u1) * g4_1);

	// The assignement

	curr_y[0] = CASE4_1_t1 + CASE4_1_u1;
	curr_y[1] = CASE4_1_t2 + CASE4_1_u2;
	curr_y[2] = CASE4_1_t1 + 2*q - CASE4_1_u1;
	curr_y[3] = CASE4_1_t2 + 2*q - CASE4_1_u2;
}
