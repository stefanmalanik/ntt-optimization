#include "../functions/base_cases.h"

void Base_cases::fft_base_case8(ll* curr_x, ll* curr_y, int stride)
{
	// The stride

	int curr_stride = 2 * stride;
	int s;

	// The g-s

	ll g0 = reduce(g[0] * r2);
	ll g4_1 = reduce(g[n >> 2] * r2);
	ll g8_1 = reduce(g[(n >> 3) * 1] * r2);
	ll g8_2 = reduce(g[(n >> 3) * 2] * r2);
	ll g8_3 = reduce(g[(n >> 3) * 3] * r2);

	// The core

	s = 0;
	ll CASE8_1_CASE4_1_CASE2_1_t1 = curr_x[s];
	s += curr_stride;
	ll CASE8_1_CASE4_1_CASE2_2_t1 = curr_x[s];
	s += curr_stride;
	ll CASE8_1_CASE4_1_CASE2_1_u1 = reduce(curr_x[s] * g0);
	s += curr_stride;
	ll CASE8_1_CASE4_1_CASE2_2_u1 = reduce(curr_x[s] * g0);
	ll CASE8_1_CASE4_1_t1 = CASE8_1_CASE4_1_CASE2_1_t1 + CASE8_1_CASE4_1_CASE2_1_u1;
	ll CASE8_1_CASE4_1_t2 = CASE8_1_CASE4_1_CASE2_1_t1 + 2*q - CASE8_1_CASE4_1_CASE2_1_u1;
	ll CASE8_1_CASE4_1_u1 = reduce((CASE8_1_CASE4_1_CASE2_2_t1 + CASE8_1_CASE4_1_CASE2_2_u1) * g0);
	ll CASE8_1_CASE4_1_u2 = reduce((CASE8_1_CASE4_1_CASE2_2_t1 + 2*q - CASE8_1_CASE4_1_CASE2_2_u1) * g4_1);


	s = 0 + (curr_stride >> 1);
	ll CASE8_1_CASE4_2_CASE2_1_t1 = curr_x[s];
	s += curr_stride;
	ll CASE8_1_CASE4_2_CASE2_2_t1 = curr_x[s];
	s += curr_stride;
	ll CASE8_1_CASE4_2_CASE2_1_u1 = reduce(curr_x[s] * g0);
	s += curr_stride;
	ll CASE8_1_CASE4_2_CASE2_2_u1 = reduce(curr_x[s] * g0);
	ll CASE8_1_CASE4_2_t1 = CASE8_1_CASE4_2_CASE2_1_t1 + CASE8_1_CASE4_2_CASE2_1_u1;
	ll CASE8_1_CASE4_2_t2 = CASE8_1_CASE4_2_CASE2_1_t1 + 2*q - CASE8_1_CASE4_2_CASE2_1_u1;
	ll CASE8_1_CASE4_2_u1 = reduce((CASE8_1_CASE4_2_CASE2_2_t1 + CASE8_1_CASE4_2_CASE2_2_u1) * g0);
	ll CASE8_1_CASE4_2_u2 = reduce((CASE8_1_CASE4_2_CASE2_2_t1 + 2*q - CASE8_1_CASE4_2_CASE2_2_u1) * g4_1);


	ll CASE8_1_t1 = CASE8_1_CASE4_1_t1 + CASE8_1_CASE4_1_u1;
	ll CASE8_1_t2 = CASE8_1_CASE4_1_t2 + CASE8_1_CASE4_1_u2;
	ll CASE8_1_t3 = CASE8_1_CASE4_1_t1 + 2*q - CASE8_1_CASE4_1_u1;
	ll CASE8_1_t4 = CASE8_1_CASE4_1_t2 + 2*q - CASE8_1_CASE4_1_u2;
	ll CASE8_1_u1 = reduce((CASE8_1_CASE4_2_t1 + CASE8_1_CASE4_2_u1) * g0);
	ll CASE8_1_u2 = reduce((CASE8_1_CASE4_2_t2 + CASE8_1_CASE4_2_u2) * g8_1);
	ll CASE8_1_u3 = reduce((CASE8_1_CASE4_2_t1 + 2*q - CASE8_1_CASE4_2_u1) * g8_2);
	ll CASE8_1_u4 = reduce((CASE8_1_CASE4_2_t2 + 2*q - CASE8_1_CASE4_2_u2) * g8_3);

	// The assignement

	curr_y[0] = CASE8_1_t1 + CASE8_1_u1;
	curr_y[1] = CASE8_1_t2 + CASE8_1_u2;
	curr_y[2] = CASE8_1_t3 + CASE8_1_u3;
	curr_y[3] = CASE8_1_t4 + CASE8_1_u4;
	curr_y[4] = CASE8_1_t1 + 2*q - CASE8_1_u1;
	curr_y[5] = CASE8_1_t2 + 2*q - CASE8_1_u2;
	curr_y[6] = CASE8_1_t3 + 2*q - CASE8_1_u3;
	curr_y[7] = CASE8_1_t4 + 2*q - CASE8_1_u4;
}
