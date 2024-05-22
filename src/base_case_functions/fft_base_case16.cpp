#include "../functions/base_cases.h"

void Base_cases::fft_base_case16(ll* curr_x, ll* curr_y, int stride)
{
	// The stride

	int curr_stride = 4 * stride;
	int s;

	// The g-s

	ll g0 = reduce(g[0] * r2);
	ll g4_1 = reduce(g[n >> 2] * r2);
	ll g8_1 = reduce(g[(n >> 3) * 1] * r2);
	ll g8_2 = reduce(g[(n >> 3) * 2] * r2);
	ll g8_3 = reduce(g[(n >> 3) * 3] * r2);
	ll g16_1 = reduce(g[(n >> 4) * 1] * r2);
	ll g16_2 = reduce(g[(n >> 4) * 2] * r2);
	ll g16_3 = reduce(g[(n >> 4) * 3] * r2);
	ll g16_4 = reduce(g[(n >> 4) * 4] * r2);
	ll g16_5 = reduce(g[(n >> 4) * 5] * r2);
	ll g16_6 = reduce(g[(n >> 4) * 6] * r2);
	ll g16_7 = reduce(g[(n >> 4) * 7] * r2);

	// The core

	s = 0;
	ll CASE16_1_CASE8_1_CASE4_1_CASE2_1_t1 = curr_x[s];
	s += curr_stride;
	ll CASE16_1_CASE8_1_CASE4_1_CASE2_2_t1 = curr_x[s];
	s += curr_stride;
	ll CASE16_1_CASE8_1_CASE4_1_CASE2_1_u1 = reduce(curr_x[s] * g0);
	s += curr_stride;
	ll CASE16_1_CASE8_1_CASE4_1_CASE2_2_u1 = reduce(curr_x[s] * g0);
	ll CASE16_1_CASE8_1_CASE4_1_t1 = CASE16_1_CASE8_1_CASE4_1_CASE2_1_t1 + CASE16_1_CASE8_1_CASE4_1_CASE2_1_u1;
	ll CASE16_1_CASE8_1_CASE4_1_t2 = CASE16_1_CASE8_1_CASE4_1_CASE2_1_t1 + 2*q - CASE16_1_CASE8_1_CASE4_1_CASE2_1_u1;
	ll CASE16_1_CASE8_1_CASE4_1_u1 = reduce((CASE16_1_CASE8_1_CASE4_1_CASE2_2_t1 + CASE16_1_CASE8_1_CASE4_1_CASE2_2_u1) * g0);
	ll CASE16_1_CASE8_1_CASE4_1_u2 = reduce((CASE16_1_CASE8_1_CASE4_1_CASE2_2_t1 + 2*q - CASE16_1_CASE8_1_CASE4_1_CASE2_2_u1) * g4_1);


	s = 0 + (curr_stride >> 1);
	ll CASE16_1_CASE8_1_CASE4_2_CASE2_1_t1 = curr_x[s];
	s += curr_stride;
	ll CASE16_1_CASE8_1_CASE4_2_CASE2_2_t1 = curr_x[s];
	s += curr_stride;
	ll CASE16_1_CASE8_1_CASE4_2_CASE2_1_u1 = reduce(curr_x[s] * g0);
	s += curr_stride;
	ll CASE16_1_CASE8_1_CASE4_2_CASE2_2_u1 = reduce(curr_x[s] * g0);
	ll CASE16_1_CASE8_1_CASE4_2_t1 = CASE16_1_CASE8_1_CASE4_2_CASE2_1_t1 + CASE16_1_CASE8_1_CASE4_2_CASE2_1_u1;
	ll CASE16_1_CASE8_1_CASE4_2_t2 = CASE16_1_CASE8_1_CASE4_2_CASE2_1_t1 + 2*q - CASE16_1_CASE8_1_CASE4_2_CASE2_1_u1;
	ll CASE16_1_CASE8_1_CASE4_2_u1 = reduce((CASE16_1_CASE8_1_CASE4_2_CASE2_2_t1 + CASE16_1_CASE8_1_CASE4_2_CASE2_2_u1) * g0);
	ll CASE16_1_CASE8_1_CASE4_2_u2 = reduce((CASE16_1_CASE8_1_CASE4_2_CASE2_2_t1 + 2*q - CASE16_1_CASE8_1_CASE4_2_CASE2_2_u1) * g4_1);


	ll CASE16_1_CASE8_1_t1 = CASE16_1_CASE8_1_CASE4_1_t1 + CASE16_1_CASE8_1_CASE4_1_u1;
	ll CASE16_1_CASE8_1_t2 = CASE16_1_CASE8_1_CASE4_1_t2 + CASE16_1_CASE8_1_CASE4_1_u2;
	ll CASE16_1_CASE8_1_t3 = CASE16_1_CASE8_1_CASE4_1_t1 + 2*q - CASE16_1_CASE8_1_CASE4_1_u1;
	ll CASE16_1_CASE8_1_t4 = CASE16_1_CASE8_1_CASE4_1_t2 + 2*q - CASE16_1_CASE8_1_CASE4_1_u2;
	ll CASE16_1_CASE8_1_u1 = reduce((CASE16_1_CASE8_1_CASE4_2_t1 + CASE16_1_CASE8_1_CASE4_2_u1) * g0);
	ll CASE16_1_CASE8_1_u2 = reduce((CASE16_1_CASE8_1_CASE4_2_t2 + CASE16_1_CASE8_1_CASE4_2_u2) * g8_1);
	ll CASE16_1_CASE8_1_u3 = reduce((CASE16_1_CASE8_1_CASE4_2_t1 + 2*q - CASE16_1_CASE8_1_CASE4_2_u1) * g8_2);
	ll CASE16_1_CASE8_1_u4 = reduce((CASE16_1_CASE8_1_CASE4_2_t2 + 2*q - CASE16_1_CASE8_1_CASE4_2_u2) * g8_3);


	s = 0 + (curr_stride >> 2);
	ll CASE16_1_CASE8_2_CASE4_1_CASE2_1_t1 = curr_x[s];
	s += curr_stride;
	ll CASE16_1_CASE8_2_CASE4_1_CASE2_2_t1 = curr_x[s];
	s += curr_stride;
	ll CASE16_1_CASE8_2_CASE4_1_CASE2_1_u1 = reduce(curr_x[s] * g0);
	s += curr_stride;
	ll CASE16_1_CASE8_2_CASE4_1_CASE2_2_u1 = reduce(curr_x[s] * g0);
	ll CASE16_1_CASE8_2_CASE4_1_t1 = CASE16_1_CASE8_2_CASE4_1_CASE2_1_t1 + CASE16_1_CASE8_2_CASE4_1_CASE2_1_u1;
	ll CASE16_1_CASE8_2_CASE4_1_t2 = CASE16_1_CASE8_2_CASE4_1_CASE2_1_t1 + 2*q - CASE16_1_CASE8_2_CASE4_1_CASE2_1_u1;
	ll CASE16_1_CASE8_2_CASE4_1_u1 = reduce((CASE16_1_CASE8_2_CASE4_1_CASE2_2_t1 + CASE16_1_CASE8_2_CASE4_1_CASE2_2_u1) * g0);
	ll CASE16_1_CASE8_2_CASE4_1_u2 = reduce((CASE16_1_CASE8_2_CASE4_1_CASE2_2_t1 + 2*q - CASE16_1_CASE8_2_CASE4_1_CASE2_2_u1) * g4_1);


	s = 0 + (curr_stride >> 2) + (curr_stride >> 1);
	ll CASE16_1_CASE8_2_CASE4_2_CASE2_1_t1 = curr_x[s];
	s += curr_stride;
	ll CASE16_1_CASE8_2_CASE4_2_CASE2_2_t1 = curr_x[s];
	s += curr_stride;
	ll CASE16_1_CASE8_2_CASE4_2_CASE2_1_u1 = reduce(curr_x[s] * g0);
	s += curr_stride;
	ll CASE16_1_CASE8_2_CASE4_2_CASE2_2_u1 = reduce(curr_x[s] * g0);
	ll CASE16_1_CASE8_2_CASE4_2_t1 = CASE16_1_CASE8_2_CASE4_2_CASE2_1_t1 + CASE16_1_CASE8_2_CASE4_2_CASE2_1_u1;
	ll CASE16_1_CASE8_2_CASE4_2_t2 = CASE16_1_CASE8_2_CASE4_2_CASE2_1_t1 + 2*q - CASE16_1_CASE8_2_CASE4_2_CASE2_1_u1;
	ll CASE16_1_CASE8_2_CASE4_2_u1 = reduce((CASE16_1_CASE8_2_CASE4_2_CASE2_2_t1 + CASE16_1_CASE8_2_CASE4_2_CASE2_2_u1) * g0);
	ll CASE16_1_CASE8_2_CASE4_2_u2 = reduce((CASE16_1_CASE8_2_CASE4_2_CASE2_2_t1 + 2*q - CASE16_1_CASE8_2_CASE4_2_CASE2_2_u1) * g4_1);


	ll CASE16_1_CASE8_2_t1 = CASE16_1_CASE8_2_CASE4_1_t1 + CASE16_1_CASE8_2_CASE4_1_u1;
	ll CASE16_1_CASE8_2_t2 = CASE16_1_CASE8_2_CASE4_1_t2 + CASE16_1_CASE8_2_CASE4_1_u2;
	ll CASE16_1_CASE8_2_t3 = CASE16_1_CASE8_2_CASE4_1_t1 + 2*q - CASE16_1_CASE8_2_CASE4_1_u1;
	ll CASE16_1_CASE8_2_t4 = CASE16_1_CASE8_2_CASE4_1_t2 + 2*q - CASE16_1_CASE8_2_CASE4_1_u2;
	ll CASE16_1_CASE8_2_u1 = reduce((CASE16_1_CASE8_2_CASE4_2_t1 + CASE16_1_CASE8_2_CASE4_2_u1) * g0);
	ll CASE16_1_CASE8_2_u2 = reduce((CASE16_1_CASE8_2_CASE4_2_t2 + CASE16_1_CASE8_2_CASE4_2_u2) * g8_1);
	ll CASE16_1_CASE8_2_u3 = reduce((CASE16_1_CASE8_2_CASE4_2_t1 + 2*q - CASE16_1_CASE8_2_CASE4_2_u1) * g8_2);
	ll CASE16_1_CASE8_2_u4 = reduce((CASE16_1_CASE8_2_CASE4_2_t2 + 2*q - CASE16_1_CASE8_2_CASE4_2_u2) * g8_3);


	ll CASE16_1_t1 = CASE16_1_CASE8_1_t1 + CASE16_1_CASE8_1_u1;
	ll CASE16_1_t2 = CASE16_1_CASE8_1_t2 + CASE16_1_CASE8_1_u2;
	ll CASE16_1_t3 = CASE16_1_CASE8_1_t3 + CASE16_1_CASE8_1_u3;
	ll CASE16_1_t4 = CASE16_1_CASE8_1_t4 + CASE16_1_CASE8_1_u4;
	ll CASE16_1_t5 = CASE16_1_CASE8_1_t1 + 2*q - CASE16_1_CASE8_1_u1;
	ll CASE16_1_t6 = CASE16_1_CASE8_1_t2 + 2*q - CASE16_1_CASE8_1_u2;
	ll CASE16_1_t7 = CASE16_1_CASE8_1_t3 + 2*q - CASE16_1_CASE8_1_u3;
	ll CASE16_1_t8 = CASE16_1_CASE8_1_t4 + 2*q - CASE16_1_CASE8_1_u4;
	ll CASE16_1_u1 = reduce((CASE16_1_CASE8_2_t1 + CASE16_1_CASE8_2_u1) * g0);
	ll CASE16_1_u2 = reduce((CASE16_1_CASE8_2_t2 + CASE16_1_CASE8_2_u2) * g16_1);
	ll CASE16_1_u3 = reduce((CASE16_1_CASE8_2_t3 + CASE16_1_CASE8_2_u3) * g16_2);
	ll CASE16_1_u4 = reduce((CASE16_1_CASE8_2_t4 + CASE16_1_CASE8_2_u4) * g16_3);
	ll CASE16_1_u5 = reduce((CASE16_1_CASE8_2_t1 + 2*q - CASE16_1_CASE8_2_u1) * g16_4);
	ll CASE16_1_u6 = reduce((CASE16_1_CASE8_2_t2 + 2*q - CASE16_1_CASE8_2_u2) * g16_5);
	ll CASE16_1_u7 = reduce((CASE16_1_CASE8_2_t3 + 2*q - CASE16_1_CASE8_2_u3) * g16_6);
	ll CASE16_1_u8 = reduce((CASE16_1_CASE8_2_t4 + 2*q - CASE16_1_CASE8_2_u4) * g16_7);

	// The assignement

	curr_y[0] = CASE16_1_t1 + CASE16_1_u1;
	curr_y[1] = CASE16_1_t2 + CASE16_1_u2;
	curr_y[2] = CASE16_1_t3 + CASE16_1_u3;
	curr_y[3] = CASE16_1_t4 + CASE16_1_u4;
	curr_y[4] = CASE16_1_t5 + CASE16_1_u5;
	curr_y[5] = CASE16_1_t6 + CASE16_1_u6;
	curr_y[6] = CASE16_1_t7 + CASE16_1_u7;
	curr_y[7] = CASE16_1_t8 + CASE16_1_u8;
	curr_y[8] = CASE16_1_t1 + 2*q - CASE16_1_u1;
	curr_y[9] = CASE16_1_t2 + 2*q - CASE16_1_u2;
	curr_y[10] = CASE16_1_t3 + 2*q - CASE16_1_u3;
	curr_y[11] = CASE16_1_t4 + 2*q - CASE16_1_u4;
	curr_y[12] = CASE16_1_t5 + 2*q - CASE16_1_u5;
	curr_y[13] = CASE16_1_t6 + 2*q - CASE16_1_u6;
	curr_y[14] = CASE16_1_t7 + 2*q - CASE16_1_u7;
	curr_y[15] = CASE16_1_t8 + 2*q - CASE16_1_u8;
}
