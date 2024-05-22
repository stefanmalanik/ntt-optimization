#include "../src/functions/base_cases.h"

void Base_cases::fft_base_case8(ll* curr_x, ll* curr_y, int stride)
{

	// nfors determines the number of 4-base_cases used
	
	// STAGE 1: Load n x-s
	ll x0 = curr_x[0]; //0
	ll x1 = curr_x[1 * stride]; //1
	ll x2 = curr_x[2 * stride]; //2
	ll x3 = curr_x[3 * stride]; //3
	ll x4 = curr_x[4 * stride]; //4
	ll x5 = curr_x[5 * stride]; //5
	ll x6 = curr_x[6 * stride]; //6
	ll x7 = curr_x[7 * stride]; //7

	// STAGE 2: combinations of previous stage vars separated by nfors
    // xnum of 2 highest nums is multiplied (continues with multiplication by 2) (n >> 2), (n >> 3) ... atd
	ll g4_1 = reduce(g[n >> 2] * r2);

	ll x0p = x0 + x4;
	ll x0m = x0 + 2*q - x4;
    ll x1p = x1 + x5;
	ll x1m = x1 + 2*q - x5;
    ll x2p = x2 + x6;
	ll x2m = reduce((x2 + 2*q - x6) * g4_1);
    ll x3p = x3 + x7;
	ll x3m = reduce((x3 + 2*q - x7) * g4_1);

	// STAGE 3: combinations of previous stage vars separated by nfors/2 and of the same ending
    // xnum of highest num is multiplied (first is left out and the rest is multiplied in the order of first pluses then minuses, among themselves they are ordered in the same way but taking history into account)
	ll g8_1 = reduce(g[(n >> 3) * 1] * r2);
	ll g8_2 = reduce(g[(n >> 3) * 2] * r2);
	ll g8_3 = reduce(g[(n >> 3) * 3] * r2);

	ll x0pp = x0p + x2p;
	ll x0mp = x0m + x2m;
	ll x0pm = x0p + 2*q - x2p;
	ll x0mm = x0m + 2*q - x2m;
	ll x1pp = x1p + x3p;
	ll x1mp = reduce((x1m + x3m) * g8_1);
	ll x1pm = reduce((x1p + 2*q - x3p) * g8_2);
	ll x1mm = reduce((x1m + 2*q - x3m) * g8_3);

	// STAGE 4: combinations of previous stage vars separated by nfors/4 and of the same ending
	// and assignement
	curr_y[0] = x0pp + x1pp;
	curr_y[1] = x0mp + x1mp;
	curr_y[2] = x0pm + x1pm;
	curr_y[3] = x0mm + x1mm;
	curr_y[4] = x0pp + 2*q - x1pp;
	curr_y[5] = x0mp + 2*q - x1mp;
	curr_y[6] = x0pm + 2*q - x1pm;
	curr_y[7] = x0mm + 2*q - x1mm;
}