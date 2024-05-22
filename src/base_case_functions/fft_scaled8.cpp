#include "../functions/base_cases.h"

void Base_cases::fft_scaled8(ll* curr_y, int stride, int k, int curr_n)
{
	// Stage 1: 
	ll x0 = curr_y[0];
	ll x1 = reduce(curr_y[1 * stride] * reduce(g[n/curr_n*k*1] * r2));
	ll x2 = reduce(curr_y[2 * stride] * reduce(g[n/curr_n*k*2] * r2));
	ll x3 = reduce(curr_y[3 * stride] * reduce(g[n/curr_n*k*3] * r2));
	ll x4 = reduce(curr_y[4 * stride] * reduce(g[n/curr_n*k*4] * r2));
	ll x5 = reduce(curr_y[5 * stride] * reduce(g[n/curr_n*k*5] * r2));
	ll x6 = reduce(curr_y[6 * stride] * reduce(g[n/curr_n*k*6] * r2));
	ll x7 = reduce(curr_y[7 * stride] * reduce(g[n/curr_n*k*7] * r2));

	// Stage 2: 
	ll g4_1 = reduce(g[n >> 2] * r2);

	ll x0p = x0 + x4;
	ll x0m = x0 + 2*q - x4;
	ll x1p = x1 + x5;
	ll x1m = x1 + 2*q - x5;
	ll x2p = x2 + x6;
	ll x2m = reduce((x2 + 2*q - x6) * g4_1);
	ll x3p = x3 + x7;
	ll x3m = reduce((x3 + 2*q - x7) * g4_1);

	// Stage 3: 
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

	// Stage 4: 
	curr_y[0] = x0pp + x1pp;
	curr_y[1 * stride] = x0mp + x1mp;
	curr_y[2 * stride] = x0pm + x1pm;
	curr_y[3 * stride] = x0mm + x1mm;
	curr_y[4 * stride] = x0pp + 2*q - x1pp;
	curr_y[5 * stride] = x0mp + 2*q - x1mp;
	curr_y[6 * stride] = x0pm + 2*q - x1pm;
	curr_y[7 * stride] = x0mm + 2*q - x1mm;

}
