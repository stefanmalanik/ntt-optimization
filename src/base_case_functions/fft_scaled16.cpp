#include "../functions/base_cases.h"

void Base_cases::fft_scaled16(ll* curr_y, int stride, int k, int curr_n)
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
	ll x8 = reduce(curr_y[8 * stride] * reduce(g[n/curr_n*k*8] * r2));
	ll x9 = reduce(curr_y[9 * stride] * reduce(g[n/curr_n*k*9] * r2));
	ll x10 = reduce(curr_y[10 * stride] * reduce(g[n/curr_n*k*10] * r2));
	ll x11 = reduce(curr_y[11 * stride] * reduce(g[n/curr_n*k*11] * r2));
	ll x12 = reduce(curr_y[12 * stride] * reduce(g[n/curr_n*k*12] * r2));
	ll x13 = reduce(curr_y[13 * stride] * reduce(g[n/curr_n*k*13] * r2));
	ll x14 = reduce(curr_y[14 * stride] * reduce(g[n/curr_n*k*14] * r2));
	ll x15 = reduce(curr_y[15 * stride] * reduce(g[n/curr_n*k*15] * r2));

	// Stage 2: 
	ll g4_1 = reduce(g[n >> 2] * r2);

	ll x0p = x0 + x8;
	ll x0m = x0 + 2*q - x8;
	ll x1p = x1 + x9;
	ll x1m = x1 + 2*q - x9;
	ll x2p = x2 + x10;
	ll x2m = x2 + 2*q - x10;
	ll x3p = x3 + x11;
	ll x3m = x3 + 2*q - x11;
	ll x4p = x4 + x12;
	ll x4m = reduce((x4 + 2*q - x12) * g4_1);
	ll x5p = x5 + x13;
	ll x5m = reduce((x5 + 2*q - x13) * g4_1);
	ll x6p = x6 + x14;
	ll x6m = reduce((x6 + 2*q - x14) * g4_1);
	ll x7p = x7 + x15;
	ll x7m = reduce((x7 + 2*q - x15) * g4_1);

	// Stage 3: 
	ll g8_1 = reduce(g[(n >> 3) * 1] * r2);
	ll g8_2 = reduce(g[(n >> 3) * 2] * r2);
	ll g8_3 = reduce(g[(n >> 3) * 3] * r2);

	ll x0pp = x0p + x4p;
	ll x0mp = x0m + x4m;
	ll x0pm = x0p + 2*q - x4p;
	ll x0mm = x0m + 2*q - x4m;
	ll x1pp = x1p + x5p;
	ll x1mp = x1m + x5m;
	ll x1pm = x1p + 2*q - x5p;
	ll x1mm = x1m + 2*q - x5m;
	ll x2pp = x2p + x6p;
	ll x2mp = reduce((x2m + x6m) * g8_1);
	ll x2pm = reduce((x2p + 2*q - x6p) * g8_2);
	ll x2mm = reduce((x2m + 2*q - x6m) * g8_3);
	ll x3pp = x3p + x7p;
	ll x3mp = reduce((x3m + x7m) * g8_1);
	ll x3pm = reduce((x3p + 2*q - x7p) * g8_2);
	ll x3mm = reduce((x3m + 2*q - x7m) * g8_3);

	// Stage 4: 
	ll g16_1 = reduce(g[(n >> 4) * 1] * r2);
	ll g16_2 = reduce(g[(n >> 4) * 2] * r2);
	ll g16_3 = reduce(g[(n >> 4) * 3] * r2);
	ll g16_4 = reduce(g[(n >> 4) * 4] * r2);
	ll g16_5 = reduce(g[(n >> 4) * 5] * r2);
	ll g16_6 = reduce(g[(n >> 4) * 6] * r2);
	ll g16_7 = reduce(g[(n >> 4) * 7] * r2);

	ll x0ppp = x0pp + x2pp;
	ll x0mpp = x0mp + x2mp;
	ll x0pmp = x0pm + x2pm;
	ll x0mmp = x0mm + x2mm;
	ll x0ppm = x0pp + 2*q - x2pp;
	ll x0mpm = x0mp + 2*q - x2mp;
	ll x0pmm = x0pm + 2*q - x2pm;
	ll x0mmm = x0mm + 2*q - x2mm;
	ll x1ppp = x1pp + x3pp;
	ll x1mpp = reduce((x1mp + x3mp) * g16_1);
	ll x1pmp = reduce((x1pm + x3pm) * g16_2);
	ll x1mmp = reduce((x1mm + x3mm) * g16_3);
	ll x1ppm = reduce((x1pp + 2*q - x3pp) * g16_4);
	ll x1mpm = reduce((x1mp + 2*q - x3mp) * g16_5);
	ll x1pmm = reduce((x1pm + 2*q - x3pm) * g16_6);
	ll x1mmm = reduce((x1mm + 2*q - x3mm) * g16_7);

	// Stage 5: 
	curr_y[0] = x0ppp + x1ppp;
	curr_y[1 * stride] = x0mpp + x1mpp;
	curr_y[2 * stride] = x0pmp + x1pmp;
	curr_y[3 * stride] = x0mmp + x1mmp;
	curr_y[4 * stride] = x0ppm + x1ppm;
	curr_y[5 * stride] = x0mpm + x1mpm;
	curr_y[6 * stride] = x0pmm + x1pmm;
	curr_y[7 * stride] = x0mmm + x1mmm;
	curr_y[8 * stride] = x0ppp + 2*q - x1ppp;
	curr_y[9 * stride] = x0mpp + 2*q - x1mpp;
	curr_y[10 * stride] = x0pmp + 2*q - x1pmp;
	curr_y[11 * stride] = x0mmp + 2*q - x1mmp;
	curr_y[12 * stride] = x0ppm + 2*q - x1ppm;
	curr_y[13 * stride] = x0mpm + 2*q - x1mpm;
	curr_y[14 * stride] = x0pmm + 2*q - x1pmm;
	curr_y[15 * stride] = x0mmm + 2*q - x1mmm;

}
