#include "../functions/base_cases.h"

void Base_cases::fft_base_case16(ll* curr_x, ll* curr_y, int stride)
{
	// Stage 1: 
	ll x0 = curr_x[0];
	ll x1 = curr_x[1 * stride];
	ll x2 = curr_x[2 * stride];
	ll x3 = curr_x[3 * stride];
	ll x4 = curr_x[4 * stride];
	ll x5 = curr_x[5 * stride];
	ll x6 = curr_x[6 * stride];
	ll x7 = curr_x[7 * stride];
	ll x8 = curr_x[8 * stride];
	ll x9 = curr_x[9 * stride];
	ll x10 = curr_x[10 * stride];
	ll x11 = curr_x[11 * stride];
	ll x12 = curr_x[12 * stride];
	ll x13 = curr_x[13 * stride];
	ll x14 = curr_x[14 * stride];
	ll x15 = curr_x[15 * stride];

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
	curr_y[1] = x0mpp + x1mpp;
	curr_y[2] = x0pmp + x1pmp;
	curr_y[3] = x0mmp + x1mmp;
	curr_y[4] = x0ppm + x1ppm;
	curr_y[5] = x0mpm + x1mpm;
	curr_y[6] = x0pmm + x1pmm;
	curr_y[7] = x0mmm + x1mmm;
	curr_y[8] = x0ppp + 2*q - x1ppp;
	curr_y[9] = x0mpp + 2*q - x1mpp;
	curr_y[10] = x0pmp + 2*q - x1pmp;
	curr_y[11] = x0mmp + 2*q - x1mmp;
	curr_y[12] = x0ppm + 2*q - x1ppm;
	curr_y[13] = x0mpm + 2*q - x1mpm;
	curr_y[14] = x0pmm + 2*q - x1pmm;
	curr_y[15] = x0mmm + 2*q - x1mmm;

}
