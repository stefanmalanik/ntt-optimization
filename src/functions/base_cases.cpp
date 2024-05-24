#include "base_cases.h"
#include <cmath>
#include <iostream>
#include <cassert>
#include<array> 

using namespace std;

#define base_case(num) \
     case num: \
        if(use_base_case##num()) {fft_base_case##num(curr_x, curr_y, q2, stride); return;}\
        else break;\

#define scaled_case(num) \
    case num: \
        for (int k = 0, g_idx = 0; k < m; k++, g_idx += g_stride)\
        {\
            fft_scaled##num(curr_y + k, q2, m, g_idx);\
        }\
        break;\

Base_cases::Base_cases(int log2n, ll q_p, ll w_p): 
    BaseNTT(log2n, q_p, w_p),
    y(n, 0)
{
    word_size = 32UL;
    R = (1UL << word_size) ;
    mu = inverse((1UL << word_size) - q_p, 1UL << word_size);
    r2 = (1UL << word_size) % q_p;
    r2 = (r2 * r2) % q_p;

    for(int i = 0; i < n; i++){
        g[i] = reduce(g[i] * r2);
    }
}


Base_cases::~Base_cases()
{

}

std::string Base_cases::get_name_base_cases()
{
    string res = "-bc";
    if(use_base_case2()) res = res + "-2";
    if(use_base_case4()) res = res + "-4";
    if(use_base_case8()) res = res + "-8";
    if(use_base_case16()) res = res + "-16";
    if(use_base_case32()) res = res + "-32";
    if(use_base_case64()) res = res + "-64";
    return res;
}

std::string Base_cases::get_name_radix()
{
    return "-r-" + to_string(1 << get_log_radix());
}

std::string Base_cases::get_name(){
    return get_static_name() + get_name_base_cases() + get_name_radix() + "_" + to_string(n);
}

std::string Base_cases::get_static_name()
{
    return "base-cases";
}

ull Base_cases::get_ops()
{
    return 18*n + get_ops_rec(n);
    // return 6*n*log2n + 5*n;
}

void Base_cases::print_status(){
    cout << "x:";
    for (int i = 0; i < n; i++)
    {
        cout << x[i] << " ";
    }
    cout << endl;
    cout << "y:";
    for (int i = 0; i < n; i++)
    {
        cout << y[i] << " ";
    }
    cout << endl;
}

ull Base_cases::get_ops_rec(ll curr_n){
    ull ops = 9;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (int k = 0; k < curr_n / 2; k++)
    {
        ops += 14;
    }
    return ops;
}


vector<ll> Base_cases::get_output()
{
    return y;
}

void Base_cases::run()
{
    // Start recursion
    for(int i = 0; i < n; i++){
        x[i] = reduce(x[i] * r2);
    }

    fft_rec(n, log2n, 2*q, x.data(), y.data(), 1);

    for(int i = 0; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}


bool Base_cases::use_base_case64()
{
    return true;
}

bool Base_cases::use_base_case32()
{
    return false;
}

bool Base_cases::use_base_case16()
{
    return false;
}

bool Base_cases::use_base_case8()
{
    return false;
}

bool Base_cases::use_base_case4()
{
    return false;
}

bool Base_cases::use_base_case2()
{
    return false;
}

int Base_cases::get_log_radix()
{
    return 1;
}

ll Base_cases::reduce(ll x){
    ull m = (mu * x) & (R-1);
    ll res = (m * q + x) >> word_size;
    return res;
}

void Base_cases::fft_rec(int curr_n, int log2_curr_n, int q2,  ll* curr_x, ll* curr_y, int stride)
{
    switch (curr_n)
    {
        base_case(2);
        base_case(4);
        base_case(8);
        base_case(16);
        base_case(32);
        base_case(64);
        case 1:
            curr_y[0] = curr_x[0];
            return;
        default:
            break;
    }

    int log_radix = get_log_radix();
    if(log_radix > log2_curr_n) log_radix = log2_curr_n;

    int m = curr_n >> log_radix;


    int radix = 1 << log_radix;
    int iters = 1 << (log_radix - 1);

    // unrolled loop (to allow ILP) - unroll more?
    for (int i = 0,s1=0,s2=0; i < iters; i++, s1+=stride+stride, s2+=m+m)
    {
        fft_rec(m, log2_curr_n - log_radix, q2,  curr_x + s1, curr_y + s2, stride << log_radix);
        fft_rec(m, log2_curr_n - log_radix, q2,  curr_x + s1+stride, curr_y + s2 + m, stride << log_radix);
    }
    

    int g_stride = n >> log2_curr_n;

    
    switch (radix)
    {
        scaled_case(2);
        scaled_case(4);
        scaled_case(8);
        scaled_case(16);
        scaled_case(32);
        scaled_case(64);
        default:
            break;
    }
}



void Base_cases::fft_base_case2(ll* curr_x, ll* curr_y, int q2, int stride)
{
	// Stage 1: 
	ll x0 = curr_x[0];
	ll x1 = curr_x[1 * stride];

	// Stage 2: 
	curr_y[0] = x0 + x1;
	curr_y[1] = x0 + q2 - x1;

}


void Base_cases::fft_base_case4(ll* curr_x, ll* curr_y, int q2, int stride)
{
	// Stage 1: 
	ll x0 = curr_x[0];
	ll x1 = curr_x[1 * stride];
	ll x2 = curr_x[2 * stride];
	ll x3 = curr_x[3 * stride];

	// Stage 2: 
	ll g4_1 = g[n >> 2];

	ll x0p = x0 + x2;
	ll x0m = x0 + q2 - x2;
	ll x1p = x1 + x3;
	ll x1m = reduce((x1 + q2 - x3) * g4_1);

	// Stage 3: 
	curr_y[0] = x0p + x1p;
	curr_y[1] = x0m + x1m;
	curr_y[2] = x0p + q2 - x1p;
	curr_y[3] = x0m + q2 - x1m;

}


void Base_cases::fft_base_case8(ll* curr_x, ll* curr_y, int q2, int stride)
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

	// Stage 2: 
	ll g4_1 = g[n >> 2];

	ll x0p = x0 + x4;
	ll x0m = x0 + q2 - x4;
	ll x1p = x1 + x5;
	ll x1m = x1 + q2 - x5;
	ll x2p = x2 + x6;
	ll x2m = reduce((x2 + q2 - x6) * g4_1);
	ll x3p = x3 + x7;
	ll x3m = reduce((x3 + q2 - x7) * g4_1);

	// Stage 3: 
	int g8_idx = n >> 3;
	ll g8_1 = g[g8_idx * 1];
	ll g8_2 = g[g8_idx * 2];
	ll g8_3 = g[g8_idx * 3];

	ll x0pp = x0p + x2p;
	ll x0mp = x0m + x2m;
	ll x0pm = x0p + q2 - x2p;
	ll x0mm = x0m + q2 - x2m;
	ll x1pp = x1p + x3p;
	ll x1mp = reduce((x1m + x3m) * g8_1);
	ll x1pm = reduce((x1p + q2 - x3p) * g8_2);
	ll x1mm = reduce((x1m + q2 - x3m) * g8_3);

	// Stage 4: 
	curr_y[0] = x0pp + x1pp;
	curr_y[1] = x0mp + x1mp;
	curr_y[2] = x0pm + x1pm;
	curr_y[3] = x0mm + x1mm;
	curr_y[4] = x0pp + q2 - x1pp;
	curr_y[5] = x0mp + q2 - x1mp;
	curr_y[6] = x0pm + q2 - x1pm;
	curr_y[7] = x0mm + q2 - x1mm;

}


void Base_cases::fft_base_case16(ll* curr_x, ll* curr_y, int q2, int stride)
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
	ll g4_1 = g[n >> 2];

	ll x0p = x0 + x8;
	ll x0m = x0 + q2 - x8;
	ll x1p = x1 + x9;
	ll x1m = x1 + q2 - x9;
	ll x2p = x2 + x10;
	ll x2m = x2 + q2 - x10;
	ll x3p = x3 + x11;
	ll x3m = x3 + q2 - x11;
	ll x4p = x4 + x12;
	ll x4m = reduce((x4 + q2 - x12) * g4_1);
	ll x5p = x5 + x13;
	ll x5m = reduce((x5 + q2 - x13) * g4_1);
	ll x6p = x6 + x14;
	ll x6m = reduce((x6 + q2 - x14) * g4_1);
	ll x7p = x7 + x15;
	ll x7m = reduce((x7 + q2 - x15) * g4_1);

	// Stage 3: 
	int g8_idx = n >> 3;
	ll g8_1 = g[g8_idx * 1];
	ll g8_2 = g[g8_idx * 2];
	ll g8_3 = g[g8_idx * 3];

	ll x0pp = x0p + x4p;
	ll x0mp = x0m + x4m;
	ll x0pm = x0p + q2 - x4p;
	ll x0mm = x0m + q2 - x4m;
	ll x1pp = x1p + x5p;
	ll x1mp = x1m + x5m;
	ll x1pm = x1p + q2 - x5p;
	ll x1mm = x1m + q2 - x5m;
	ll x2pp = x2p + x6p;
	ll x2mp = reduce((x2m + x6m) * g8_1);
	ll x2pm = reduce((x2p + q2 - x6p) * g8_2);
	ll x2mm = reduce((x2m + q2 - x6m) * g8_3);
	ll x3pp = x3p + x7p;
	ll x3mp = reduce((x3m + x7m) * g8_1);
	ll x3pm = reduce((x3p + q2 - x7p) * g8_2);
	ll x3mm = reduce((x3m + q2 - x7m) * g8_3);

	// Stage 4: 
	int g16_idx = n >> 4;
	ll g16_1 = g[g16_idx * 1];
	ll g16_2 = g[g16_idx * 2];
	ll g16_3 = g[g16_idx * 3];
	ll g16_4 = g[g16_idx * 4];
	ll g16_5 = g[g16_idx * 5];
	ll g16_6 = g[g16_idx * 6];
	ll g16_7 = g[g16_idx * 7];

	ll x0ppp = x0pp + x2pp;
	ll x0mpp = x0mp + x2mp;
	ll x0pmp = x0pm + x2pm;
	ll x0mmp = x0mm + x2mm;
	ll x0ppm = x0pp + q2 - x2pp;
	ll x0mpm = x0mp + q2 - x2mp;
	ll x0pmm = x0pm + q2 - x2pm;
	ll x0mmm = x0mm + q2 - x2mm;
	ll x1ppp = x1pp + x3pp;
	ll x1mpp = reduce((x1mp + x3mp) * g16_1);
	ll x1pmp = reduce((x1pm + x3pm) * g16_2);
	ll x1mmp = reduce((x1mm + x3mm) * g16_3);
	ll x1ppm = reduce((x1pp + q2 - x3pp) * g16_4);
	ll x1mpm = reduce((x1mp + q2 - x3mp) * g16_5);
	ll x1pmm = reduce((x1pm + q2 - x3pm) * g16_6);
	ll x1mmm = reduce((x1mm + q2 - x3mm) * g16_7);

	// Stage 5: 
	curr_y[0] = x0ppp + x1ppp;
	curr_y[1] = x0mpp + x1mpp;
	curr_y[2] = x0pmp + x1pmp;
	curr_y[3] = x0mmp + x1mmp;
	curr_y[4] = x0ppm + x1ppm;
	curr_y[5] = x0mpm + x1mpm;
	curr_y[6] = x0pmm + x1pmm;
	curr_y[7] = x0mmm + x1mmm;
	curr_y[8] = x0ppp + q2 - x1ppp;
	curr_y[9] = x0mpp + q2 - x1mpp;
	curr_y[10] = x0pmp + q2 - x1pmp;
	curr_y[11] = x0mmp + q2 - x1mmp;
	curr_y[12] = x0ppm + q2 - x1ppm;
	curr_y[13] = x0mpm + q2 - x1mpm;
	curr_y[14] = x0pmm + q2 - x1pmm;
	curr_y[15] = x0mmm + q2 - x1mmm;

}


void Base_cases::fft_base_case32(ll* curr_x, ll* curr_y, int q2, int stride)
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
	ll x16 = curr_x[16 * stride];
	ll x17 = curr_x[17 * stride];
	ll x18 = curr_x[18 * stride];
	ll x19 = curr_x[19 * stride];
	ll x20 = curr_x[20 * stride];
	ll x21 = curr_x[21 * stride];
	ll x22 = curr_x[22 * stride];
	ll x23 = curr_x[23 * stride];
	ll x24 = curr_x[24 * stride];
	ll x25 = curr_x[25 * stride];
	ll x26 = curr_x[26 * stride];
	ll x27 = curr_x[27 * stride];
	ll x28 = curr_x[28 * stride];
	ll x29 = curr_x[29 * stride];
	ll x30 = curr_x[30 * stride];
	ll x31 = curr_x[31 * stride];

	// Stage 2: 
	ll g4_1 = g[n >> 2];

	ll x0p = x0 + x16;
	ll x0m = x0 + q2 - x16;
	ll x1p = x1 + x17;
	ll x1m = x1 + q2 - x17;
	ll x2p = x2 + x18;
	ll x2m = x2 + q2 - x18;
	ll x3p = x3 + x19;
	ll x3m = x3 + q2 - x19;
	ll x4p = x4 + x20;
	ll x4m = x4 + q2 - x20;
	ll x5p = x5 + x21;
	ll x5m = x5 + q2 - x21;
	ll x6p = x6 + x22;
	ll x6m = x6 + q2 - x22;
	ll x7p = x7 + x23;
	ll x7m = x7 + q2 - x23;
	ll x8p = x8 + x24;
	ll x8m = reduce((x8 + q2 - x24) * g4_1);
	ll x9p = x9 + x25;
	ll x9m = reduce((x9 + q2 - x25) * g4_1);
	ll x10p = x10 + x26;
	ll x10m = reduce((x10 + q2 - x26) * g4_1);
	ll x11p = x11 + x27;
	ll x11m = reduce((x11 + q2 - x27) * g4_1);
	ll x12p = x12 + x28;
	ll x12m = reduce((x12 + q2 - x28) * g4_1);
	ll x13p = x13 + x29;
	ll x13m = reduce((x13 + q2 - x29) * g4_1);
	ll x14p = x14 + x30;
	ll x14m = reduce((x14 + q2 - x30) * g4_1);
	ll x15p = x15 + x31;
	ll x15m = reduce((x15 + q2 - x31) * g4_1);

	// Stage 3: 
	int g8_idx = n >> 3;
	ll g8_1 = g[g8_idx * 1];
	ll g8_2 = g[g8_idx * 2];
	ll g8_3 = g[g8_idx * 3];

	ll x0pp = x0p + x8p;
	ll x0mp = x0m + x8m;
	ll x0pm = x0p + q2 - x8p;
	ll x0mm = x0m + q2 - x8m;
	ll x1pp = x1p + x9p;
	ll x1mp = x1m + x9m;
	ll x1pm = x1p + q2 - x9p;
	ll x1mm = x1m + q2 - x9m;
	ll x2pp = x2p + x10p;
	ll x2mp = x2m + x10m;
	ll x2pm = x2p + q2 - x10p;
	ll x2mm = x2m + q2 - x10m;
	ll x3pp = x3p + x11p;
	ll x3mp = x3m + x11m;
	ll x3pm = x3p + q2 - x11p;
	ll x3mm = x3m + q2 - x11m;
	ll x4pp = x4p + x12p;
	ll x4mp = reduce((x4m + x12m) * g8_1);
	ll x4pm = reduce((x4p + q2 - x12p) * g8_2);
	ll x4mm = reduce((x4m + q2 - x12m) * g8_3);
	ll x5pp = x5p + x13p;
	ll x5mp = reduce((x5m + x13m) * g8_1);
	ll x5pm = reduce((x5p + q2 - x13p) * g8_2);
	ll x5mm = reduce((x5m + q2 - x13m) * g8_3);
	ll x6pp = x6p + x14p;
	ll x6mp = reduce((x6m + x14m) * g8_1);
	ll x6pm = reduce((x6p + q2 - x14p) * g8_2);
	ll x6mm = reduce((x6m + q2 - x14m) * g8_3);
	ll x7pp = x7p + x15p;
	ll x7mp = reduce((x7m + x15m) * g8_1);
	ll x7pm = reduce((x7p + q2 - x15p) * g8_2);
	ll x7mm = reduce((x7m + q2 - x15m) * g8_3);

	// Stage 4: 
	int g16_idx = n >> 4;
	ll g16_1 = g[g16_idx * 1];
	ll g16_2 = g[g16_idx * 2];
	ll g16_3 = g[g16_idx * 3];
	ll g16_4 = g[g16_idx * 4];
	ll g16_5 = g[g16_idx * 5];
	ll g16_6 = g[g16_idx * 6];
	ll g16_7 = g[g16_idx * 7];

	ll x0ppp = x0pp + x4pp;
	ll x0mpp = x0mp + x4mp;
	ll x0pmp = x0pm + x4pm;
	ll x0mmp = x0mm + x4mm;
	ll x0ppm = x0pp + q2 - x4pp;
	ll x0mpm = x0mp + q2 - x4mp;
	ll x0pmm = x0pm + q2 - x4pm;
	ll x0mmm = x0mm + q2 - x4mm;
	ll x1ppp = x1pp + x5pp;
	ll x1mpp = x1mp + x5mp;
	ll x1pmp = x1pm + x5pm;
	ll x1mmp = x1mm + x5mm;
	ll x1ppm = x1pp + q2 - x5pp;
	ll x1mpm = x1mp + q2 - x5mp;
	ll x1pmm = x1pm + q2 - x5pm;
	ll x1mmm = x1mm + q2 - x5mm;
	ll x2ppp = x2pp + x6pp;
	ll x2mpp = reduce((x2mp + x6mp) * g16_1);
	ll x2pmp = reduce((x2pm + x6pm) * g16_2);
	ll x2mmp = reduce((x2mm + x6mm) * g16_3);
	ll x2ppm = reduce((x2pp + q2 - x6pp) * g16_4);
	ll x2mpm = reduce((x2mp + q2 - x6mp) * g16_5);
	ll x2pmm = reduce((x2pm + q2 - x6pm) * g16_6);
	ll x2mmm = reduce((x2mm + q2 - x6mm) * g16_7);
	ll x3ppp = x3pp + x7pp;
	ll x3mpp = reduce((x3mp + x7mp) * g16_1);
	ll x3pmp = reduce((x3pm + x7pm) * g16_2);
	ll x3mmp = reduce((x3mm + x7mm) * g16_3);
	ll x3ppm = reduce((x3pp + q2 - x7pp) * g16_4);
	ll x3mpm = reduce((x3mp + q2 - x7mp) * g16_5);
	ll x3pmm = reduce((x3pm + q2 - x7pm) * g16_6);
	ll x3mmm = reduce((x3mm + q2 - x7mm) * g16_7);

	// Stage 5: 
	int g32_idx = n >> 5;
	ll g32_1 = g[g32_idx * 1];
	ll g32_2 = g[g32_idx * 2];
	ll g32_3 = g[g32_idx * 3];
	ll g32_4 = g[g32_idx * 4];
	ll g32_5 = g[g32_idx * 5];
	ll g32_6 = g[g32_idx * 6];
	ll g32_7 = g[g32_idx * 7];
	ll g32_8 = g[g32_idx * 8];
	ll g32_9 = g[g32_idx * 9];
	ll g32_10 = g[g32_idx * 10];
	ll g32_11 = g[g32_idx * 11];
	ll g32_12 = g[g32_idx * 12];
	ll g32_13 = g[g32_idx * 13];
	ll g32_14 = g[g32_idx * 14];
	ll g32_15 = g[g32_idx * 15];

	ll x0pppp = x0ppp + x2ppp;
	ll x0mppp = x0mpp + x2mpp;
	ll x0pmpp = x0pmp + x2pmp;
	ll x0mmpp = x0mmp + x2mmp;
	ll x0ppmp = x0ppm + x2ppm;
	ll x0mpmp = x0mpm + x2mpm;
	ll x0pmmp = x0pmm + x2pmm;
	ll x0mmmp = x0mmm + x2mmm;
	ll x0pppm = x0ppp + q2 - x2ppp;
	ll x0mppm = x0mpp + q2 - x2mpp;
	ll x0pmpm = x0pmp + q2 - x2pmp;
	ll x0mmpm = x0mmp + q2 - x2mmp;
	ll x0ppmm = x0ppm + q2 - x2ppm;
	ll x0mpmm = x0mpm + q2 - x2mpm;
	ll x0pmmm = x0pmm + q2 - x2pmm;
	ll x0mmmm = x0mmm + q2 - x2mmm;
	ll x1pppp = x1ppp + x3ppp;
	ll x1mppp = reduce((x1mpp + x3mpp) * g32_1);
	ll x1pmpp = reduce((x1pmp + x3pmp) * g32_2);
	ll x1mmpp = reduce((x1mmp + x3mmp) * g32_3);
	ll x1ppmp = reduce((x1ppm + x3ppm) * g32_4);
	ll x1mpmp = reduce((x1mpm + x3mpm) * g32_5);
	ll x1pmmp = reduce((x1pmm + x3pmm) * g32_6);
	ll x1mmmp = reduce((x1mmm + x3mmm) * g32_7);
	ll x1pppm = reduce((x1ppp + q2 - x3ppp) * g32_8);
	ll x1mppm = reduce((x1mpp + q2 - x3mpp) * g32_9);
	ll x1pmpm = reduce((x1pmp + q2 - x3pmp) * g32_10);
	ll x1mmpm = reduce((x1mmp + q2 - x3mmp) * g32_11);
	ll x1ppmm = reduce((x1ppm + q2 - x3ppm) * g32_12);
	ll x1mpmm = reduce((x1mpm + q2 - x3mpm) * g32_13);
	ll x1pmmm = reduce((x1pmm + q2 - x3pmm) * g32_14);
	ll x1mmmm = reduce((x1mmm + q2 - x3mmm) * g32_15);

	// Stage 6: 
	curr_y[0] = x0pppp + x1pppp;
	curr_y[1] = x0mppp + x1mppp;
	curr_y[2] = x0pmpp + x1pmpp;
	curr_y[3] = x0mmpp + x1mmpp;
	curr_y[4] = x0ppmp + x1ppmp;
	curr_y[5] = x0mpmp + x1mpmp;
	curr_y[6] = x0pmmp + x1pmmp;
	curr_y[7] = x0mmmp + x1mmmp;
	curr_y[8] = x0pppm + x1pppm;
	curr_y[9] = x0mppm + x1mppm;
	curr_y[10] = x0pmpm + x1pmpm;
	curr_y[11] = x0mmpm + x1mmpm;
	curr_y[12] = x0ppmm + x1ppmm;
	curr_y[13] = x0mpmm + x1mpmm;
	curr_y[14] = x0pmmm + x1pmmm;
	curr_y[15] = x0mmmm + x1mmmm;
	curr_y[16] = x0pppp + q2 - x1pppp;
	curr_y[17] = x0mppp + q2 - x1mppp;
	curr_y[18] = x0pmpp + q2 - x1pmpp;
	curr_y[19] = x0mmpp + q2 - x1mmpp;
	curr_y[20] = x0ppmp + q2 - x1ppmp;
	curr_y[21] = x0mpmp + q2 - x1mpmp;
	curr_y[22] = x0pmmp + q2 - x1pmmp;
	curr_y[23] = x0mmmp + q2 - x1mmmp;
	curr_y[24] = x0pppm + q2 - x1pppm;
	curr_y[25] = x0mppm + q2 - x1mppm;
	curr_y[26] = x0pmpm + q2 - x1pmpm;
	curr_y[27] = x0mmpm + q2 - x1mmpm;
	curr_y[28] = x0ppmm + q2 - x1ppmm;
	curr_y[29] = x0mpmm + q2 - x1mpmm;
	curr_y[30] = x0pmmm + q2 - x1pmmm;
	curr_y[31] = x0mmmm + q2 - x1mmmm;

}


void Base_cases::fft_base_case64(ll* curr_x, ll* curr_y, int q2, int stride)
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
	ll x16 = curr_x[16 * stride];
	ll x17 = curr_x[17 * stride];
	ll x18 = curr_x[18 * stride];
	ll x19 = curr_x[19 * stride];
	ll x20 = curr_x[20 * stride];
	ll x21 = curr_x[21 * stride];
	ll x22 = curr_x[22 * stride];
	ll x23 = curr_x[23 * stride];
	ll x24 = curr_x[24 * stride];
	ll x25 = curr_x[25 * stride];
	ll x26 = curr_x[26 * stride];
	ll x27 = curr_x[27 * stride];
	ll x28 = curr_x[28 * stride];
	ll x29 = curr_x[29 * stride];
	ll x30 = curr_x[30 * stride];
	ll x31 = curr_x[31 * stride];
	ll x32 = curr_x[32 * stride];
	ll x33 = curr_x[33 * stride];
	ll x34 = curr_x[34 * stride];
	ll x35 = curr_x[35 * stride];
	ll x36 = curr_x[36 * stride];
	ll x37 = curr_x[37 * stride];
	ll x38 = curr_x[38 * stride];
	ll x39 = curr_x[39 * stride];
	ll x40 = curr_x[40 * stride];
	ll x41 = curr_x[41 * stride];
	ll x42 = curr_x[42 * stride];
	ll x43 = curr_x[43 * stride];
	ll x44 = curr_x[44 * stride];
	ll x45 = curr_x[45 * stride];
	ll x46 = curr_x[46 * stride];
	ll x47 = curr_x[47 * stride];
	ll x48 = curr_x[48 * stride];
	ll x49 = curr_x[49 * stride];
	ll x50 = curr_x[50 * stride];
	ll x51 = curr_x[51 * stride];
	ll x52 = curr_x[52 * stride];
	ll x53 = curr_x[53 * stride];
	ll x54 = curr_x[54 * stride];
	ll x55 = curr_x[55 * stride];
	ll x56 = curr_x[56 * stride];
	ll x57 = curr_x[57 * stride];
	ll x58 = curr_x[58 * stride];
	ll x59 = curr_x[59 * stride];
	ll x60 = curr_x[60 * stride];
	ll x61 = curr_x[61 * stride];
	ll x62 = curr_x[62 * stride];
	ll x63 = curr_x[63 * stride];

	// Stage 2: 
	ll g4_1 = g[n >> 2];

	ll x0p = x0 + x32;
	ll x0m = x0 + q2 - x32;
	ll x1p = x1 + x33;
	ll x1m = x1 + q2 - x33;
	ll x2p = x2 + x34;
	ll x2m = x2 + q2 - x34;
	ll x3p = x3 + x35;
	ll x3m = x3 + q2 - x35;
	ll x4p = x4 + x36;
	ll x4m = x4 + q2 - x36;
	ll x5p = x5 + x37;
	ll x5m = x5 + q2 - x37;
	ll x6p = x6 + x38;
	ll x6m = x6 + q2 - x38;
	ll x7p = x7 + x39;
	ll x7m = x7 + q2 - x39;
	ll x8p = x8 + x40;
	ll x8m = x8 + q2 - x40;
	ll x9p = x9 + x41;
	ll x9m = x9 + q2 - x41;
	ll x10p = x10 + x42;
	ll x10m = x10 + q2 - x42;
	ll x11p = x11 + x43;
	ll x11m = x11 + q2 - x43;
	ll x12p = x12 + x44;
	ll x12m = x12 + q2 - x44;
	ll x13p = x13 + x45;
	ll x13m = x13 + q2 - x45;
	ll x14p = x14 + x46;
	ll x14m = x14 + q2 - x46;
	ll x15p = x15 + x47;
	ll x15m = x15 + q2 - x47;
	ll x16p = x16 + x48;
	ll x16m = reduce((x16 + q2 - x48) * g4_1);
	ll x17p = x17 + x49;
	ll x17m = reduce((x17 + q2 - x49) * g4_1);
	ll x18p = x18 + x50;
	ll x18m = reduce((x18 + q2 - x50) * g4_1);
	ll x19p = x19 + x51;
	ll x19m = reduce((x19 + q2 - x51) * g4_1);
	ll x20p = x20 + x52;
	ll x20m = reduce((x20 + q2 - x52) * g4_1);
	ll x21p = x21 + x53;
	ll x21m = reduce((x21 + q2 - x53) * g4_1);
	ll x22p = x22 + x54;
	ll x22m = reduce((x22 + q2 - x54) * g4_1);
	ll x23p = x23 + x55;
	ll x23m = reduce((x23 + q2 - x55) * g4_1);
	ll x24p = x24 + x56;
	ll x24m = reduce((x24 + q2 - x56) * g4_1);
	ll x25p = x25 + x57;
	ll x25m = reduce((x25 + q2 - x57) * g4_1);
	ll x26p = x26 + x58;
	ll x26m = reduce((x26 + q2 - x58) * g4_1);
	ll x27p = x27 + x59;
	ll x27m = reduce((x27 + q2 - x59) * g4_1);
	ll x28p = x28 + x60;
	ll x28m = reduce((x28 + q2 - x60) * g4_1);
	ll x29p = x29 + x61;
	ll x29m = reduce((x29 + q2 - x61) * g4_1);
	ll x30p = x30 + x62;
	ll x30m = reduce((x30 + q2 - x62) * g4_1);
	ll x31p = x31 + x63;
	ll x31m = reduce((x31 + q2 - x63) * g4_1);

	// Stage 3: 
	int g8_idx = n >> 3;
	ll g8_1 = g[g8_idx * 1];
	ll g8_2 = g[g8_idx * 2];
	ll g8_3 = g[g8_idx * 3];

	ll x0pp = x0p + x16p;
	ll x0mp = x0m + x16m;
	ll x0pm = x0p + q2 - x16p;
	ll x0mm = x0m + q2 - x16m;
	ll x1pp = x1p + x17p;
	ll x1mp = x1m + x17m;
	ll x1pm = x1p + q2 - x17p;
	ll x1mm = x1m + q2 - x17m;
	ll x2pp = x2p + x18p;
	ll x2mp = x2m + x18m;
	ll x2pm = x2p + q2 - x18p;
	ll x2mm = x2m + q2 - x18m;
	ll x3pp = x3p + x19p;
	ll x3mp = x3m + x19m;
	ll x3pm = x3p + q2 - x19p;
	ll x3mm = x3m + q2 - x19m;
	ll x4pp = x4p + x20p;
	ll x4mp = x4m + x20m;
	ll x4pm = x4p + q2 - x20p;
	ll x4mm = x4m + q2 - x20m;
	ll x5pp = x5p + x21p;
	ll x5mp = x5m + x21m;
	ll x5pm = x5p + q2 - x21p;
	ll x5mm = x5m + q2 - x21m;
	ll x6pp = x6p + x22p;
	ll x6mp = x6m + x22m;
	ll x6pm = x6p + q2 - x22p;
	ll x6mm = x6m + q2 - x22m;
	ll x7pp = x7p + x23p;
	ll x7mp = x7m + x23m;
	ll x7pm = x7p + q2 - x23p;
	ll x7mm = x7m + q2 - x23m;
	ll x8pp = x8p + x24p;
	ll x8mp = reduce((x8m + x24m) * g8_1);
	ll x8pm = reduce((x8p + q2 - x24p) * g8_2);
	ll x8mm = reduce((x8m + q2 - x24m) * g8_3);
	ll x9pp = x9p + x25p;
	ll x9mp = reduce((x9m + x25m) * g8_1);
	ll x9pm = reduce((x9p + q2 - x25p) * g8_2);
	ll x9mm = reduce((x9m + q2 - x25m) * g8_3);
	ll x10pp = x10p + x26p;
	ll x10mp = reduce((x10m + x26m) * g8_1);
	ll x10pm = reduce((x10p + q2 - x26p) * g8_2);
	ll x10mm = reduce((x10m + q2 - x26m) * g8_3);
	ll x11pp = x11p + x27p;
	ll x11mp = reduce((x11m + x27m) * g8_1);
	ll x11pm = reduce((x11p + q2 - x27p) * g8_2);
	ll x11mm = reduce((x11m + q2 - x27m) * g8_3);
	ll x12pp = x12p + x28p;
	ll x12mp = reduce((x12m + x28m) * g8_1);
	ll x12pm = reduce((x12p + q2 - x28p) * g8_2);
	ll x12mm = reduce((x12m + q2 - x28m) * g8_3);
	ll x13pp = x13p + x29p;
	ll x13mp = reduce((x13m + x29m) * g8_1);
	ll x13pm = reduce((x13p + q2 - x29p) * g8_2);
	ll x13mm = reduce((x13m + q2 - x29m) * g8_3);
	ll x14pp = x14p + x30p;
	ll x14mp = reduce((x14m + x30m) * g8_1);
	ll x14pm = reduce((x14p + q2 - x30p) * g8_2);
	ll x14mm = reduce((x14m + q2 - x30m) * g8_3);
	ll x15pp = x15p + x31p;
	ll x15mp = reduce((x15m + x31m) * g8_1);
	ll x15pm = reduce((x15p + q2 - x31p) * g8_2);
	ll x15mm = reduce((x15m + q2 - x31m) * g8_3);

	// Stage 4: 
	int g16_idx = n >> 4;
	ll g16_1 = g[g16_idx * 1];
	ll g16_2 = g[g16_idx * 2];
	ll g16_3 = g[g16_idx * 3];
	ll g16_4 = g[g16_idx * 4];
	ll g16_5 = g[g16_idx * 5];
	ll g16_6 = g[g16_idx * 6];
	ll g16_7 = g[g16_idx * 7];

	ll x0ppp = x0pp + x8pp;
	ll x0mpp = x0mp + x8mp;
	ll x0pmp = x0pm + x8pm;
	ll x0mmp = x0mm + x8mm;
	ll x0ppm = x0pp + q2 - x8pp;
	ll x0mpm = x0mp + q2 - x8mp;
	ll x0pmm = x0pm + q2 - x8pm;
	ll x0mmm = x0mm + q2 - x8mm;
	ll x1ppp = x1pp + x9pp;
	ll x1mpp = x1mp + x9mp;
	ll x1pmp = x1pm + x9pm;
	ll x1mmp = x1mm + x9mm;
	ll x1ppm = x1pp + q2 - x9pp;
	ll x1mpm = x1mp + q2 - x9mp;
	ll x1pmm = x1pm + q2 - x9pm;
	ll x1mmm = x1mm + q2 - x9mm;
	ll x2ppp = x2pp + x10pp;
	ll x2mpp = x2mp + x10mp;
	ll x2pmp = x2pm + x10pm;
	ll x2mmp = x2mm + x10mm;
	ll x2ppm = x2pp + q2 - x10pp;
	ll x2mpm = x2mp + q2 - x10mp;
	ll x2pmm = x2pm + q2 - x10pm;
	ll x2mmm = x2mm + q2 - x10mm;
	ll x3ppp = x3pp + x11pp;
	ll x3mpp = x3mp + x11mp;
	ll x3pmp = x3pm + x11pm;
	ll x3mmp = x3mm + x11mm;
	ll x3ppm = x3pp + q2 - x11pp;
	ll x3mpm = x3mp + q2 - x11mp;
	ll x3pmm = x3pm + q2 - x11pm;
	ll x3mmm = x3mm + q2 - x11mm;
	ll x4ppp = x4pp + x12pp;
	ll x4mpp = reduce((x4mp + x12mp) * g16_1);
	ll x4pmp = reduce((x4pm + x12pm) * g16_2);
	ll x4mmp = reduce((x4mm + x12mm) * g16_3);
	ll x4ppm = reduce((x4pp + q2 - x12pp) * g16_4);
	ll x4mpm = reduce((x4mp + q2 - x12mp) * g16_5);
	ll x4pmm = reduce((x4pm + q2 - x12pm) * g16_6);
	ll x4mmm = reduce((x4mm + q2 - x12mm) * g16_7);
	ll x5ppp = x5pp + x13pp;
	ll x5mpp = reduce((x5mp + x13mp) * g16_1);
	ll x5pmp = reduce((x5pm + x13pm) * g16_2);
	ll x5mmp = reduce((x5mm + x13mm) * g16_3);
	ll x5ppm = reduce((x5pp + q2 - x13pp) * g16_4);
	ll x5mpm = reduce((x5mp + q2 - x13mp) * g16_5);
	ll x5pmm = reduce((x5pm + q2 - x13pm) * g16_6);
	ll x5mmm = reduce((x5mm + q2 - x13mm) * g16_7);
	ll x6ppp = x6pp + x14pp;
	ll x6mpp = reduce((x6mp + x14mp) * g16_1);
	ll x6pmp = reduce((x6pm + x14pm) * g16_2);
	ll x6mmp = reduce((x6mm + x14mm) * g16_3);
	ll x6ppm = reduce((x6pp + q2 - x14pp) * g16_4);
	ll x6mpm = reduce((x6mp + q2 - x14mp) * g16_5);
	ll x6pmm = reduce((x6pm + q2 - x14pm) * g16_6);
	ll x6mmm = reduce((x6mm + q2 - x14mm) * g16_7);
	ll x7ppp = x7pp + x15pp;
	ll x7mpp = reduce((x7mp + x15mp) * g16_1);
	ll x7pmp = reduce((x7pm + x15pm) * g16_2);
	ll x7mmp = reduce((x7mm + x15mm) * g16_3);
	ll x7ppm = reduce((x7pp + q2 - x15pp) * g16_4);
	ll x7mpm = reduce((x7mp + q2 - x15mp) * g16_5);
	ll x7pmm = reduce((x7pm + q2 - x15pm) * g16_6);
	ll x7mmm = reduce((x7mm + q2 - x15mm) * g16_7);

	// Stage 5: 
	int g32_idx = n >> 5;
	ll g32_1 = g[g32_idx * 1];
	ll g32_2 = g[g32_idx * 2];
	ll g32_3 = g[g32_idx * 3];
	ll g32_4 = g[g32_idx * 4];
	ll g32_5 = g[g32_idx * 5];
	ll g32_6 = g[g32_idx * 6];
	ll g32_7 = g[g32_idx * 7];
	ll g32_8 = g[g32_idx * 8];
	ll g32_9 = g[g32_idx * 9];
	ll g32_10 = g[g32_idx * 10];
	ll g32_11 = g[g32_idx * 11];
	ll g32_12 = g[g32_idx * 12];
	ll g32_13 = g[g32_idx * 13];
	ll g32_14 = g[g32_idx * 14];
	ll g32_15 = g[g32_idx * 15];

	ll x0pppp = x0ppp + x4ppp;
	ll x0mppp = x0mpp + x4mpp;
	ll x0pmpp = x0pmp + x4pmp;
	ll x0mmpp = x0mmp + x4mmp;
	ll x0ppmp = x0ppm + x4ppm;
	ll x0mpmp = x0mpm + x4mpm;
	ll x0pmmp = x0pmm + x4pmm;
	ll x0mmmp = x0mmm + x4mmm;
	ll x0pppm = x0ppp + q2 - x4ppp;
	ll x0mppm = x0mpp + q2 - x4mpp;
	ll x0pmpm = x0pmp + q2 - x4pmp;
	ll x0mmpm = x0mmp + q2 - x4mmp;
	ll x0ppmm = x0ppm + q2 - x4ppm;
	ll x0mpmm = x0mpm + q2 - x4mpm;
	ll x0pmmm = x0pmm + q2 - x4pmm;
	ll x0mmmm = x0mmm + q2 - x4mmm;
	ll x1pppp = x1ppp + x5ppp;
	ll x1mppp = x1mpp + x5mpp;
	ll x1pmpp = x1pmp + x5pmp;
	ll x1mmpp = x1mmp + x5mmp;
	ll x1ppmp = x1ppm + x5ppm;
	ll x1mpmp = x1mpm + x5mpm;
	ll x1pmmp = x1pmm + x5pmm;
	ll x1mmmp = x1mmm + x5mmm;
	ll x1pppm = x1ppp + q2 - x5ppp;
	ll x1mppm = x1mpp + q2 - x5mpp;
	ll x1pmpm = x1pmp + q2 - x5pmp;
	ll x1mmpm = x1mmp + q2 - x5mmp;
	ll x1ppmm = x1ppm + q2 - x5ppm;
	ll x1mpmm = x1mpm + q2 - x5mpm;
	ll x1pmmm = x1pmm + q2 - x5pmm;
	ll x1mmmm = x1mmm + q2 - x5mmm;
	ll x2pppp = x2ppp + x6ppp;
	ll x2mppp = reduce((x2mpp + x6mpp) * g32_1);
	ll x2pmpp = reduce((x2pmp + x6pmp) * g32_2);
	ll x2mmpp = reduce((x2mmp + x6mmp) * g32_3);
	ll x2ppmp = reduce((x2ppm + x6ppm) * g32_4);
	ll x2mpmp = reduce((x2mpm + x6mpm) * g32_5);
	ll x2pmmp = reduce((x2pmm + x6pmm) * g32_6);
	ll x2mmmp = reduce((x2mmm + x6mmm) * g32_7);
	ll x2pppm = reduce((x2ppp + q2 - x6ppp) * g32_8);
	ll x2mppm = reduce((x2mpp + q2 - x6mpp) * g32_9);
	ll x2pmpm = reduce((x2pmp + q2 - x6pmp) * g32_10);
	ll x2mmpm = reduce((x2mmp + q2 - x6mmp) * g32_11);
	ll x2ppmm = reduce((x2ppm + q2 - x6ppm) * g32_12);
	ll x2mpmm = reduce((x2mpm + q2 - x6mpm) * g32_13);
	ll x2pmmm = reduce((x2pmm + q2 - x6pmm) * g32_14);
	ll x2mmmm = reduce((x2mmm + q2 - x6mmm) * g32_15);
	ll x3pppp = x3ppp + x7ppp;
	ll x3mppp = reduce((x3mpp + x7mpp) * g32_1);
	ll x3pmpp = reduce((x3pmp + x7pmp) * g32_2);
	ll x3mmpp = reduce((x3mmp + x7mmp) * g32_3);
	ll x3ppmp = reduce((x3ppm + x7ppm) * g32_4);
	ll x3mpmp = reduce((x3mpm + x7mpm) * g32_5);
	ll x3pmmp = reduce((x3pmm + x7pmm) * g32_6);
	ll x3mmmp = reduce((x3mmm + x7mmm) * g32_7);
	ll x3pppm = reduce((x3ppp + q2 - x7ppp) * g32_8);
	ll x3mppm = reduce((x3mpp + q2 - x7mpp) * g32_9);
	ll x3pmpm = reduce((x3pmp + q2 - x7pmp) * g32_10);
	ll x3mmpm = reduce((x3mmp + q2 - x7mmp) * g32_11);
	ll x3ppmm = reduce((x3ppm + q2 - x7ppm) * g32_12);
	ll x3mpmm = reduce((x3mpm + q2 - x7mpm) * g32_13);
	ll x3pmmm = reduce((x3pmm + q2 - x7pmm) * g32_14);
	ll x3mmmm = reduce((x3mmm + q2 - x7mmm) * g32_15);

	// Stage 6: 
	int g64_idx = n >> 6;
	ll g64_1 = g[g64_idx * 1];
	ll g64_2 = g[g64_idx * 2];
	ll g64_3 = g[g64_idx * 3];
	ll g64_4 = g[g64_idx * 4];
	ll g64_5 = g[g64_idx * 5];
	ll g64_6 = g[g64_idx * 6];
	ll g64_7 = g[g64_idx * 7];
	ll g64_8 = g[g64_idx * 8];
	ll g64_9 = g[g64_idx * 9];
	ll g64_10 = g[g64_idx * 10];
	ll g64_11 = g[g64_idx * 11];
	ll g64_12 = g[g64_idx * 12];
	ll g64_13 = g[g64_idx * 13];
	ll g64_14 = g[g64_idx * 14];
	ll g64_15 = g[g64_idx * 15];
	ll g64_16 = g[g64_idx * 16];
	ll g64_17 = g[g64_idx * 17];
	ll g64_18 = g[g64_idx * 18];
	ll g64_19 = g[g64_idx * 19];
	ll g64_20 = g[g64_idx * 20];
	ll g64_21 = g[g64_idx * 21];
	ll g64_22 = g[g64_idx * 22];
	ll g64_23 = g[g64_idx * 23];
	ll g64_24 = g[g64_idx * 24];
	ll g64_25 = g[g64_idx * 25];
	ll g64_26 = g[g64_idx * 26];
	ll g64_27 = g[g64_idx * 27];
	ll g64_28 = g[g64_idx * 28];
	ll g64_29 = g[g64_idx * 29];
	ll g64_30 = g[g64_idx * 30];
	ll g64_31 = g[g64_idx * 31];

	ll x0ppppp = x0pppp + x2pppp;
	ll x0mpppp = x0mppp + x2mppp;
	ll x0pmppp = x0pmpp + x2pmpp;
	ll x0mmppp = x0mmpp + x2mmpp;
	ll x0ppmpp = x0ppmp + x2ppmp;
	ll x0mpmpp = x0mpmp + x2mpmp;
	ll x0pmmpp = x0pmmp + x2pmmp;
	ll x0mmmpp = x0mmmp + x2mmmp;
	ll x0pppmp = x0pppm + x2pppm;
	ll x0mppmp = x0mppm + x2mppm;
	ll x0pmpmp = x0pmpm + x2pmpm;
	ll x0mmpmp = x0mmpm + x2mmpm;
	ll x0ppmmp = x0ppmm + x2ppmm;
	ll x0mpmmp = x0mpmm + x2mpmm;
	ll x0pmmmp = x0pmmm + x2pmmm;
	ll x0mmmmp = x0mmmm + x2mmmm;
	ll x0ppppm = x0pppp + q2 - x2pppp;
	ll x0mpppm = x0mppp + q2 - x2mppp;
	ll x0pmppm = x0pmpp + q2 - x2pmpp;
	ll x0mmppm = x0mmpp + q2 - x2mmpp;
	ll x0ppmpm = x0ppmp + q2 - x2ppmp;
	ll x0mpmpm = x0mpmp + q2 - x2mpmp;
	ll x0pmmpm = x0pmmp + q2 - x2pmmp;
	ll x0mmmpm = x0mmmp + q2 - x2mmmp;
	ll x0pppmm = x0pppm + q2 - x2pppm;
	ll x0mppmm = x0mppm + q2 - x2mppm;
	ll x0pmpmm = x0pmpm + q2 - x2pmpm;
	ll x0mmpmm = x0mmpm + q2 - x2mmpm;
	ll x0ppmmm = x0ppmm + q2 - x2ppmm;
	ll x0mpmmm = x0mpmm + q2 - x2mpmm;
	ll x0pmmmm = x0pmmm + q2 - x2pmmm;
	ll x0mmmmm = x0mmmm + q2 - x2mmmm;
	ll x1ppppp = x1pppp + x3pppp;
	ll x1mpppp = reduce((x1mppp + x3mppp) * g64_1);
	ll x1pmppp = reduce((x1pmpp + x3pmpp) * g64_2);
	ll x1mmppp = reduce((x1mmpp + x3mmpp) * g64_3);
	ll x1ppmpp = reduce((x1ppmp + x3ppmp) * g64_4);
	ll x1mpmpp = reduce((x1mpmp + x3mpmp) * g64_5);
	ll x1pmmpp = reduce((x1pmmp + x3pmmp) * g64_6);
	ll x1mmmpp = reduce((x1mmmp + x3mmmp) * g64_7);
	ll x1pppmp = reduce((x1pppm + x3pppm) * g64_8);
	ll x1mppmp = reduce((x1mppm + x3mppm) * g64_9);
	ll x1pmpmp = reduce((x1pmpm + x3pmpm) * g64_10);
	ll x1mmpmp = reduce((x1mmpm + x3mmpm) * g64_11);
	ll x1ppmmp = reduce((x1ppmm + x3ppmm) * g64_12);
	ll x1mpmmp = reduce((x1mpmm + x3mpmm) * g64_13);
	ll x1pmmmp = reduce((x1pmmm + x3pmmm) * g64_14);
	ll x1mmmmp = reduce((x1mmmm + x3mmmm) * g64_15);
	ll x1ppppm = reduce((x1pppp + q2 - x3pppp) * g64_16);
	ll x1mpppm = reduce((x1mppp + q2 - x3mppp) * g64_17);
	ll x1pmppm = reduce((x1pmpp + q2 - x3pmpp) * g64_18);
	ll x1mmppm = reduce((x1mmpp + q2 - x3mmpp) * g64_19);
	ll x1ppmpm = reduce((x1ppmp + q2 - x3ppmp) * g64_20);
	ll x1mpmpm = reduce((x1mpmp + q2 - x3mpmp) * g64_21);
	ll x1pmmpm = reduce((x1pmmp + q2 - x3pmmp) * g64_22);
	ll x1mmmpm = reduce((x1mmmp + q2 - x3mmmp) * g64_23);
	ll x1pppmm = reduce((x1pppm + q2 - x3pppm) * g64_24);
	ll x1mppmm = reduce((x1mppm + q2 - x3mppm) * g64_25);
	ll x1pmpmm = reduce((x1pmpm + q2 - x3pmpm) * g64_26);
	ll x1mmpmm = reduce((x1mmpm + q2 - x3mmpm) * g64_27);
	ll x1ppmmm = reduce((x1ppmm + q2 - x3ppmm) * g64_28);
	ll x1mpmmm = reduce((x1mpmm + q2 - x3mpmm) * g64_29);
	ll x1pmmmm = reduce((x1pmmm + q2 - x3pmmm) * g64_30);
	ll x1mmmmm = reduce((x1mmmm + q2 - x3mmmm) * g64_31);

	// Stage 7: 
	curr_y[0] = x0ppppp + x1ppppp;
	curr_y[1] = x0mpppp + x1mpppp;
	curr_y[2] = x0pmppp + x1pmppp;
	curr_y[3] = x0mmppp + x1mmppp;
	curr_y[4] = x0ppmpp + x1ppmpp;
	curr_y[5] = x0mpmpp + x1mpmpp;
	curr_y[6] = x0pmmpp + x1pmmpp;
	curr_y[7] = x0mmmpp + x1mmmpp;
	curr_y[8] = x0pppmp + x1pppmp;
	curr_y[9] = x0mppmp + x1mppmp;
	curr_y[10] = x0pmpmp + x1pmpmp;
	curr_y[11] = x0mmpmp + x1mmpmp;
	curr_y[12] = x0ppmmp + x1ppmmp;
	curr_y[13] = x0mpmmp + x1mpmmp;
	curr_y[14] = x0pmmmp + x1pmmmp;
	curr_y[15] = x0mmmmp + x1mmmmp;
	curr_y[16] = x0ppppm + x1ppppm;
	curr_y[17] = x0mpppm + x1mpppm;
	curr_y[18] = x0pmppm + x1pmppm;
	curr_y[19] = x0mmppm + x1mmppm;
	curr_y[20] = x0ppmpm + x1ppmpm;
	curr_y[21] = x0mpmpm + x1mpmpm;
	curr_y[22] = x0pmmpm + x1pmmpm;
	curr_y[23] = x0mmmpm + x1mmmpm;
	curr_y[24] = x0pppmm + x1pppmm;
	curr_y[25] = x0mppmm + x1mppmm;
	curr_y[26] = x0pmpmm + x1pmpmm;
	curr_y[27] = x0mmpmm + x1mmpmm;
	curr_y[28] = x0ppmmm + x1ppmmm;
	curr_y[29] = x0mpmmm + x1mpmmm;
	curr_y[30] = x0pmmmm + x1pmmmm;
	curr_y[31] = x0mmmmm + x1mmmmm;
	curr_y[32] = x0ppppp + q2 - x1ppppp;
	curr_y[33] = x0mpppp + q2 - x1mpppp;
	curr_y[34] = x0pmppp + q2 - x1pmppp;
	curr_y[35] = x0mmppp + q2 - x1mmppp;
	curr_y[36] = x0ppmpp + q2 - x1ppmpp;
	curr_y[37] = x0mpmpp + q2 - x1mpmpp;
	curr_y[38] = x0pmmpp + q2 - x1pmmpp;
	curr_y[39] = x0mmmpp + q2 - x1mmmpp;
	curr_y[40] = x0pppmp + q2 - x1pppmp;
	curr_y[41] = x0mppmp + q2 - x1mppmp;
	curr_y[42] = x0pmpmp + q2 - x1pmpmp;
	curr_y[43] = x0mmpmp + q2 - x1mmpmp;
	curr_y[44] = x0ppmmp + q2 - x1ppmmp;
	curr_y[45] = x0mpmmp + q2 - x1mpmmp;
	curr_y[46] = x0pmmmp + q2 - x1pmmmp;
	curr_y[47] = x0mmmmp + q2 - x1mmmmp;
	curr_y[48] = x0ppppm + q2 - x1ppppm;
	curr_y[49] = x0mpppm + q2 - x1mpppm;
	curr_y[50] = x0pmppm + q2 - x1pmppm;
	curr_y[51] = x0mmppm + q2 - x1mmppm;
	curr_y[52] = x0ppmpm + q2 - x1ppmpm;
	curr_y[53] = x0mpmpm + q2 - x1mpmpm;
	curr_y[54] = x0pmmpm + q2 - x1pmmpm;
	curr_y[55] = x0mmmpm + q2 - x1mmmpm;
	curr_y[56] = x0pppmm + q2 - x1pppmm;
	curr_y[57] = x0mppmm + q2 - x1mppmm;
	curr_y[58] = x0pmpmm + q2 - x1pmpmm;
	curr_y[59] = x0mmpmm + q2 - x1mmpmm;
	curr_y[60] = x0ppmmm + q2 - x1ppmmm;
	curr_y[61] = x0mpmmm + q2 - x1mpmmm;
	curr_y[62] = x0pmmmm + q2 - x1pmmmm;
	curr_y[63] = x0mmmmm + q2 - x1mmmmm;

}


void Base_cases::fft_scaled2(ll* curr_y, int q2, int stride, int idx)
{
	// Stage 1: 
	ll x0 = curr_y[0];
	int g_idx = 0;
	g_idx = g_idx + idx;
	ll x1 = reduce(curr_y[1 * stride] * g[g_idx]);

	// Stage 2: 
	curr_y[0] = x0 + x1;
	curr_y[1 * stride] = x0 + q2 - x1;

}
void Base_cases::fft_scaled4(ll* curr_y, int q2, int stride, int idx)
{
	// Stage 1: 
	ll x0 = curr_y[0];
	int g_idx = 0;
	g_idx = g_idx + idx;
	ll x1 = reduce(curr_y[1 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x2 = reduce(curr_y[2 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x3 = reduce(curr_y[3 * stride] * g[g_idx]);

	// Stage 2: 
	ll g4_1 = g[n >> 2];

	ll x0p = x0 + x2;
	ll x0m = x0 + q2 - x2;
	ll x1p = x1 + x3;
	ll x1m = reduce((x1 + q2 - x3) * g4_1);

	// Stage 3: 
	curr_y[0] = x0p + x1p;
	curr_y[1 * stride] = x0m + x1m;
	curr_y[2 * stride] = x0p + q2 - x1p;
	curr_y[3 * stride] = x0m + q2 - x1m;

}
void Base_cases::fft_scaled8(ll* curr_y, int q2, int stride, int idx)
{
	// Stage 1: 
	ll x0 = curr_y[0];
	int g_idx = 0;
	g_idx = g_idx + idx;
	ll x1 = reduce(curr_y[1 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x2 = reduce(curr_y[2 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x3 = reduce(curr_y[3 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x4 = reduce(curr_y[4 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x5 = reduce(curr_y[5 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x6 = reduce(curr_y[6 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x7 = reduce(curr_y[7 * stride] * g[g_idx]);

	// Stage 2: 
	ll g4_1 = g[n >> 2];

	ll x0p = x0 + x4;
	ll x0m = x0 + q2 - x4;
	ll x1p = x1 + x5;
	ll x1m = x1 + q2 - x5;
	ll x2p = x2 + x6;
	ll x2m = reduce((x2 + q2 - x6) * g4_1);
	ll x3p = x3 + x7;
	ll x3m = reduce((x3 + q2 - x7) * g4_1);

	// Stage 3: 
	int g8_idx = n >> 3;
	ll g8_1 = g[g8_idx * 1];
	ll g8_2 = g[g8_idx * 2];
	ll g8_3 = g[g8_idx * 3];

	ll x0pp = x0p + x2p;
	ll x0mp = x0m + x2m;
	ll x0pm = x0p + q2 - x2p;
	ll x0mm = x0m + q2 - x2m;
	ll x1pp = x1p + x3p;
	ll x1mp = reduce((x1m + x3m) * g8_1);
	ll x1pm = reduce((x1p + q2 - x3p) * g8_2);
	ll x1mm = reduce((x1m + q2 - x3m) * g8_3);

	// Stage 4: 
	curr_y[0] = x0pp + x1pp;
	curr_y[1 * stride] = x0mp + x1mp;
	curr_y[2 * stride] = x0pm + x1pm;
	curr_y[3 * stride] = x0mm + x1mm;
	curr_y[4 * stride] = x0pp + q2 - x1pp;
	curr_y[5 * stride] = x0mp + q2 - x1mp;
	curr_y[6 * stride] = x0pm + q2 - x1pm;
	curr_y[7 * stride] = x0mm + q2 - x1mm;

}
void Base_cases::fft_scaled16(ll* curr_y, int q2, int stride, int idx)
{
	// Stage 1: 
	ll x0 = curr_y[0];
	int g_idx = 0;
	g_idx = g_idx + idx;
	ll x1 = reduce(curr_y[1 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x2 = reduce(curr_y[2 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x3 = reduce(curr_y[3 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x4 = reduce(curr_y[4 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x5 = reduce(curr_y[5 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x6 = reduce(curr_y[6 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x7 = reduce(curr_y[7 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x8 = reduce(curr_y[8 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x9 = reduce(curr_y[9 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x10 = reduce(curr_y[10 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x11 = reduce(curr_y[11 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x12 = reduce(curr_y[12 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x13 = reduce(curr_y[13 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x14 = reduce(curr_y[14 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x15 = reduce(curr_y[15 * stride] * g[g_idx]);

	// Stage 2: 
	ll g4_1 = g[n >> 2];

	ll x0p = x0 + x8;
	ll x0m = x0 + q2 - x8;
	ll x1p = x1 + x9;
	ll x1m = x1 + q2 - x9;
	ll x2p = x2 + x10;
	ll x2m = x2 + q2 - x10;
	ll x3p = x3 + x11;
	ll x3m = x3 + q2 - x11;
	ll x4p = x4 + x12;
	ll x4m = reduce((x4 + q2 - x12) * g4_1);
	ll x5p = x5 + x13;
	ll x5m = reduce((x5 + q2 - x13) * g4_1);
	ll x6p = x6 + x14;
	ll x6m = reduce((x6 + q2 - x14) * g4_1);
	ll x7p = x7 + x15;
	ll x7m = reduce((x7 + q2 - x15) * g4_1);

	// Stage 3: 
	int g8_idx = n >> 3;
	ll g8_1 = g[g8_idx * 1];
	ll g8_2 = g[g8_idx * 2];
	ll g8_3 = g[g8_idx * 3];

	ll x0pp = x0p + x4p;
	ll x0mp = x0m + x4m;
	ll x0pm = x0p + q2 - x4p;
	ll x0mm = x0m + q2 - x4m;
	ll x1pp = x1p + x5p;
	ll x1mp = x1m + x5m;
	ll x1pm = x1p + q2 - x5p;
	ll x1mm = x1m + q2 - x5m;
	ll x2pp = x2p + x6p;
	ll x2mp = reduce((x2m + x6m) * g8_1);
	ll x2pm = reduce((x2p + q2 - x6p) * g8_2);
	ll x2mm = reduce((x2m + q2 - x6m) * g8_3);
	ll x3pp = x3p + x7p;
	ll x3mp = reduce((x3m + x7m) * g8_1);
	ll x3pm = reduce((x3p + q2 - x7p) * g8_2);
	ll x3mm = reduce((x3m + q2 - x7m) * g8_3);

	// Stage 4: 
	int g16_idx = n >> 4;
	ll g16_1 = g[g16_idx * 1];
	ll g16_2 = g[g16_idx * 2];
	ll g16_3 = g[g16_idx * 3];
	ll g16_4 = g[g16_idx * 4];
	ll g16_5 = g[g16_idx * 5];
	ll g16_6 = g[g16_idx * 6];
	ll g16_7 = g[g16_idx * 7];

	ll x0ppp = x0pp + x2pp;
	ll x0mpp = x0mp + x2mp;
	ll x0pmp = x0pm + x2pm;
	ll x0mmp = x0mm + x2mm;
	ll x0ppm = x0pp + q2 - x2pp;
	ll x0mpm = x0mp + q2 - x2mp;
	ll x0pmm = x0pm + q2 - x2pm;
	ll x0mmm = x0mm + q2 - x2mm;
	ll x1ppp = x1pp + x3pp;
	ll x1mpp = reduce((x1mp + x3mp) * g16_1);
	ll x1pmp = reduce((x1pm + x3pm) * g16_2);
	ll x1mmp = reduce((x1mm + x3mm) * g16_3);
	ll x1ppm = reduce((x1pp + q2 - x3pp) * g16_4);
	ll x1mpm = reduce((x1mp + q2 - x3mp) * g16_5);
	ll x1pmm = reduce((x1pm + q2 - x3pm) * g16_6);
	ll x1mmm = reduce((x1mm + q2 - x3mm) * g16_7);

	// Stage 5: 
	curr_y[0] = x0ppp + x1ppp;
	curr_y[1 * stride] = x0mpp + x1mpp;
	curr_y[2 * stride] = x0pmp + x1pmp;
	curr_y[3 * stride] = x0mmp + x1mmp;
	curr_y[4 * stride] = x0ppm + x1ppm;
	curr_y[5 * stride] = x0mpm + x1mpm;
	curr_y[6 * stride] = x0pmm + x1pmm;
	curr_y[7 * stride] = x0mmm + x1mmm;
	curr_y[8 * stride] = x0ppp + q2 - x1ppp;
	curr_y[9 * stride] = x0mpp + q2 - x1mpp;
	curr_y[10 * stride] = x0pmp + q2 - x1pmp;
	curr_y[11 * stride] = x0mmp + q2 - x1mmp;
	curr_y[12 * stride] = x0ppm + q2 - x1ppm;
	curr_y[13 * stride] = x0mpm + q2 - x1mpm;
	curr_y[14 * stride] = x0pmm + q2 - x1pmm;
	curr_y[15 * stride] = x0mmm + q2 - x1mmm;

}
void Base_cases::fft_scaled32(ll* curr_y, int q2, int stride, int idx)
{
	// Stage 1: 
	ll x0 = curr_y[0];
	int g_idx = 0;
	g_idx = g_idx + idx;
	ll x1 = reduce(curr_y[1 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x2 = reduce(curr_y[2 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x3 = reduce(curr_y[3 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x4 = reduce(curr_y[4 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x5 = reduce(curr_y[5 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x6 = reduce(curr_y[6 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x7 = reduce(curr_y[7 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x8 = reduce(curr_y[8 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x9 = reduce(curr_y[9 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x10 = reduce(curr_y[10 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x11 = reduce(curr_y[11 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x12 = reduce(curr_y[12 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x13 = reduce(curr_y[13 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x14 = reduce(curr_y[14 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x15 = reduce(curr_y[15 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x16 = reduce(curr_y[16 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x17 = reduce(curr_y[17 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x18 = reduce(curr_y[18 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x19 = reduce(curr_y[19 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x20 = reduce(curr_y[20 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x21 = reduce(curr_y[21 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x22 = reduce(curr_y[22 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x23 = reduce(curr_y[23 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x24 = reduce(curr_y[24 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x25 = reduce(curr_y[25 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x26 = reduce(curr_y[26 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x27 = reduce(curr_y[27 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x28 = reduce(curr_y[28 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x29 = reduce(curr_y[29 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x30 = reduce(curr_y[30 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x31 = reduce(curr_y[31 * stride] * g[g_idx]);

	// Stage 2: 
	ll g4_1 = g[n >> 2];

	ll x0p = x0 + x16;
	ll x0m = x0 + q2 - x16;
	ll x1p = x1 + x17;
	ll x1m = x1 + q2 - x17;
	ll x2p = x2 + x18;
	ll x2m = x2 + q2 - x18;
	ll x3p = x3 + x19;
	ll x3m = x3 + q2 - x19;
	ll x4p = x4 + x20;
	ll x4m = x4 + q2 - x20;
	ll x5p = x5 + x21;
	ll x5m = x5 + q2 - x21;
	ll x6p = x6 + x22;
	ll x6m = x6 + q2 - x22;
	ll x7p = x7 + x23;
	ll x7m = x7 + q2 - x23;
	ll x8p = x8 + x24;
	ll x8m = reduce((x8 + q2 - x24) * g4_1);
	ll x9p = x9 + x25;
	ll x9m = reduce((x9 + q2 - x25) * g4_1);
	ll x10p = x10 + x26;
	ll x10m = reduce((x10 + q2 - x26) * g4_1);
	ll x11p = x11 + x27;
	ll x11m = reduce((x11 + q2 - x27) * g4_1);
	ll x12p = x12 + x28;
	ll x12m = reduce((x12 + q2 - x28) * g4_1);
	ll x13p = x13 + x29;
	ll x13m = reduce((x13 + q2 - x29) * g4_1);
	ll x14p = x14 + x30;
	ll x14m = reduce((x14 + q2 - x30) * g4_1);
	ll x15p = x15 + x31;
	ll x15m = reduce((x15 + q2 - x31) * g4_1);

	// Stage 3: 
	int g8_idx = n >> 3;
	ll g8_1 = g[g8_idx * 1];
	ll g8_2 = g[g8_idx * 2];
	ll g8_3 = g[g8_idx * 3];

	ll x0pp = x0p + x8p;
	ll x0mp = x0m + x8m;
	ll x0pm = x0p + q2 - x8p;
	ll x0mm = x0m + q2 - x8m;
	ll x1pp = x1p + x9p;
	ll x1mp = x1m + x9m;
	ll x1pm = x1p + q2 - x9p;
	ll x1mm = x1m + q2 - x9m;
	ll x2pp = x2p + x10p;
	ll x2mp = x2m + x10m;
	ll x2pm = x2p + q2 - x10p;
	ll x2mm = x2m + q2 - x10m;
	ll x3pp = x3p + x11p;
	ll x3mp = x3m + x11m;
	ll x3pm = x3p + q2 - x11p;
	ll x3mm = x3m + q2 - x11m;
	ll x4pp = x4p + x12p;
	ll x4mp = reduce((x4m + x12m) * g8_1);
	ll x4pm = reduce((x4p + q2 - x12p) * g8_2);
	ll x4mm = reduce((x4m + q2 - x12m) * g8_3);
	ll x5pp = x5p + x13p;
	ll x5mp = reduce((x5m + x13m) * g8_1);
	ll x5pm = reduce((x5p + q2 - x13p) * g8_2);
	ll x5mm = reduce((x5m + q2 - x13m) * g8_3);
	ll x6pp = x6p + x14p;
	ll x6mp = reduce((x6m + x14m) * g8_1);
	ll x6pm = reduce((x6p + q2 - x14p) * g8_2);
	ll x6mm = reduce((x6m + q2 - x14m) * g8_3);
	ll x7pp = x7p + x15p;
	ll x7mp = reduce((x7m + x15m) * g8_1);
	ll x7pm = reduce((x7p + q2 - x15p) * g8_2);
	ll x7mm = reduce((x7m + q2 - x15m) * g8_3);

	// Stage 4: 
	int g16_idx = n >> 4;
	ll g16_1 = g[g16_idx * 1];
	ll g16_2 = g[g16_idx * 2];
	ll g16_3 = g[g16_idx * 3];
	ll g16_4 = g[g16_idx * 4];
	ll g16_5 = g[g16_idx * 5];
	ll g16_6 = g[g16_idx * 6];
	ll g16_7 = g[g16_idx * 7];

	ll x0ppp = x0pp + x4pp;
	ll x0mpp = x0mp + x4mp;
	ll x0pmp = x0pm + x4pm;
	ll x0mmp = x0mm + x4mm;
	ll x0ppm = x0pp + q2 - x4pp;
	ll x0mpm = x0mp + q2 - x4mp;
	ll x0pmm = x0pm + q2 - x4pm;
	ll x0mmm = x0mm + q2 - x4mm;
	ll x1ppp = x1pp + x5pp;
	ll x1mpp = x1mp + x5mp;
	ll x1pmp = x1pm + x5pm;
	ll x1mmp = x1mm + x5mm;
	ll x1ppm = x1pp + q2 - x5pp;
	ll x1mpm = x1mp + q2 - x5mp;
	ll x1pmm = x1pm + q2 - x5pm;
	ll x1mmm = x1mm + q2 - x5mm;
	ll x2ppp = x2pp + x6pp;
	ll x2mpp = reduce((x2mp + x6mp) * g16_1);
	ll x2pmp = reduce((x2pm + x6pm) * g16_2);
	ll x2mmp = reduce((x2mm + x6mm) * g16_3);
	ll x2ppm = reduce((x2pp + q2 - x6pp) * g16_4);
	ll x2mpm = reduce((x2mp + q2 - x6mp) * g16_5);
	ll x2pmm = reduce((x2pm + q2 - x6pm) * g16_6);
	ll x2mmm = reduce((x2mm + q2 - x6mm) * g16_7);
	ll x3ppp = x3pp + x7pp;
	ll x3mpp = reduce((x3mp + x7mp) * g16_1);
	ll x3pmp = reduce((x3pm + x7pm) * g16_2);
	ll x3mmp = reduce((x3mm + x7mm) * g16_3);
	ll x3ppm = reduce((x3pp + q2 - x7pp) * g16_4);
	ll x3mpm = reduce((x3mp + q2 - x7mp) * g16_5);
	ll x3pmm = reduce((x3pm + q2 - x7pm) * g16_6);
	ll x3mmm = reduce((x3mm + q2 - x7mm) * g16_7);

	// Stage 5: 
	int g32_idx = n >> 5;
	ll g32_1 = g[g32_idx * 1];
	ll g32_2 = g[g32_idx * 2];
	ll g32_3 = g[g32_idx * 3];
	ll g32_4 = g[g32_idx * 4];
	ll g32_5 = g[g32_idx * 5];
	ll g32_6 = g[g32_idx * 6];
	ll g32_7 = g[g32_idx * 7];
	ll g32_8 = g[g32_idx * 8];
	ll g32_9 = g[g32_idx * 9];
	ll g32_10 = g[g32_idx * 10];
	ll g32_11 = g[g32_idx * 11];
	ll g32_12 = g[g32_idx * 12];
	ll g32_13 = g[g32_idx * 13];
	ll g32_14 = g[g32_idx * 14];
	ll g32_15 = g[g32_idx * 15];

	ll x0pppp = x0ppp + x2ppp;
	ll x0mppp = x0mpp + x2mpp;
	ll x0pmpp = x0pmp + x2pmp;
	ll x0mmpp = x0mmp + x2mmp;
	ll x0ppmp = x0ppm + x2ppm;
	ll x0mpmp = x0mpm + x2mpm;
	ll x0pmmp = x0pmm + x2pmm;
	ll x0mmmp = x0mmm + x2mmm;
	ll x0pppm = x0ppp + q2 - x2ppp;
	ll x0mppm = x0mpp + q2 - x2mpp;
	ll x0pmpm = x0pmp + q2 - x2pmp;
	ll x0mmpm = x0mmp + q2 - x2mmp;
	ll x0ppmm = x0ppm + q2 - x2ppm;
	ll x0mpmm = x0mpm + q2 - x2mpm;
	ll x0pmmm = x0pmm + q2 - x2pmm;
	ll x0mmmm = x0mmm + q2 - x2mmm;
	ll x1pppp = x1ppp + x3ppp;
	ll x1mppp = reduce((x1mpp + x3mpp) * g32_1);
	ll x1pmpp = reduce((x1pmp + x3pmp) * g32_2);
	ll x1mmpp = reduce((x1mmp + x3mmp) * g32_3);
	ll x1ppmp = reduce((x1ppm + x3ppm) * g32_4);
	ll x1mpmp = reduce((x1mpm + x3mpm) * g32_5);
	ll x1pmmp = reduce((x1pmm + x3pmm) * g32_6);
	ll x1mmmp = reduce((x1mmm + x3mmm) * g32_7);
	ll x1pppm = reduce((x1ppp + q2 - x3ppp) * g32_8);
	ll x1mppm = reduce((x1mpp + q2 - x3mpp) * g32_9);
	ll x1pmpm = reduce((x1pmp + q2 - x3pmp) * g32_10);
	ll x1mmpm = reduce((x1mmp + q2 - x3mmp) * g32_11);
	ll x1ppmm = reduce((x1ppm + q2 - x3ppm) * g32_12);
	ll x1mpmm = reduce((x1mpm + q2 - x3mpm) * g32_13);
	ll x1pmmm = reduce((x1pmm + q2 - x3pmm) * g32_14);
	ll x1mmmm = reduce((x1mmm + q2 - x3mmm) * g32_15);

	// Stage 6: 
	curr_y[0] = x0pppp + x1pppp;
	curr_y[1 * stride] = x0mppp + x1mppp;
	curr_y[2 * stride] = x0pmpp + x1pmpp;
	curr_y[3 * stride] = x0mmpp + x1mmpp;
	curr_y[4 * stride] = x0ppmp + x1ppmp;
	curr_y[5 * stride] = x0mpmp + x1mpmp;
	curr_y[6 * stride] = x0pmmp + x1pmmp;
	curr_y[7 * stride] = x0mmmp + x1mmmp;
	curr_y[8 * stride] = x0pppm + x1pppm;
	curr_y[9 * stride] = x0mppm + x1mppm;
	curr_y[10 * stride] = x0pmpm + x1pmpm;
	curr_y[11 * stride] = x0mmpm + x1mmpm;
	curr_y[12 * stride] = x0ppmm + x1ppmm;
	curr_y[13 * stride] = x0mpmm + x1mpmm;
	curr_y[14 * stride] = x0pmmm + x1pmmm;
	curr_y[15 * stride] = x0mmmm + x1mmmm;
	curr_y[16 * stride] = x0pppp + q2 - x1pppp;
	curr_y[17 * stride] = x0mppp + q2 - x1mppp;
	curr_y[18 * stride] = x0pmpp + q2 - x1pmpp;
	curr_y[19 * stride] = x0mmpp + q2 - x1mmpp;
	curr_y[20 * stride] = x0ppmp + q2 - x1ppmp;
	curr_y[21 * stride] = x0mpmp + q2 - x1mpmp;
	curr_y[22 * stride] = x0pmmp + q2 - x1pmmp;
	curr_y[23 * stride] = x0mmmp + q2 - x1mmmp;
	curr_y[24 * stride] = x0pppm + q2 - x1pppm;
	curr_y[25 * stride] = x0mppm + q2 - x1mppm;
	curr_y[26 * stride] = x0pmpm + q2 - x1pmpm;
	curr_y[27 * stride] = x0mmpm + q2 - x1mmpm;
	curr_y[28 * stride] = x0ppmm + q2 - x1ppmm;
	curr_y[29 * stride] = x0mpmm + q2 - x1mpmm;
	curr_y[30 * stride] = x0pmmm + q2 - x1pmmm;
	curr_y[31 * stride] = x0mmmm + q2 - x1mmmm;

}
void Base_cases::fft_scaled64(ll* curr_y, int q2, int stride, int idx)
{
	// Stage 1: 
	ll x0 = curr_y[0];
	int g_idx = 0;
	g_idx = g_idx + idx;
	ll x1 = reduce(curr_y[1 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x2 = reduce(curr_y[2 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x3 = reduce(curr_y[3 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x4 = reduce(curr_y[4 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x5 = reduce(curr_y[5 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x6 = reduce(curr_y[6 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x7 = reduce(curr_y[7 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x8 = reduce(curr_y[8 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x9 = reduce(curr_y[9 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x10 = reduce(curr_y[10 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x11 = reduce(curr_y[11 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x12 = reduce(curr_y[12 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x13 = reduce(curr_y[13 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x14 = reduce(curr_y[14 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x15 = reduce(curr_y[15 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x16 = reduce(curr_y[16 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x17 = reduce(curr_y[17 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x18 = reduce(curr_y[18 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x19 = reduce(curr_y[19 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x20 = reduce(curr_y[20 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x21 = reduce(curr_y[21 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x22 = reduce(curr_y[22 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x23 = reduce(curr_y[23 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x24 = reduce(curr_y[24 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x25 = reduce(curr_y[25 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x26 = reduce(curr_y[26 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x27 = reduce(curr_y[27 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x28 = reduce(curr_y[28 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x29 = reduce(curr_y[29 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x30 = reduce(curr_y[30 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x31 = reduce(curr_y[31 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x32 = reduce(curr_y[32 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x33 = reduce(curr_y[33 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x34 = reduce(curr_y[34 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x35 = reduce(curr_y[35 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x36 = reduce(curr_y[36 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x37 = reduce(curr_y[37 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x38 = reduce(curr_y[38 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x39 = reduce(curr_y[39 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x40 = reduce(curr_y[40 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x41 = reduce(curr_y[41 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x42 = reduce(curr_y[42 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x43 = reduce(curr_y[43 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x44 = reduce(curr_y[44 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x45 = reduce(curr_y[45 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x46 = reduce(curr_y[46 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x47 = reduce(curr_y[47 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x48 = reduce(curr_y[48 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x49 = reduce(curr_y[49 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x50 = reduce(curr_y[50 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x51 = reduce(curr_y[51 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x52 = reduce(curr_y[52 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x53 = reduce(curr_y[53 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x54 = reduce(curr_y[54 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x55 = reduce(curr_y[55 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x56 = reduce(curr_y[56 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x57 = reduce(curr_y[57 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x58 = reduce(curr_y[58 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x59 = reduce(curr_y[59 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x60 = reduce(curr_y[60 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x61 = reduce(curr_y[61 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x62 = reduce(curr_y[62 * stride] * g[g_idx]);
	g_idx = g_idx + idx;
	ll x63 = reduce(curr_y[63 * stride] * g[g_idx]);

	// Stage 2: 
	ll g4_1 = g[n >> 2];

	ll x0p = x0 + x32;
	ll x0m = x0 + q2 - x32;
	ll x1p = x1 + x33;
	ll x1m = x1 + q2 - x33;
	ll x2p = x2 + x34;
	ll x2m = x2 + q2 - x34;
	ll x3p = x3 + x35;
	ll x3m = x3 + q2 - x35;
	ll x4p = x4 + x36;
	ll x4m = x4 + q2 - x36;
	ll x5p = x5 + x37;
	ll x5m = x5 + q2 - x37;
	ll x6p = x6 + x38;
	ll x6m = x6 + q2 - x38;
	ll x7p = x7 + x39;
	ll x7m = x7 + q2 - x39;
	ll x8p = x8 + x40;
	ll x8m = x8 + q2 - x40;
	ll x9p = x9 + x41;
	ll x9m = x9 + q2 - x41;
	ll x10p = x10 + x42;
	ll x10m = x10 + q2 - x42;
	ll x11p = x11 + x43;
	ll x11m = x11 + q2 - x43;
	ll x12p = x12 + x44;
	ll x12m = x12 + q2 - x44;
	ll x13p = x13 + x45;
	ll x13m = x13 + q2 - x45;
	ll x14p = x14 + x46;
	ll x14m = x14 + q2 - x46;
	ll x15p = x15 + x47;
	ll x15m = x15 + q2 - x47;
	ll x16p = x16 + x48;
	ll x16m = reduce((x16 + q2 - x48) * g4_1);
	ll x17p = x17 + x49;
	ll x17m = reduce((x17 + q2 - x49) * g4_1);
	ll x18p = x18 + x50;
	ll x18m = reduce((x18 + q2 - x50) * g4_1);
	ll x19p = x19 + x51;
	ll x19m = reduce((x19 + q2 - x51) * g4_1);
	ll x20p = x20 + x52;
	ll x20m = reduce((x20 + q2 - x52) * g4_1);
	ll x21p = x21 + x53;
	ll x21m = reduce((x21 + q2 - x53) * g4_1);
	ll x22p = x22 + x54;
	ll x22m = reduce((x22 + q2 - x54) * g4_1);
	ll x23p = x23 + x55;
	ll x23m = reduce((x23 + q2 - x55) * g4_1);
	ll x24p = x24 + x56;
	ll x24m = reduce((x24 + q2 - x56) * g4_1);
	ll x25p = x25 + x57;
	ll x25m = reduce((x25 + q2 - x57) * g4_1);
	ll x26p = x26 + x58;
	ll x26m = reduce((x26 + q2 - x58) * g4_1);
	ll x27p = x27 + x59;
	ll x27m = reduce((x27 + q2 - x59) * g4_1);
	ll x28p = x28 + x60;
	ll x28m = reduce((x28 + q2 - x60) * g4_1);
	ll x29p = x29 + x61;
	ll x29m = reduce((x29 + q2 - x61) * g4_1);
	ll x30p = x30 + x62;
	ll x30m = reduce((x30 + q2 - x62) * g4_1);
	ll x31p = x31 + x63;
	ll x31m = reduce((x31 + q2 - x63) * g4_1);

	// Stage 3: 
	int g8_idx = n >> 3;
	ll g8_1 = g[g8_idx * 1];
	ll g8_2 = g[g8_idx * 2];
	ll g8_3 = g[g8_idx * 3];

	ll x0pp = x0p + x16p;
	ll x0mp = x0m + x16m;
	ll x0pm = x0p + q2 - x16p;
	ll x0mm = x0m + q2 - x16m;
	ll x1pp = x1p + x17p;
	ll x1mp = x1m + x17m;
	ll x1pm = x1p + q2 - x17p;
	ll x1mm = x1m + q2 - x17m;
	ll x2pp = x2p + x18p;
	ll x2mp = x2m + x18m;
	ll x2pm = x2p + q2 - x18p;
	ll x2mm = x2m + q2 - x18m;
	ll x3pp = x3p + x19p;
	ll x3mp = x3m + x19m;
	ll x3pm = x3p + q2 - x19p;
	ll x3mm = x3m + q2 - x19m;
	ll x4pp = x4p + x20p;
	ll x4mp = x4m + x20m;
	ll x4pm = x4p + q2 - x20p;
	ll x4mm = x4m + q2 - x20m;
	ll x5pp = x5p + x21p;
	ll x5mp = x5m + x21m;
	ll x5pm = x5p + q2 - x21p;
	ll x5mm = x5m + q2 - x21m;
	ll x6pp = x6p + x22p;
	ll x6mp = x6m + x22m;
	ll x6pm = x6p + q2 - x22p;
	ll x6mm = x6m + q2 - x22m;
	ll x7pp = x7p + x23p;
	ll x7mp = x7m + x23m;
	ll x7pm = x7p + q2 - x23p;
	ll x7mm = x7m + q2 - x23m;
	ll x8pp = x8p + x24p;
	ll x8mp = reduce((x8m + x24m) * g8_1);
	ll x8pm = reduce((x8p + q2 - x24p) * g8_2);
	ll x8mm = reduce((x8m + q2 - x24m) * g8_3);
	ll x9pp = x9p + x25p;
	ll x9mp = reduce((x9m + x25m) * g8_1);
	ll x9pm = reduce((x9p + q2 - x25p) * g8_2);
	ll x9mm = reduce((x9m + q2 - x25m) * g8_3);
	ll x10pp = x10p + x26p;
	ll x10mp = reduce((x10m + x26m) * g8_1);
	ll x10pm = reduce((x10p + q2 - x26p) * g8_2);
	ll x10mm = reduce((x10m + q2 - x26m) * g8_3);
	ll x11pp = x11p + x27p;
	ll x11mp = reduce((x11m + x27m) * g8_1);
	ll x11pm = reduce((x11p + q2 - x27p) * g8_2);
	ll x11mm = reduce((x11m + q2 - x27m) * g8_3);
	ll x12pp = x12p + x28p;
	ll x12mp = reduce((x12m + x28m) * g8_1);
	ll x12pm = reduce((x12p + q2 - x28p) * g8_2);
	ll x12mm = reduce((x12m + q2 - x28m) * g8_3);
	ll x13pp = x13p + x29p;
	ll x13mp = reduce((x13m + x29m) * g8_1);
	ll x13pm = reduce((x13p + q2 - x29p) * g8_2);
	ll x13mm = reduce((x13m + q2 - x29m) * g8_3);
	ll x14pp = x14p + x30p;
	ll x14mp = reduce((x14m + x30m) * g8_1);
	ll x14pm = reduce((x14p + q2 - x30p) * g8_2);
	ll x14mm = reduce((x14m + q2 - x30m) * g8_3);
	ll x15pp = x15p + x31p;
	ll x15mp = reduce((x15m + x31m) * g8_1);
	ll x15pm = reduce((x15p + q2 - x31p) * g8_2);
	ll x15mm = reduce((x15m + q2 - x31m) * g8_3);

	// Stage 4: 
	int g16_idx = n >> 4;
	ll g16_1 = g[g16_idx * 1];
	ll g16_2 = g[g16_idx * 2];
	ll g16_3 = g[g16_idx * 3];
	ll g16_4 = g[g16_idx * 4];
	ll g16_5 = g[g16_idx * 5];
	ll g16_6 = g[g16_idx * 6];
	ll g16_7 = g[g16_idx * 7];

	ll x0ppp = x0pp + x8pp;
	ll x0mpp = x0mp + x8mp;
	ll x0pmp = x0pm + x8pm;
	ll x0mmp = x0mm + x8mm;
	ll x0ppm = x0pp + q2 - x8pp;
	ll x0mpm = x0mp + q2 - x8mp;
	ll x0pmm = x0pm + q2 - x8pm;
	ll x0mmm = x0mm + q2 - x8mm;
	ll x1ppp = x1pp + x9pp;
	ll x1mpp = x1mp + x9mp;
	ll x1pmp = x1pm + x9pm;
	ll x1mmp = x1mm + x9mm;
	ll x1ppm = x1pp + q2 - x9pp;
	ll x1mpm = x1mp + q2 - x9mp;
	ll x1pmm = x1pm + q2 - x9pm;
	ll x1mmm = x1mm + q2 - x9mm;
	ll x2ppp = x2pp + x10pp;
	ll x2mpp = x2mp + x10mp;
	ll x2pmp = x2pm + x10pm;
	ll x2mmp = x2mm + x10mm;
	ll x2ppm = x2pp + q2 - x10pp;
	ll x2mpm = x2mp + q2 - x10mp;
	ll x2pmm = x2pm + q2 - x10pm;
	ll x2mmm = x2mm + q2 - x10mm;
	ll x3ppp = x3pp + x11pp;
	ll x3mpp = x3mp + x11mp;
	ll x3pmp = x3pm + x11pm;
	ll x3mmp = x3mm + x11mm;
	ll x3ppm = x3pp + q2 - x11pp;
	ll x3mpm = x3mp + q2 - x11mp;
	ll x3pmm = x3pm + q2 - x11pm;
	ll x3mmm = x3mm + q2 - x11mm;
	ll x4ppp = x4pp + x12pp;
	ll x4mpp = reduce((x4mp + x12mp) * g16_1);
	ll x4pmp = reduce((x4pm + x12pm) * g16_2);
	ll x4mmp = reduce((x4mm + x12mm) * g16_3);
	ll x4ppm = reduce((x4pp + q2 - x12pp) * g16_4);
	ll x4mpm = reduce((x4mp + q2 - x12mp) * g16_5);
	ll x4pmm = reduce((x4pm + q2 - x12pm) * g16_6);
	ll x4mmm = reduce((x4mm + q2 - x12mm) * g16_7);
	ll x5ppp = x5pp + x13pp;
	ll x5mpp = reduce((x5mp + x13mp) * g16_1);
	ll x5pmp = reduce((x5pm + x13pm) * g16_2);
	ll x5mmp = reduce((x5mm + x13mm) * g16_3);
	ll x5ppm = reduce((x5pp + q2 - x13pp) * g16_4);
	ll x5mpm = reduce((x5mp + q2 - x13mp) * g16_5);
	ll x5pmm = reduce((x5pm + q2 - x13pm) * g16_6);
	ll x5mmm = reduce((x5mm + q2 - x13mm) * g16_7);
	ll x6ppp = x6pp + x14pp;
	ll x6mpp = reduce((x6mp + x14mp) * g16_1);
	ll x6pmp = reduce((x6pm + x14pm) * g16_2);
	ll x6mmp = reduce((x6mm + x14mm) * g16_3);
	ll x6ppm = reduce((x6pp + q2 - x14pp) * g16_4);
	ll x6mpm = reduce((x6mp + q2 - x14mp) * g16_5);
	ll x6pmm = reduce((x6pm + q2 - x14pm) * g16_6);
	ll x6mmm = reduce((x6mm + q2 - x14mm) * g16_7);
	ll x7ppp = x7pp + x15pp;
	ll x7mpp = reduce((x7mp + x15mp) * g16_1);
	ll x7pmp = reduce((x7pm + x15pm) * g16_2);
	ll x7mmp = reduce((x7mm + x15mm) * g16_3);
	ll x7ppm = reduce((x7pp + q2 - x15pp) * g16_4);
	ll x7mpm = reduce((x7mp + q2 - x15mp) * g16_5);
	ll x7pmm = reduce((x7pm + q2 - x15pm) * g16_6);
	ll x7mmm = reduce((x7mm + q2 - x15mm) * g16_7);

	// Stage 5: 
	int g32_idx = n >> 5;
	ll g32_1 = g[g32_idx * 1];
	ll g32_2 = g[g32_idx * 2];
	ll g32_3 = g[g32_idx * 3];
	ll g32_4 = g[g32_idx * 4];
	ll g32_5 = g[g32_idx * 5];
	ll g32_6 = g[g32_idx * 6];
	ll g32_7 = g[g32_idx * 7];
	ll g32_8 = g[g32_idx * 8];
	ll g32_9 = g[g32_idx * 9];
	ll g32_10 = g[g32_idx * 10];
	ll g32_11 = g[g32_idx * 11];
	ll g32_12 = g[g32_idx * 12];
	ll g32_13 = g[g32_idx * 13];
	ll g32_14 = g[g32_idx * 14];
	ll g32_15 = g[g32_idx * 15];

	ll x0pppp = x0ppp + x4ppp;
	ll x0mppp = x0mpp + x4mpp;
	ll x0pmpp = x0pmp + x4pmp;
	ll x0mmpp = x0mmp + x4mmp;
	ll x0ppmp = x0ppm + x4ppm;
	ll x0mpmp = x0mpm + x4mpm;
	ll x0pmmp = x0pmm + x4pmm;
	ll x0mmmp = x0mmm + x4mmm;
	ll x0pppm = x0ppp + q2 - x4ppp;
	ll x0mppm = x0mpp + q2 - x4mpp;
	ll x0pmpm = x0pmp + q2 - x4pmp;
	ll x0mmpm = x0mmp + q2 - x4mmp;
	ll x0ppmm = x0ppm + q2 - x4ppm;
	ll x0mpmm = x0mpm + q2 - x4mpm;
	ll x0pmmm = x0pmm + q2 - x4pmm;
	ll x0mmmm = x0mmm + q2 - x4mmm;
	ll x1pppp = x1ppp + x5ppp;
	ll x1mppp = x1mpp + x5mpp;
	ll x1pmpp = x1pmp + x5pmp;
	ll x1mmpp = x1mmp + x5mmp;
	ll x1ppmp = x1ppm + x5ppm;
	ll x1mpmp = x1mpm + x5mpm;
	ll x1pmmp = x1pmm + x5pmm;
	ll x1mmmp = x1mmm + x5mmm;
	ll x1pppm = x1ppp + q2 - x5ppp;
	ll x1mppm = x1mpp + q2 - x5mpp;
	ll x1pmpm = x1pmp + q2 - x5pmp;
	ll x1mmpm = x1mmp + q2 - x5mmp;
	ll x1ppmm = x1ppm + q2 - x5ppm;
	ll x1mpmm = x1mpm + q2 - x5mpm;
	ll x1pmmm = x1pmm + q2 - x5pmm;
	ll x1mmmm = x1mmm + q2 - x5mmm;
	ll x2pppp = x2ppp + x6ppp;
	ll x2mppp = reduce((x2mpp + x6mpp) * g32_1);
	ll x2pmpp = reduce((x2pmp + x6pmp) * g32_2);
	ll x2mmpp = reduce((x2mmp + x6mmp) * g32_3);
	ll x2ppmp = reduce((x2ppm + x6ppm) * g32_4);
	ll x2mpmp = reduce((x2mpm + x6mpm) * g32_5);
	ll x2pmmp = reduce((x2pmm + x6pmm) * g32_6);
	ll x2mmmp = reduce((x2mmm + x6mmm) * g32_7);
	ll x2pppm = reduce((x2ppp + q2 - x6ppp) * g32_8);
	ll x2mppm = reduce((x2mpp + q2 - x6mpp) * g32_9);
	ll x2pmpm = reduce((x2pmp + q2 - x6pmp) * g32_10);
	ll x2mmpm = reduce((x2mmp + q2 - x6mmp) * g32_11);
	ll x2ppmm = reduce((x2ppm + q2 - x6ppm) * g32_12);
	ll x2mpmm = reduce((x2mpm + q2 - x6mpm) * g32_13);
	ll x2pmmm = reduce((x2pmm + q2 - x6pmm) * g32_14);
	ll x2mmmm = reduce((x2mmm + q2 - x6mmm) * g32_15);
	ll x3pppp = x3ppp + x7ppp;
	ll x3mppp = reduce((x3mpp + x7mpp) * g32_1);
	ll x3pmpp = reduce((x3pmp + x7pmp) * g32_2);
	ll x3mmpp = reduce((x3mmp + x7mmp) * g32_3);
	ll x3ppmp = reduce((x3ppm + x7ppm) * g32_4);
	ll x3mpmp = reduce((x3mpm + x7mpm) * g32_5);
	ll x3pmmp = reduce((x3pmm + x7pmm) * g32_6);
	ll x3mmmp = reduce((x3mmm + x7mmm) * g32_7);
	ll x3pppm = reduce((x3ppp + q2 - x7ppp) * g32_8);
	ll x3mppm = reduce((x3mpp + q2 - x7mpp) * g32_9);
	ll x3pmpm = reduce((x3pmp + q2 - x7pmp) * g32_10);
	ll x3mmpm = reduce((x3mmp + q2 - x7mmp) * g32_11);
	ll x3ppmm = reduce((x3ppm + q2 - x7ppm) * g32_12);
	ll x3mpmm = reduce((x3mpm + q2 - x7mpm) * g32_13);
	ll x3pmmm = reduce((x3pmm + q2 - x7pmm) * g32_14);
	ll x3mmmm = reduce((x3mmm + q2 - x7mmm) * g32_15);

	// Stage 6: 
	int g64_idx = n >> 6;
	ll g64_1 = g[g64_idx * 1];
	ll g64_2 = g[g64_idx * 2];
	ll g64_3 = g[g64_idx * 3];
	ll g64_4 = g[g64_idx * 4];
	ll g64_5 = g[g64_idx * 5];
	ll g64_6 = g[g64_idx * 6];
	ll g64_7 = g[g64_idx * 7];
	ll g64_8 = g[g64_idx * 8];
	ll g64_9 = g[g64_idx * 9];
	ll g64_10 = g[g64_idx * 10];
	ll g64_11 = g[g64_idx * 11];
	ll g64_12 = g[g64_idx * 12];
	ll g64_13 = g[g64_idx * 13];
	ll g64_14 = g[g64_idx * 14];
	ll g64_15 = g[g64_idx * 15];
	ll g64_16 = g[g64_idx * 16];
	ll g64_17 = g[g64_idx * 17];
	ll g64_18 = g[g64_idx * 18];
	ll g64_19 = g[g64_idx * 19];
	ll g64_20 = g[g64_idx * 20];
	ll g64_21 = g[g64_idx * 21];
	ll g64_22 = g[g64_idx * 22];
	ll g64_23 = g[g64_idx * 23];
	ll g64_24 = g[g64_idx * 24];
	ll g64_25 = g[g64_idx * 25];
	ll g64_26 = g[g64_idx * 26];
	ll g64_27 = g[g64_idx * 27];
	ll g64_28 = g[g64_idx * 28];
	ll g64_29 = g[g64_idx * 29];
	ll g64_30 = g[g64_idx * 30];
	ll g64_31 = g[g64_idx * 31];

	ll x0ppppp = x0pppp + x2pppp;
	ll x0mpppp = x0mppp + x2mppp;
	ll x0pmppp = x0pmpp + x2pmpp;
	ll x0mmppp = x0mmpp + x2mmpp;
	ll x0ppmpp = x0ppmp + x2ppmp;
	ll x0mpmpp = x0mpmp + x2mpmp;
	ll x0pmmpp = x0pmmp + x2pmmp;
	ll x0mmmpp = x0mmmp + x2mmmp;
	ll x0pppmp = x0pppm + x2pppm;
	ll x0mppmp = x0mppm + x2mppm;
	ll x0pmpmp = x0pmpm + x2pmpm;
	ll x0mmpmp = x0mmpm + x2mmpm;
	ll x0ppmmp = x0ppmm + x2ppmm;
	ll x0mpmmp = x0mpmm + x2mpmm;
	ll x0pmmmp = x0pmmm + x2pmmm;
	ll x0mmmmp = x0mmmm + x2mmmm;
	ll x0ppppm = x0pppp + q2 - x2pppp;
	ll x0mpppm = x0mppp + q2 - x2mppp;
	ll x0pmppm = x0pmpp + q2 - x2pmpp;
	ll x0mmppm = x0mmpp + q2 - x2mmpp;
	ll x0ppmpm = x0ppmp + q2 - x2ppmp;
	ll x0mpmpm = x0mpmp + q2 - x2mpmp;
	ll x0pmmpm = x0pmmp + q2 - x2pmmp;
	ll x0mmmpm = x0mmmp + q2 - x2mmmp;
	ll x0pppmm = x0pppm + q2 - x2pppm;
	ll x0mppmm = x0mppm + q2 - x2mppm;
	ll x0pmpmm = x0pmpm + q2 - x2pmpm;
	ll x0mmpmm = x0mmpm + q2 - x2mmpm;
	ll x0ppmmm = x0ppmm + q2 - x2ppmm;
	ll x0mpmmm = x0mpmm + q2 - x2mpmm;
	ll x0pmmmm = x0pmmm + q2 - x2pmmm;
	ll x0mmmmm = x0mmmm + q2 - x2mmmm;
	ll x1ppppp = x1pppp + x3pppp;
	ll x1mpppp = reduce((x1mppp + x3mppp) * g64_1);
	ll x1pmppp = reduce((x1pmpp + x3pmpp) * g64_2);
	ll x1mmppp = reduce((x1mmpp + x3mmpp) * g64_3);
	ll x1ppmpp = reduce((x1ppmp + x3ppmp) * g64_4);
	ll x1mpmpp = reduce((x1mpmp + x3mpmp) * g64_5);
	ll x1pmmpp = reduce((x1pmmp + x3pmmp) * g64_6);
	ll x1mmmpp = reduce((x1mmmp + x3mmmp) * g64_7);
	ll x1pppmp = reduce((x1pppm + x3pppm) * g64_8);
	ll x1mppmp = reduce((x1mppm + x3mppm) * g64_9);
	ll x1pmpmp = reduce((x1pmpm + x3pmpm) * g64_10);
	ll x1mmpmp = reduce((x1mmpm + x3mmpm) * g64_11);
	ll x1ppmmp = reduce((x1ppmm + x3ppmm) * g64_12);
	ll x1mpmmp = reduce((x1mpmm + x3mpmm) * g64_13);
	ll x1pmmmp = reduce((x1pmmm + x3pmmm) * g64_14);
	ll x1mmmmp = reduce((x1mmmm + x3mmmm) * g64_15);
	ll x1ppppm = reduce((x1pppp + q2 - x3pppp) * g64_16);
	ll x1mpppm = reduce((x1mppp + q2 - x3mppp) * g64_17);
	ll x1pmppm = reduce((x1pmpp + q2 - x3pmpp) * g64_18);
	ll x1mmppm = reduce((x1mmpp + q2 - x3mmpp) * g64_19);
	ll x1ppmpm = reduce((x1ppmp + q2 - x3ppmp) * g64_20);
	ll x1mpmpm = reduce((x1mpmp + q2 - x3mpmp) * g64_21);
	ll x1pmmpm = reduce((x1pmmp + q2 - x3pmmp) * g64_22);
	ll x1mmmpm = reduce((x1mmmp + q2 - x3mmmp) * g64_23);
	ll x1pppmm = reduce((x1pppm + q2 - x3pppm) * g64_24);
	ll x1mppmm = reduce((x1mppm + q2 - x3mppm) * g64_25);
	ll x1pmpmm = reduce((x1pmpm + q2 - x3pmpm) * g64_26);
	ll x1mmpmm = reduce((x1mmpm + q2 - x3mmpm) * g64_27);
	ll x1ppmmm = reduce((x1ppmm + q2 - x3ppmm) * g64_28);
	ll x1mpmmm = reduce((x1mpmm + q2 - x3mpmm) * g64_29);
	ll x1pmmmm = reduce((x1pmmm + q2 - x3pmmm) * g64_30);
	ll x1mmmmm = reduce((x1mmmm + q2 - x3mmmm) * g64_31);

	// Stage 7: 
	curr_y[0] = x0ppppp + x1ppppp;
	curr_y[1 * stride] = x0mpppp + x1mpppp;
	curr_y[2 * stride] = x0pmppp + x1pmppp;
	curr_y[3 * stride] = x0mmppp + x1mmppp;
	curr_y[4 * stride] = x0ppmpp + x1ppmpp;
	curr_y[5 * stride] = x0mpmpp + x1mpmpp;
	curr_y[6 * stride] = x0pmmpp + x1pmmpp;
	curr_y[7 * stride] = x0mmmpp + x1mmmpp;
	curr_y[8 * stride] = x0pppmp + x1pppmp;
	curr_y[9 * stride] = x0mppmp + x1mppmp;
	curr_y[10 * stride] = x0pmpmp + x1pmpmp;
	curr_y[11 * stride] = x0mmpmp + x1mmpmp;
	curr_y[12 * stride] = x0ppmmp + x1ppmmp;
	curr_y[13 * stride] = x0mpmmp + x1mpmmp;
	curr_y[14 * stride] = x0pmmmp + x1pmmmp;
	curr_y[15 * stride] = x0mmmmp + x1mmmmp;
	curr_y[16 * stride] = x0ppppm + x1ppppm;
	curr_y[17 * stride] = x0mpppm + x1mpppm;
	curr_y[18 * stride] = x0pmppm + x1pmppm;
	curr_y[19 * stride] = x0mmppm + x1mmppm;
	curr_y[20 * stride] = x0ppmpm + x1ppmpm;
	curr_y[21 * stride] = x0mpmpm + x1mpmpm;
	curr_y[22 * stride] = x0pmmpm + x1pmmpm;
	curr_y[23 * stride] = x0mmmpm + x1mmmpm;
	curr_y[24 * stride] = x0pppmm + x1pppmm;
	curr_y[25 * stride] = x0mppmm + x1mppmm;
	curr_y[26 * stride] = x0pmpmm + x1pmpmm;
	curr_y[27 * stride] = x0mmpmm + x1mmpmm;
	curr_y[28 * stride] = x0ppmmm + x1ppmmm;
	curr_y[29 * stride] = x0mpmmm + x1mpmmm;
	curr_y[30 * stride] = x0pmmmm + x1pmmmm;
	curr_y[31 * stride] = x0mmmmm + x1mmmmm;
	curr_y[32 * stride] = x0ppppp + q2 - x1ppppp;
	curr_y[33 * stride] = x0mpppp + q2 - x1mpppp;
	curr_y[34 * stride] = x0pmppp + q2 - x1pmppp;
	curr_y[35 * stride] = x0mmppp + q2 - x1mmppp;
	curr_y[36 * stride] = x0ppmpp + q2 - x1ppmpp;
	curr_y[37 * stride] = x0mpmpp + q2 - x1mpmpp;
	curr_y[38 * stride] = x0pmmpp + q2 - x1pmmpp;
	curr_y[39 * stride] = x0mmmpp + q2 - x1mmmpp;
	curr_y[40 * stride] = x0pppmp + q2 - x1pppmp;
	curr_y[41 * stride] = x0mppmp + q2 - x1mppmp;
	curr_y[42 * stride] = x0pmpmp + q2 - x1pmpmp;
	curr_y[43 * stride] = x0mmpmp + q2 - x1mmpmp;
	curr_y[44 * stride] = x0ppmmp + q2 - x1ppmmp;
	curr_y[45 * stride] = x0mpmmp + q2 - x1mpmmp;
	curr_y[46 * stride] = x0pmmmp + q2 - x1pmmmp;
	curr_y[47 * stride] = x0mmmmp + q2 - x1mmmmp;
	curr_y[48 * stride] = x0ppppm + q2 - x1ppppm;
	curr_y[49 * stride] = x0mpppm + q2 - x1mpppm;
	curr_y[50 * stride] = x0pmppm + q2 - x1pmppm;
	curr_y[51 * stride] = x0mmppm + q2 - x1mmppm;
	curr_y[52 * stride] = x0ppmpm + q2 - x1ppmpm;
	curr_y[53 * stride] = x0mpmpm + q2 - x1mpmpm;
	curr_y[54 * stride] = x0pmmpm + q2 - x1pmmpm;
	curr_y[55 * stride] = x0mmmpm + q2 - x1mmmpm;
	curr_y[56 * stride] = x0pppmm + q2 - x1pppmm;
	curr_y[57 * stride] = x0mppmm + q2 - x1mppmm;
	curr_y[58 * stride] = x0pmpmm + q2 - x1pmpmm;
	curr_y[59 * stride] = x0mmpmm + q2 - x1mmpmm;
	curr_y[60 * stride] = x0ppmmm + q2 - x1ppmmm;
	curr_y[61 * stride] = x0mpmmm + q2 - x1mpmmm;
	curr_y[62 * stride] = x0pmmmm + q2 - x1pmmmm;
	curr_y[63 * stride] = x0mmmmm + q2 - x1mmmmm;

}
