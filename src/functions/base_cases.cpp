#include "base_cases.h"
#include <cmath>
#include <iostream>
#include <cassert>
#include<array> 

using namespace std;

Base_cases::Base_cases(int log2n, ll q_p, ll w_p): 
    BaseNTT(log2n, q_p, w_p),
    y(n, 0)
{
    word_size = 32UL;
    R = (1UL << word_size);
    mu = inverse((1UL << word_size) - q_p, 1UL << word_size);
    r2 = (1UL << word_size) % q_p;
    r2 = (r2 * r2) % q_p;
}

std::string Base_cases::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string Base_cases::get_static_name()
{
    return "base-cases";
}

ull Base_cases::get_ops()
{
    // return 16*n + get_ops_rec(n);
    return 4*n*log2n + 4*n;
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
    ull ops = 0;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (int k = 0; k < curr_n / 2; k++)
    {
        ops += 16;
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

    fft_rec(n, x.data(), y.data(), 1);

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
    return true;
}

bool Base_cases::use_base_case16()
{
    return true;
}

bool Base_cases::use_base_case8()
{
    return true;
}

bool Base_cases::use_base_case4()
{
    return true;
}

int Base_cases::choose_radix()
{
    return 2;
}

ll Base_cases::reduce(ll x){
    ull m = (mu * x) & (R-1);
    ll res = (m * q + x) >> word_size;
    return res;
}

void Base_cases::fft_rec(int curr_n, ll* curr_x, ll* curr_y, int stride)
{
    // print_status();
    if(curr_n == 64 && use_base_case64())
    {
        fft_base_case64(curr_x, curr_y, stride);
        return;
    }
    else if(curr_n == 32 && use_base_case32())
    {
        fft_base_case32(curr_x, curr_y, stride);
        return;
    }
    else if(curr_n == 16 && use_base_case16())
    {
        fft_base_case16(curr_x, curr_y, stride);
        return;
    }
    else if(curr_n == 8 && use_base_case8())
    {
        fft_base_case8(curr_x, curr_y, stride);
        return;
    }
    else if(curr_n == 4 && use_base_case4())
    {
        fft_base_case4(curr_x, curr_y, stride);
        return;
    }
    else if (curr_n == 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }

    int radix = choose_radix();
    if(curr_n < radix) radix = 2;
    int m = curr_n / radix;

    // Split on tasks
    for (int i = 0; i < radix; i++)
    {
        fft_rec(m, curr_x + i*stride, curr_y + i*m, radix * stride);
    }

    // Calculate DFT
    for (int k = 0; k < m; k++)
    {
        fft_scaled(radix, curr_y, m, k);
    }
}

void Base_cases::mult(ll& x, ll* curr_y, ll d, int idx, int stride)
{ 
    double y; 
    d = reduce(d * r2);
    y = curr_y[stride*idx]; 
    x = reduce(y * d);
}

void Base_cases::fft_scaled(int radix, ll* curr_y, int stride, int k)
{
    if(radix == 2)
    {
        ll curr_g = reduce(g[(n / (2*stride))*k] * r2);
        ll t = curr_y[k];
        ll u = reduce(curr_y[k + stride] * curr_g);

        curr_y[k] = t + u;
        curr_y[k + stride] = t + 2*q - u;
    }
    else if(radix == 4)
    {   
        ll x0,x1,x2,x3;
        mult(x0, curr_y, g[n/(radix*stride)*k*0], 0, stride);
        mult(x1, curr_y, g[n/(radix*stride)*k*1], 1, stride);
        mult(x2, curr_y, g[n/(radix*stride)*k*2], 2, stride);
        mult(x3, curr_y, g[n/(radix*stride)*k*3], 3, stride);

        // curr_y[stride*0] = reduce(reduce(g[(n/4)*0*0]*r2)*x0) + reduce(reduce(g[(n/4)*0*1]*r2)*x1) + reduce(reduce(g[(n/4)*0*2]*r2)*x2) + reduce(reduce(g[(n/4)*0*3]*r2)*x3);  
        // curr_y[stride*1] = reduce(reduce(g[(n/4)*1*0]*r2)*x0) + reduce(reduce(g[(n/4)*1*1]*r2)*x1) + reduce(reduce(g[(n/4)*1*2]*r2)*x2) + reduce(reduce(g[(n/4)*1*3]*r2)*x3);
        // curr_y[stride*2] = reduce(reduce(g[(n/4)*2*0]*r2)*x0) + reduce(reduce(g[(n/4)*2*1]*r2)*x1) + reduce(reduce(g[(n/4)*2*2]*r2)*x2) + reduce(reduce(g[(n/4)*2*3]*r2)*x3);
        // curr_y[stride*3] = reduce(reduce(g[(n/4)*3*0]*r2)*x0) + reduce(reduce(g[(n/4)*3*1]*r2)*x1) + reduce(reduce(g[(n/4)*3*2]*r2)*x2) + reduce(reduce(g[(n/4)*3*3]*r2)*x3);  

        // The stride
        int curr_stride = 1 * stride;
        int s;

        // The g-s

        ll g0 = reduce(g[0] * r2);
        ll g4_1 = reduce(g[n >> 2] * r2);

        // The core

        s = 0;
        ll CASE4_1_CASE2_1_t1 = x0;
        s += curr_stride;
        ll CASE4_1_CASE2_2_t1 = x1;
        s += curr_stride;
        ll CASE4_1_CASE2_1_u1 = reduce(x2 * g0);
        s += curr_stride;
        ll CASE4_1_CASE2_2_u1 = reduce(x3 * g0);
        ll CASE4_1_t1 = CASE4_1_CASE2_1_t1 + CASE4_1_CASE2_1_u1;
        ll CASE4_1_t2 = CASE4_1_CASE2_1_t1 + 2*q - CASE4_1_CASE2_1_u1;
        ll CASE4_1_u1 = reduce((CASE4_1_CASE2_2_t1 + CASE4_1_CASE2_2_u1) * g0);
        ll CASE4_1_u2 = reduce((CASE4_1_CASE2_2_t1 + 2*q - CASE4_1_CASE2_2_u1) * g4_1);

        // The assignement

        curr_y[0] = CASE4_1_t1 + CASE4_1_u1;
        curr_y[stride] = CASE4_1_t2 + CASE4_1_u2;
        curr_y[2*stride] = CASE4_1_t1 + 2*q - CASE4_1_u1;
        curr_y[3*stride] = CASE4_1_t2 + 2*q - CASE4_1_u2;

        // ll scale_g1 = reduce(g[0] * r2);
        // ll scale_g2 = reduce(g[(n/(4*stride))*k] * r2);
        // ll scale_g3 = reduce(g[(n/(4*stride))*2*k] * r2);
        // ll scale_g4 = reduce(g[(n/(4*stride))*3*k] * r2);


        // ll curr_g = reduce(g[0] * r2);
        // ll curr_g2 = reduce(g[n >> 2] * r2);
        // int s = 0;
        // ll t1 = reduce(curr_y[s] * scale_g1);
        // s+=stride;
        // ll t2 = reduce(curr_y[s] * scale_g2);
        // s+=stride;
        // ll u1 = reduce(reduce(curr_y[s] * curr_g) * scale_g3);
        // s+=stride;
        // ll u2 = reduce(reduce(curr_y[s] * curr_g) * scale_g4);
        // ll u3 = reduce((t2 + u2) * curr_g);
        // ll u4 = reduce((t2 + 2*q - u2) * curr_g2);
        // ll t3 = t1 + u1;
        // ll t4 = t1 + 2*q - u1;

        // curr_y[0] = t3 + u3;
        // curr_y[stride] = t4 + u4;
        // curr_y[2*stride] = t3 + 2*q - u3;
        // curr_y[3*stride] = t4 + 2*q - u4;

        // The stride

    }
}

// void Base_cases::fft_base4(ll* curr_x, ll* curr_y, int stride)
// {
//     int radix = 2;
//     int m = 4 / radix;

//     int m1 = 2 / radix;
//     int m2 = 2 / radix;

//     ll* curr_x1 = curr_x;
//     ll* curr_x2 = curr_x + stride;
//     ll* curr_y1 = curr_y;
//     ll* curr_y2 = curr_y + m;

//     int stride1 = radix * stride;
//     int stride2 = radix * stride;

//     // the end of the recursion
//     curr_y1[0] = curr_x1[0];
//     curr_y1[m1] = curr_x1[stride1];

//     // cout << curr_y1[0] << "\n" << std::flush;

//     // compute DFT2
//     for (int k = 0; k < m1; k++)
//     {
//         ll curr_g = reduce(g[k * (n / 2)] * r2); // second root of unity
//         ll t = curr_y1[k];
//         ll u = reduce(curr_y1[k + m1] * curr_g);

//         curr_y1[k] = t + u;
//         curr_y1[k + m1] = t + 2*q - u;
//     }
//     // cout << curr_y1[0] << "\n" << std::flush;
    
//     curr_y2[0] = curr_x2[0];
//     curr_y2[m2] = curr_x2[stride2];
//     // cout << curr_y2[m2] << "\n" << std::flush;
//     // compute DFT2
//     for (int k = 0; k < m2; k++)
//     {
//         ll curr_g = reduce(g[k * (n / 2)] * r2); // second root of unity
//         ll t = curr_y2[k];
//         ll u = reduce(curr_y2[k + m2] * curr_g);

//         curr_y2[k] = t + u;
//         curr_y2[k + m2] = t + 2*q - u;
//     }
//     // cout << curr_y2[0] << "\n" << std::flush;


//     // compute DFT2
//     for (int k = 0; k < m; k++)
//     {
//         ll curr_g = reduce(g[k * (n / 4)] * r2); // curr_n root of unity
//         ll t = curr_y[k];
//         ll u = reduce(curr_y[k + m] * curr_g);

//         curr_y[k] = t + u;
//         curr_y[k + m] = t + 2*q - u;
//     }
// }


// Implement base cases for n = 4, 8, 16, 32, 64

// void Base_cases::fft_base_case4(ll* curr_x, ll* curr_y, int stride)
// {
//     // the stride
//     int curr_stride = stride;
//     int s;

//     // the g-s
//     ll g0 = reduce(g[0] * r2);
//     ll g4_1 = reduce(g[n >> 2] * r2);

//     s = 0;
//     // the core
//     ll CASE4_1_CASE2_1_t1 = curr_x[s];
//     s+=curr_stride;
//     ll CASE4_1_CASE2_2_t1 = curr_x[s];
//     s+=curr_stride;
//     ll CASE4_1_CASE2_1_u1 = reduce(curr_x[s] * g0);
//     s+=curr_stride;
//     ll CASE4_1_CASE2_2_u1 = reduce(curr_x[s] * g0);

//     ll CASE4_1_t1 = CASE4_1_CASE2_1_t1 + CASE4_1_CASE2_1_u1;
//     ll CASE4_1_t2 = CASE4_1_CASE2_1_t1 + 2*q - CASE4_1_CASE2_1_u1;
//     ll CASE4_1_u1 = reduce((CASE4_1_CASE2_2_t1 + CASE4_1_CASE2_2_u1) * g0);
//     ll CASE4_1_u2 = reduce((CASE4_1_CASE2_2_t1 + 2*q - CASE4_1_CASE2_2_u1) * g4_1);

//     // the assignement
//     curr_y[0] = CASE4_1_t1 + CASE4_1_u1;
//     curr_y[1] = CASE4_1_t2 + CASE4_1_u2;
//     curr_y[2] = CASE4_1_t1 + 2*q - CASE4_1_u1;
//     curr_y[3] = CASE4_1_t2 + 2*q - CASE4_1_u2;
// }


// // 1. unpack and rename and add to addresses
// // 2. replace curr_y reads

// void Base_cases::fft_base_case8(ll* curr_x, ll* curr_y, int stride)
// {
//     // the stride
//     int curr_stride = 2*stride; // use 2^{log_2(n) - 2}*stride = n/4 * stride
//     int s;

//     // the-gs
//     ll g0 = reduce(g[0] * r2);
//     ll g4_1 = reduce(g[n >> 2] * r2);
//     ll g8_1 = reduce(g[(n >> 3)] * r2);
//     ll g8_2 = reduce(g[(n >> 3)*2] * r2);
//     ll g8_3 = reduce(g[(n >> 3)*3] * r2);

//     // the core
//     s = 0;
//     ll CASE8_1_CASE4_1_CASE2_1_t1 = curr_x[s];
//     s+=curr_stride;
//     ll CASE8_1_CASE4_1_CASE2_2_t1 = curr_x[s];
//     s+=curr_stride;
//     ll CASE8_1_CASE4_1_CASE2_1_u1 = reduce(curr_x[s] * g0);
//     s+=curr_stride;
//     ll CASE8_1_CASE4_1_CASE2_2_u1 = reduce(curr_x[s] * g0);

//     ll CASE8_1_CASE4_1_t1 = CASE8_1_CASE4_1_CASE2_1_t1 + CASE8_1_CASE4_1_CASE2_1_u1;
//     ll CASE8_1_CASE4_1_t2 = CASE8_1_CASE4_1_CASE2_1_t1 + 2*q - CASE8_1_CASE4_1_CASE2_1_u1;
//     ll CASE8_1_CASE4_1_u1 = reduce((CASE8_1_CASE4_1_CASE2_2_t1 + CASE8_1_CASE4_1_CASE2_2_u1) * g0);
//     ll CASE8_1_CASE4_1_u2 = reduce((CASE8_1_CASE4_1_CASE2_2_t1 + 2*q - CASE8_1_CASE4_1_CASE2_2_u1) * g4_1);


//     s = stride;
//     ll CASE8_1_CASE4_2_CASE2_1_t1 = curr_x[s];
//     s+=curr_stride;
//     ll CASE8_1_CASE4_2_CASE2_2_t1 = curr_x[s];
//     s+=curr_stride;
//     ll CASE8_1_CASE4_2_CASE2_1_u1 = reduce(curr_x[s] * g0);
//     s+=curr_stride;
//     ll CASE8_1_CASE4_2_CASE2_2_u1 = reduce(curr_x[s] * g0);

//     ll CASE8_1_CASE4_2_t1 = CASE8_1_CASE4_2_CASE2_1_t1 + CASE8_1_CASE4_2_CASE2_1_u1;
//     ll CASE8_1_CASE4_2_t2 = CASE8_1_CASE4_2_CASE2_1_t1 + 2*q - CASE8_1_CASE4_2_CASE2_1_u1;
//     ll CASE8_1_CASE4_2_u1 = reduce((CASE8_1_CASE4_2_CASE2_2_t1 + CASE8_1_CASE4_2_CASE2_2_u1) * g0);
//     ll CASE8_1_CASE4_2_u2 = reduce((CASE8_1_CASE4_2_CASE2_2_t1 + 2*q - CASE8_1_CASE4_2_CASE2_2_u1) * g4_1);


//     ll CASE8_1_t1 = CASE8_1_CASE4_1_t1 + CASE8_1_CASE4_1_u1;
//     ll CASE8_1_t2 =  CASE8_1_CASE4_1_t2 + CASE8_1_CASE4_1_u2;
//     ll CASE8_1_t3 = CASE8_1_CASE4_1_t1 + 2*q - CASE8_1_CASE4_1_u1;
//     ll CASE8_1_t4 = CASE8_1_CASE4_1_t2 + 2*q - CASE8_1_CASE4_1_u2;
//     ll CASE8_1_u1 = reduce((CASE8_1_CASE4_2_t1 + CASE8_1_CASE4_2_u1) * g0);
//     ll CASE8_1_u2 = reduce((CASE8_1_CASE4_2_t2 + CASE8_1_CASE4_2_u2) * g8_1);
//     ll CASE8_1_u3 = reduce((CASE8_1_CASE4_2_t1 + 2*q - CASE8_1_CASE4_2_u1) * g8_2);
//     ll CASE8_1_u4 = reduce((CASE8_1_CASE4_2_t2 + 2*q - CASE8_1_CASE4_2_u2)* g8_3);

//     // the asssignement
//     curr_y[0] = CASE8_1_t1 + CASE8_1_u1;
//     curr_y[1] = CASE8_1_t2 + CASE8_1_u2;
//     curr_y[2] = CASE8_1_t3 + CASE8_1_u3;
//     curr_y[3] = CASE8_1_t4 + CASE8_1_u4;
//     curr_y[4] = CASE8_1_t1 + 2*q - CASE8_1_u1;
//     curr_y[5] = CASE8_1_t2 + 2*q - CASE8_1_u2;
//     curr_y[6] = CASE8_1_t3 + 2*q - CASE8_1_u3;
//     curr_y[7] = CASE8_1_t4 + 2*q - CASE8_1_u4;
// }


// void Base_cases::fft_base_case8(ll* curr_x, ll* curr_y, int stride)
// {
//     int m = 4;
//     // first recursive call dft4
//     int stride1 = stride + stride;

//     ll curr_g11 = reduce(g[0] * r2);
//     ll curr_g21 = reduce(g[n >> 2] * r2);
//     int s1 = 0;
//     ll t11 = curr_x[s1];
//     s1+=stride1;
//     ll t21 = curr_x[s1];
//     s1+=stride1;
//     ll u11 = reduce(curr_x[s1] * curr_g11);
//     s1+=stride1;
//     ll u21 = reduce(curr_x[s1] * curr_g11);
//     ll u31 = reduce((t21 + u21) * curr_g11);
//     ll u41 = reduce((t21 + 2*q - u21) * curr_g21);
//     ll t31 = t11 + u11;
//     ll t41 = t11 + 2*q - u11;

//     curr_y[0] = t31 + u31;
//     curr_y[1] = t41 + u41;
//     curr_y[2] = t31 + 2*q - u31;
//     curr_y[3] = t41 + 2*q - u41;

//     cout << curr_y[0] << endl;
//     // second recursive call dft4
//     ll* curr_x0 = curr_x + stride;
//     ll* curr_y0 = curr_y + m;

//     ll curr_g12 = reduce(g[0] * r2);
//     ll curr_g22 = reduce(g[n >> 2] * r2);
//     int s2 = 0;
//     ll t12 = curr_x0[s2];
//     s2+=stride1;
//     ll t22 = curr_x0[s2];
//     s2+=stride1;
//     ll u12 = reduce(curr_x0[s2] * curr_g12);
//     s2+=stride1;
//     ll u22 = reduce(curr_x0[s2] * curr_g12);
//     ll u32 = reduce((t22 + u22) * curr_g12);
//     ll u42= reduce((t22 + 2*q - u22) * curr_g22);
//     ll t32 = t12 + u12;
//     ll t42 = t12 + 2*q - u12;

//     curr_y0[0] = t32 + u32;
//     curr_y0[1] = t42 + u42;
//     curr_y0[2] = t32 + 2*q - u32;
//     curr_y0[3] = t42 + 2*q - u42;
//     cout << curr_y[0] << endl;


//     // the scaled twiddle

//     ll curr_g3 = reduce(g[0] * r2); 
//     ll t3 = curr_y[0];
//     ll u3 = reduce(curr_y[stride] * curr_g3);

//     curr_y[0] = t3 + u3;
//     curr_y[stride] = t3 + 2*q - u3;

//     ll curr_g4 = reduce(g[(n / (2*stride))] * r2);
//     ll t4 = curr_y[1];
//     ll u4 = reduce(curr_y[1 + stride] * curr_g4);

//     curr_y[1] = t4 + u4;
//     curr_y[1 + stride] = t4 + 2*q - u4;
// }
