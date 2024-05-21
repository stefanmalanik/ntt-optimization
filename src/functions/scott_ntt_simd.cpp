#include "scott_ntt_simd.h"
#include "fft_helper/helper.h"

#include <cmath>
#include <iostream>
#include <cassert>

using namespace std;

ScottNTT_SIMD::ScottNTT_SIMD(int log2n, ll q_p, ll w_p): 
    BaseNTT(log2n, q_p, w_p),
    y(n, 0)
{
    mu = inverse((1UL << word_size) - q_p, 1UL << word_size);
    r2 = (1UL << word_size) % q_p;
    r2 = (r2 * r2) % q_p;
    R = (1UL << word_size);
    q2 = 2 * q_p;

    q_reg = _mm256_set1_epi64x(q_p);
    q2_reg = _mm256_set1_epi64x(q2);
    mu_reg = _mm256_set1_epi64x(mu);
    r2_reg = _mm256_set1_epi64x(r2);
    ones_reg = _mm256_set1_epi64x(1);
    
    for(int i = 0; i < n; i++){
        g[i] = reduce(g[i] * r2);
    }
}

std::string ScottNTT_SIMD::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTT_SIMD::get_static_name()
{
    return "scott-ntt-simd";
}

ull ScottNTT_SIMD::get_ops()
{
    return 16*n + get_ops_rec(n);
}

void ScottNTT_SIMD::print_status(){
    cout << "x:";
    for (int i = 0; i < n; i++)
    {
        cout << x_in[i] << " ";
    }
    cout << endl;
    cout << "y:";
    for (int i = 0; i < n; i++)
    {
        cout << y[i] << " ";
    }
    cout << endl;
}

ull ScottNTT_SIMD::get_ops_rec(ll curr_n){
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

vector<ll> ScottNTT_SIMD::get_output()
{
    return y;
}

void ScottNTT_SIMD::run()
{
    // Start recursion
    int i = 0;
    for(; i < n - 3; i += 4){
        __m256i x_reg = _mm256_loadu_si256((__m256i*)(x_in.data() + i));
        __m256i temp1_reg = _mm256_mul_epu32(x_reg, r2_reg);
        __m256i temp2_reg = reduce_simd(temp1_reg);
        _mm256_storeu_si256((__m256i*)(x_in.data() + i), temp2_reg);
    }
    for(; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec2(log2n, x_in.data(), y.data(), 1);
    
    for(int i = 0; i < n - 3; i += 4){
        __m256i y_reg = _mm256_loadu_si256((__m256i*)(y.data() + i));
        // y[i]=reduce(y[i]);
        __m256i temp1_reg = reduce_simd(y_reg);
        // y[i]-=q;
        __m256i temp2_reg = _mm256_sub_epi64(temp1_reg, q_reg);  

		// y[i]+=(y[i]>>(word_size-1))&q;
        __m256i temp3_reg = _mm256_srli_epi64(temp2_reg, word_size - 1);
        __m256i temp4_reg = _mm256_and_si256(temp3_reg, q_reg);
        __m256i temp5_reg = _mm256_add_epi64(temp4_reg, temp2_reg);
        _mm256_storeu_si256((__m256i*)(y.data() + i), temp5_reg);
    }
    for(; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}

inline ll ScottNTT_SIMD::reduce(ll x){
    ull m = (mu * x) & (R-1);
    ll res = (m * q + x) >> word_size;
    return res;
}

inline __m256i ScottNTT_SIMD::reduce_simd(__m256i x_reg){
    // __m256i x_reg = _mm256_set1_epi64x(x);

    // ull m = (mu * x) & (R-1);

    // No need for R mask because it will be dropped in the next step
    __m256i m_64_reg = _mm256_mul_epu32(mu_reg, x_reg);

    // ll res = (m * q + x) >> word_size;
    __m256i temp1 = _mm256_mul_epu32(m_64_reg, q_reg);
    __m256i temp2 = _mm256_add_epi64(temp1, x_reg);
    __m256i res_reg = _mm256_srli_epi64(temp2, word_size);

    return res_reg;
}

void ScottNTT_SIMD::fft_rec2(int curr_log2n, ll* curr_x, ll* curr_y, int stride)
{
    // print_status();
    if (curr_log2n == 0)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    // int radix = 2;
    int m = 1 << (curr_log2n - 1);

    // Split on tasks
    fft_rec2(curr_log2n - 1, curr_x, curr_y, stride << 1);
    fft_rec2(curr_log2n - 1, curr_x + stride, curr_y + m, stride << 1);

    int g_stride = (1 << (log2n - curr_log2n));
    int k = 0, g_idx = 0;

    __m256i g_offset = _mm256_set_epi64x(g_stride * 3, g_stride * 2, g_stride, 0); 

    for (; k < m - 3; k += 4, g_idx += g_stride * 4)
    {
        // ll curr_g, t, v;
        // ll x, u, t1, t2;
        __m256i curr_g_reg, t_reg, v_reg;
        __m256i x_reg, u_reg, t1_reg, t2_reg, t3_reg;
        // curr_g = g[g_idx]; // curr_n root of unity
        curr_g_reg = _mm256_i64gather_epi64(g.data() + g_idx, g_offset, 8);
        // t = curr_y[k];
        t_reg = _mm256_loadu_si256((__m256i*)(curr_y + k));
        // v = curr_y[k + m];
        v_reg = _mm256_loadu_si256((__m256i*)(curr_y + k + m));

        // x = v * curr_g;
        x_reg = _mm256_mul_epu32(v_reg, curr_g_reg);
        // u = reduce(x);
        u_reg = reduce_simd(x_reg);
        // t1 = t + u;
        t1_reg = _mm256_add_epi64(t_reg, u_reg);
        // t2 = t + q2 - u;
        t2_reg = _mm256_add_epi64(t_reg, q2_reg);
        t3_reg = _mm256_sub_epi64(t2_reg, u_reg);

        // cout << "t1: " << t1 << " t2: " << t2 << endl;
        // cout << "t1_reg: " << _mm256_extract_epi64(t1_reg, 0) << endl;
        // cout << "t2_reg: " << _mm256_extract_epi64(t2_reg, 0) << endl;
        // cout << "t3_reg: " << _mm256_extract_epi64(t3_reg, 0) << endl;

        // curr_y[k] = t1;
        _mm256_storeu_si256((__m256i*)(curr_y + k), t1_reg);
        // curr_y[k + m] = t2;
        _mm256_storeu_si256((__m256i*)(curr_y + k + m), t3_reg);
    }
    for (; k < m; k ++, g_idx += g_stride)
    {
        ll curr_g, t, v;
        ll x, u, t1, t2;

        curr_g = g[g_idx]; // curr_n root of unity
        t = curr_y[k];
        v = curr_y[k + m];
        
        x = v * curr_g;
        u = reduce(x);
        t1 = t + u;
        t2 = t + q2 - u;

        curr_y[k] = t1;
        curr_y[k + m] = t2;
    }
}
