#include "scott_ntt_simd.h"
#include "fft_helper/helper.h"

#include <cmath>
#include <iostream>
#include <cassert>

using namespace std;

ScottNTT_SIMD::ScottNTT_SIMD(int log2n, ll q_p, ll w_p): 
    BaseWithSimpleGY(log2n, q_p, w_p)
{
    mu = inverse((1UL << word_size) - q_p, 1UL << word_size);
    r2 = (1UL << word_size) % q_p;
    r2 = (r2 * r2) % q_p;
    R = (1UL << word_size);
    q2 = 2 * q_p;

    // q_reg = _mm256_set1_epi64x(q_p);
    // q2_reg = _mm256_set1_epi64x(q2);
    // mu_reg = _mm256_set1_epi64x(mu);
    // r2_reg = _mm256_set1_epi64x(r2);
    // ones_reg = _mm256_set1_epi64x(1);
    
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

void ScottNTT_SIMD::run()
{
    // Start recursion
    ireg r2_reg = _mm256_set1_epi64x(r2);
    ireg q_reg = _mm256_set1_epi64x(q);
    ireg mu_reg = _mm256_set1_epi64x(mu);

    int i = 0;
    for(; i < n - 3; i += 4){
        ireg x_reg = _mm256_loadu_si256((ireg*)(x_in + i));
        ireg temp1_reg = _mm256_mul_epu32(x_reg, r2_reg);
        ireg temp2_reg = reduce_simd(temp1_reg, mu_reg, q_reg);
        _mm256_storeu_si256((ireg*)(x_in + i), temp2_reg);
    }
    for(; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec2(log2n, x_in, y, 1);
    
    for(int i = 0; i < n - 3; i += 4){
        ireg y_reg = _mm256_loadu_si256((ireg*)(y + i));
        // y[i]=reduce(y[i]);
        ireg temp1_reg = reduce_simd(y_reg, mu_reg, q_reg);
        // y[i]-=q;
        ireg temp2_reg = _mm256_sub_epi64(temp1_reg, q_reg);  

		// y[i]+=(y[i]>>(word_size-1))&q;
        ireg temp3_reg = _mm256_srli_epi64(temp2_reg, word_size - 1);
        ireg temp4_reg = _mm256_and_si256(temp3_reg, q_reg);
        ireg temp5_reg = _mm256_add_epi64(temp4_reg, temp2_reg);
        _mm256_storeu_si256((ireg*)(y + i), temp5_reg);
    }
    for(; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}

FORCE_INLINE
ll ScottNTT_SIMD::reduce(ll x){
    ull m = (mu * x) & (R-1);
    ll res = (m * q + x) >> word_size;
    return res;
}

FORCE_INLINE
ireg ScottNTT_SIMD::reduce_simd(ireg x_reg, ireg mu_reg, ireg q_reg){
    // ireg x_reg = _mm256_set1_epi64x(x);

    // ull m = (mu * x) & (R-1);

    // No need for R mask because it will be dropped in the next step
    ireg m_64_reg = _mm256_mul_epu32(mu_reg, x_reg);

    // ll res = (m * q + x) >> word_size;
    ireg temp1 = _mm256_mul_epu32(m_64_reg, q_reg);
    ireg temp2 = _mm256_add_epi64(temp1, x_reg);
    ireg res_reg = _mm256_srli_epi64(temp2, word_size);

    return res_reg;
}

void ScottNTT_SIMD::fft_rec2(int curr_log2n, ll*__restrict__ curr_x, ll *__restrict__ curr_y, int stride)
{
    // Set static registers
    ireg q_reg = _mm256_set1_epi64x(q);
    ireg q2_reg = _mm256_set1_epi64x(q2);
    ireg mu_reg = _mm256_set1_epi64x(mu);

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
    ireg g_offset = _mm256_set_epi64x(g_stride * 3, g_stride * 2, g_stride, 0); 

    auto loop_lambda = [&](ireg curr_g_reg, ireg& in_0, ireg& in_1){
        // ll curr_g, t, v;
        // ll x, u, t1, t2;
        ireg t_reg, v_reg;
        ireg x_reg, u_reg, t1_reg, t2_reg, t3_reg;
        // // curr_g = g[g_idx]; // curr_n root of unity
        // curr_g_reg = _mm256_i64gather_epi64(g.data() + g_idx, g_offset, 8);
        // // t = curr_y[k];
        // t_reg = _mm256_loadu_si256((ireg*)(curr_y + k));
        t_reg = in_0;
        // // v = curr_y[k + m];
        // v_reg = _mm256_loadu_si256((ireg*)(curr_y + k + m));
        v_reg = in_1;

        // x = v * curr_g;
        x_reg = _mm256_mul_epu32(v_reg, curr_g_reg);
        // u = reduce(x);
        u_reg = reduce_simd(x_reg, mu_reg, q_reg);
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
        // _mm256_storeu_si256((ireg*)(curr_y + k), t1_reg);
        in_0 = t1_reg;
        // curr_y[k + m] = t2;
        // _mm256_storeu_si256((ireg*)(curr_y + k + m), t3_reg);
        in_1 = t3_reg;
    };

    int g_stride4 = g_stride * 4;
    int k = 0, g_idx = 0;

    constexpr int unr = 4;
    for (; k < m - 4 * unr + 1; k += 4 * unr, g_idx += g_stride4 * unr)
    {
        // Load all
        ireg g_reg_0 = _mm256_i64gather_epi64(g + g_idx, g_offset, 8);
        ireg g_reg_1 = _mm256_i64gather_epi64(g + g_idx + g_stride4, g_offset, 8);
        ireg g_reg_2 = _mm256_i64gather_epi64(g + g_idx + g_stride4 * 2, g_offset, 8);
        ireg g_reg_3 = _mm256_i64gather_epi64(g + g_idx + g_stride4 * 3, g_offset, 8);
        
        ireg in_0_0 = _mm256_loadu_si256((ireg*)(curr_y + k));
        ireg in_0_1 = _mm256_loadu_si256((ireg*)(curr_y + k + 4));
        ireg in_0_2 = _mm256_loadu_si256((ireg*)(curr_y + k + 8));
        ireg in_0_3 = _mm256_loadu_si256((ireg*)(curr_y + k + 12));

        ireg in_1_0 = _mm256_loadu_si256((ireg*)(curr_y + k + m));
        ireg in_1_1 = _mm256_loadu_si256((ireg*)(curr_y + k + m + 4));
        ireg in_1_2 = _mm256_loadu_si256((ireg*)(curr_y + k + m + 8));
        ireg in_1_3 = _mm256_loadu_si256((ireg*)(curr_y + k + m + 12));

        // Apply lambda
        loop_lambda(g_reg_0, in_0_0, in_1_0);
        loop_lambda(g_reg_1, in_0_1, in_1_1);
        loop_lambda(g_reg_2, in_0_2, in_1_2);
        loop_lambda(g_reg_3, in_0_3, in_1_3);
        // loop_lambda(k, g_idx);
        // loop_lambda(k + 4, g_idx + g_stride4);
        // loop_lambda(k + 8, g_idx + g_stride4 * 2);
        // loop_lambda(k + 12, g_idx + g_stride4 * 3);

        // Store all
        _mm256_storeu_si256((ireg*)(curr_y + k), in_0_0);
        _mm256_storeu_si256((ireg*)(curr_y + k + 4), in_0_1);
        _mm256_storeu_si256((ireg*)(curr_y + k + 8), in_0_2);
        _mm256_storeu_si256((ireg*)(curr_y + k + 12), in_0_3);

        _mm256_storeu_si256((ireg*)(curr_y + k + m), in_1_0);
        _mm256_storeu_si256((ireg*)(curr_y + k + m + 4), in_1_1);
        _mm256_storeu_si256((ireg*)(curr_y + k + m + 8), in_1_2);
        _mm256_storeu_si256((ireg*)(curr_y + k + m + 12), in_1_3);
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
