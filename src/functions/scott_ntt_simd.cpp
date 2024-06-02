#include "scott_ntt_simd.h"
#include "fft_helper/helper.h"

#include <cmath>
#include <iostream>
#include <cassert>

using namespace std;

ScottNTT_SIMD::ScottNTT_SIMD(SIZ log2n, DAT q_p, DAT w_p): 
    BaseNTT(log2n, q_p, w_p)
{
    mu = inverse((1UL << word_size) - q_p, 1UL << word_size);
    r2 = (1UL << word_size) % q_p;
    r2 = (r2 * r2) % q_p;
    R = (1UL << word_size);

    // q_reg = _mm256_set1_epi64x(q_p);
    // q2_reg = _mm256_set1_epi64x(q2);
    // mu_reg = _mm256_set1_epi64x(mu);
    // r2_reg = _mm256_set1_epi64x(r2);
    // ones_reg = _mm256_set1_epi64x(1);

    q_reg = _mm256_set1_epi64x(q);
    q2_reg = _mm256_set1_epi64x(q * 2);
    mu_reg = _mm256_set1_epi64x(mu);
    r2_reg = _mm256_set1_epi64x(r2);
    
    for(SIZ i = 0; i < 2 * n; i++){
        g_enhanced[i] = reduce(g_enhanced[i] * r2);
    }
}

std::string ScottNTT_SIMD::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTT_SIMD::get_static_name()
{
    return "scott-ntt-simd";
}

ULL ScottNTT_SIMD::get_ops()
{
    return 16*n + get_ops_rec(n);
}

void ScottNTT_SIMD::print_status(){
    cout << "x:";
    for (SIZ i = 0; i < n; i++)
    {
        cout << x_in[i] << " ";
    }
    cout << endl;
    cout << "y:";
    for (SIZ i = 0; i < n; i++)
    {
        cout << y[i] << " ";
    }
    cout << endl;
}

ULL ScottNTT_SIMD::get_ops_rec(SIZ curr_n){
    ULL ops = 0;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (SIZ k = 0; k < curr_n / 2; k++)
    {
        ops += 16;
    }
    return ops;
}

void ScottNTT_SIMD::run()
{
    // Start recursion
    ireg r2_reg = ScottNTT_SIMD::r2_reg;
    ireg q_reg = ScottNTT_SIMD::q_reg;
    ireg mu_reg = ScottNTT_SIMD::mu_reg;
    constexpr SIZ unr = 4;

    auto loop_lambda1 = [&](ireg in){
        // x_in[i] = reduce(x_in[i] * r2);
        ireg temp1_reg = _mm256_mul_epu32(in, r2_reg);
        ireg out = reduce_simd(temp1_reg, mu_reg, q_reg);
        return out;
    };

    SIZ i = 0;
    for(; SIZ_SIGNED(i) < SIZ_SIGNED(n - 4 * unr + 1); i += 4 * unr){
        // Load stage
        ireg x_in_0 = _mm256_load_si256((ireg*)(x_in + i));
        ireg x_in_1 = _mm256_load_si256((ireg*)(x_in + i + 4));
        ireg x_in_2 = _mm256_load_si256((ireg*)(x_in + i + 8));
        ireg x_in_3 = _mm256_load_si256((ireg*)(x_in + i + 12));
        
        // Compute stage
        ireg x_out_0 = loop_lambda1(x_in_0);
        ireg x_out_1 = loop_lambda1(x_in_1);
        ireg x_out_2 = loop_lambda1(x_in_2);
        ireg x_out_3 = loop_lambda1(x_in_3);
        
        // Store stage
        _mm256_store_si256((ireg*)(x_in + i), x_out_0);
        _mm256_store_si256((ireg*)(x_in + i + 4), x_out_1);
        _mm256_store_si256((ireg*)(x_in + i + 8), x_out_2);
        _mm256_store_si256((ireg*)(x_in + i + 12), x_out_3);
    }
    for(; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec2(log2n, x_in, y);

    auto loop_lambda2 = [&](ireg in){
        // y[i]=reduce(y[i]);
        ireg temp1_reg = reduce_simd(in, mu_reg, q_reg);
        // y[i]-=q;
        ireg temp2_reg = _mm256_sub_epi64(temp1_reg, q_reg);  

		// y[i]+=(y[i]>>(word_size-1))&q;
        ireg temp3_reg = _mm256_srli_epi64(temp2_reg, word_size - 1);
        ireg temp4_reg = _mm256_and_si256(temp3_reg, q_reg);
        ireg out = _mm256_add_epi64(temp4_reg, temp2_reg);
        return out;
    };
    i = 0;
    for(; SIZ_SIGNED(i) < SIZ_SIGNED(n - 4 * unr + 1); i += 4 * unr){
        // Load stage
        ireg y_in_0 = _mm256_load_si256((ireg*)(y + i));
        ireg y_in_1 = _mm256_load_si256((ireg*)(y + i + 4));
        ireg y_in_2 = _mm256_load_si256((ireg*)(y + i + 8));
        ireg y_in_3 = _mm256_load_si256((ireg*)(y + i + 12));
        
        // Compute stage
        ireg y_out_0 = loop_lambda2(y_in_0);
        ireg y_out_1 = loop_lambda2(y_in_1);
        ireg y_out_2 = loop_lambda2(y_in_2);
        ireg y_out_3 = loop_lambda2(y_in_3);
        
        // Store stage
        _mm256_store_si256((ireg*)(y + i), y_out_0);
        _mm256_store_si256((ireg*)(y + i + 4), y_out_1);
        _mm256_store_si256((ireg*)(y + i + 8), y_out_2);
        _mm256_store_si256((ireg*)(y + i + 12), y_out_3);
    }
    for(; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}

FORCE_INLINE
DAT ScottNTT_SIMD::reduce(DAT x){
    ULL m = (mu * x) & (R-1);
    DAT res = (m * q + x) >> word_size;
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

void ScottNTT_SIMD::fft_rec2(SIZ curr_log2n, DAT*__restrict__ curr_x, DAT *__restrict__ curr_y)
{
    // if (curr_log2n == 0)
    // {
    //     curr_y[0] = curr_x[0];
    //     return;
    // }

    SIZ stride_log2n = log2n - curr_log2n;
    SIZ stride = 1 << stride_log2n;
    
    // Base case of n = 2 enough
    if (curr_log2n == 1)
    {
        DAT curr_y_0 = curr_x[0];
        DAT curr_y_1 = curr_x[stride];

        // g[0] used, which is always 1
        DAT curr_g = g_enhanced[0];

        DAT t, v;
        DAT x, u, t1, t2;
        t = curr_y_0;
        v = curr_y_1;
        
        x = v * curr_g;
        u = reduce(x);

        t1 = t + u;
        t2 = t + q * 2 - u;

        curr_y[0] = t1;
        curr_y[1] = t2;
        return;
    }

    SIZ m = 1 << (curr_log2n - 1);

    // Split on tasks
    fft_rec2(curr_log2n - 1, curr_x, curr_y);
    fft_rec2(curr_log2n - 1, curr_x + stride, curr_y + m);

    // ireg g_offset = _mm256_set_epi64x(stride * 3, stride * 2, stride, 0); 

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

    DAT* strided_g = getStridePointer(stride_log2n);

    SIZ k = 0;

    constexpr SIZ unr = 4;
    for (; SIZ_SIGNED(k) < SIZ_SIGNED(m - 4 * unr + 1); k += 4 * unr)
    {
        // Load stage
        ireg g_reg_0 = _mm256_load_si256((ireg*)(strided_g + k));
        ireg g_reg_1 = _mm256_load_si256((ireg*)(strided_g + k + 4));
        ireg g_reg_2 = _mm256_load_si256((ireg*)(strided_g + k + 8));
        ireg g_reg_3 = _mm256_load_si256((ireg*)(strided_g + k + 12));
        
        ireg in_0_0 = _mm256_load_si256((ireg*)(curr_y + k));
        ireg in_0_1 = _mm256_load_si256((ireg*)(curr_y + k + 4));
        ireg in_0_2 = _mm256_load_si256((ireg*)(curr_y + k + 8));
        ireg in_0_3 = _mm256_load_si256((ireg*)(curr_y + k + 12));

        ireg in_1_0 = _mm256_load_si256((ireg*)(curr_y + k + m));
        ireg in_1_1 = _mm256_load_si256((ireg*)(curr_y + k + m + 4));
        ireg in_1_2 = _mm256_load_si256((ireg*)(curr_y + k + m + 8));
        ireg in_1_3 = _mm256_load_si256((ireg*)(curr_y + k + m + 12));

        // Compute stage
        loop_lambda(g_reg_0, in_0_0, in_1_0);
        loop_lambda(g_reg_1, in_0_1, in_1_1);
        loop_lambda(g_reg_2, in_0_2, in_1_2);
        loop_lambda(g_reg_3, in_0_3, in_1_3);

        // Store stage
        _mm256_store_si256((ireg*)(curr_y + k), in_0_0);
        _mm256_store_si256((ireg*)(curr_y + k + 4), in_0_1);
        _mm256_store_si256((ireg*)(curr_y + k + 8), in_0_2);
        _mm256_store_si256((ireg*)(curr_y + k + 12), in_0_3);

        _mm256_store_si256((ireg*)(curr_y + k + m), in_1_0);
        _mm256_store_si256((ireg*)(curr_y + k + m + 4), in_1_1);
        _mm256_store_si256((ireg*)(curr_y + k + m + 8), in_1_2);
        _mm256_store_si256((ireg*)(curr_y + k + m + 12), in_1_3);
    }

    for (; k < m; k ++)
    {
        DAT curr_g, t, v;
        DAT x, u, t1, t2;

        curr_g = strided_g[k]; // curr_n root of unity
        t = curr_y[k];
        v = curr_y[k + m];
        
        x = v * curr_g;
        u = reduce(x);
        t1 = t + u;
        t2 = t + q * 2 - u;

        curr_y[k] = t1;
        curr_y[k + m] = t2;
    }
}
