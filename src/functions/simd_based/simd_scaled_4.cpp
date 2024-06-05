#include "simd_scaled_4.h"
#include "fft_helper/helper.h"

#include <cmath>
#include <iostream>
#include <cassert>

using namespace std;

SIMD_Scaled_4::SIMD_Scaled_4(SIZ log2n, DAT q_p, DAT w_p): 
    BaseNTT(log2n, q_p, w_p)
{
    // q_reg = _mm256_set1_epi64x(q_p);
    // q2_reg = _mm256_set1_epi64x(q2);
    // mu_reg = _mm256_set1_epi64x(mu);
    // r2_reg = _mm256_set1_epi64x(r2);
    // ones_reg = _mm256_set1_epi64x(1);

    q_reg = _mm256_set1_epi64x(q);
    q2_reg = _mm256_set1_epi64x(q * 2);
    mu_reg = _mm256_set1_epi64x(mu);
    r2_reg = _mm256_set1_epi64x(r2);

    base_8_strided_g = getStridePointer(log2n - 3);
    base_4_strided_g = getStridePointer(log2n - 2);
    
    for(SIZ i = 0; i < 2 * n; i++){
        g_enhanced[i] = reduce(g_enhanced[i] * r2);
    }
}

std::string SIMD_Scaled_4::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string SIMD_Scaled_4::get_static_name()
{
    return "simd-scaled-4";
}

ULL SIMD_Scaled_4::get_ops()
{
    return 16*n + get_ops_rec(n);
}

void SIMD_Scaled_4::print_status(){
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

ULL SIMD_Scaled_4::get_ops_rec(SIZ curr_n){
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

void SIMD_Scaled_4::run()
{
    // Apply bit reverse permutation on input
    efficient_bit_reverse_permute(x_in, log2n);
    
    ireg r2_reg = SIMD_Scaled_4::r2_reg;
    ireg q_reg = SIMD_Scaled_4::q_reg;
    ireg mu_reg = SIMD_Scaled_4::mu_reg;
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

    fft_rec(log2n, x_in, y);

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
DAT SIMD_Scaled_4::reduce(DAT x){
    ULL m = (mu * x) & R;
    DAT res = (m * q + x) >> word_size;
    return res;
}

FORCE_INLINE
ireg SIMD_Scaled_4::reduce_simd(ireg x_reg, ireg mu_reg, ireg q_reg){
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

void SIMD_Scaled_4::fft_rec(SIZ curr_log2n, DAT*__restrict__ curr_x, DAT *__restrict__ curr_y)
{

    if (curr_log2n == 0)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    if (curr_log2n == 1)
    {
        DAT curr_y_0 = curr_x[0];
        DAT curr_y_1 = curr_x[1];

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

    SIZ m = 1 << (curr_log2n - 2);

    fft_rec(curr_log2n - 2, curr_x, curr_y);
    fft_rec(curr_log2n - 2, curr_x + m, curr_y + m);
    fft_rec(curr_log2n - 2, curr_x + 2 * m, curr_y + 2 * m);
    fft_rec(curr_log2n - 2, curr_x + 3 * m, curr_y + 3 * m);

    DAT* strided_g = getStridePointer(log2n - curr_log2n);

    if(curr_log2n >= 4){
        #pragma GCC unroll 2
        for (SIZ k = 0; k < m; k += 4)
        {
            // fft_scaled4(curr_y + k, m, strided_g, k);
            fft_scaled4(curr_y + k, m, strided_g, k);
        }
    }else{
        for (SIZ k = 0; k < m; k += 1)
        {
            fft_scaled4_non_simd(curr_y + k, m, strided_g, k);
        }
    
    }
}


FORCE_INLINE
void SIMD_Scaled_4::fft_scaled4(DAT* curr_y, SIZ stride, DAT* strided_g, SIZ g_offset)
{
    static ireg g1_stride = _mm256_set_epi64x(3, 2, 1, 0);
    static ireg g2_stride = _mm256_set_epi64x(6, 4, 2, 0);
    static ireg g3_stride = _mm256_set_epi64x(9, 6, 3, 0);

    ireg g1_0_reg = _mm256_i64gather_epi64((LL*)(strided_g + g_offset), g1_stride, 8);
    ireg g2_0_reg = _mm256_i64gather_epi64((LL*)(strided_g + g_offset * 2), g2_stride, 8);
    ireg g3_0_reg = _mm256_i64gather_epi64((LL*)(strided_g + g_offset * 3), g3_stride, 8);

    ireg x0i = _mm256_load_si256((ireg*)(curr_y));
    ireg x1i = _mm256_load_si256((ireg*)(curr_y + stride));
    ireg x2i = _mm256_load_si256((ireg*)(curr_y + 2 * stride));
    ireg x3i = _mm256_load_si256((ireg*)(curr_y + 3 * stride));

    ireg x0_1i = x0i;
    ireg x1_1r = _mm256_mul_epi32(x1i, g2_0_reg);
    ireg x1_1i = reduce_simd(x1_1r, mu_reg, q_reg);
    ireg x2_1r = _mm256_mul_epi32(x2i, g1_0_reg);
    ireg x2_1i = reduce_simd(x2_1r, mu_reg, q_reg);
    ireg x3_1r = _mm256_mul_epi32(x3i, g3_0_reg);
    ireg x3_1i = reduce_simd(x3_1r, mu_reg, q_reg);

    ireg g0_1_reg = _mm256_set1_epi64x(base_4_strided_g[1]);
    

    ireg x0_2 = _mm256_add_epi64(x0_1i, x1_1i);
    ireg x1_2q = _mm256_sub_epi64(x0_1i, x1_1i);
    ireg x1_2 = _mm256_add_epi64(x1_2q, q2_reg);
    ireg x2_2 = _mm256_add_epi64(x2_1i, x3_1i);
    ireg x3_2q = _mm256_sub_epi64(x2_1i, x3_1i);
    ireg x3_2 = _mm256_add_epi64(x3_2q, q2_reg);

    // Stage 3:

    ireg x0_3i = x0_2;
    ireg x1_3i = x1_2;
    ireg x2_3i = x2_2;
    ireg x3_3r = _mm256_mul_epi32(x3_2, g0_1_reg);
    ireg x3_3i = reduce_simd(x3_3r, mu_reg, q_reg);

    ireg x0_3 = _mm256_add_epi64(x0_3i, x2_3i);
    ireg x1_3 = _mm256_add_epi64(x1_3i, x3_3i);
    ireg x2_3q = _mm256_sub_epi64(x0_3i, x2_3i);
    ireg x2_3 = _mm256_add_epi64(x2_3q, q2_reg);
    ireg x3_3q = _mm256_sub_epi64(x1_3i, x3_3i);
    ireg x3_3 = _mm256_add_epi64(x3_3q, q2_reg);
    

    // Stage 4: Store

    _mm256_store_si256((ireg*)(curr_y), x0_3);
    _mm256_store_si256((ireg*)(curr_y + stride), x1_3);
    _mm256_store_si256((ireg*)(curr_y + 2 * stride), x2_3);
    _mm256_store_si256((ireg*)(curr_y + 3 * stride), x3_3);
}

FORCE_INLINE
void SIMD_Scaled_4::fft_scaled4_non_simd(DAT* curr_y, SIZ stride, DAT* g_strided, SIZ g_stride2) {
    // Stage 1: Reading
    DAT x0 = curr_y[0];
    DAT x1 = reduce(curr_y[1 * stride] * g_strided[g_stride2 * 2]);
    DAT x2 = reduce(curr_y[2 * stride] * g_strided[g_stride2 * 1]);
    DAT x3 = reduce(curr_y[3 * stride] * g_strided[g_stride2 * 3]);

    SIZ log_g_stride = log2n - 2;
    DAT* strided_g = getStridePointer(log_g_stride);
    DAT g1 = strided_g[1];

    // Stage 2:
    DAT x0_1 = x0 + x1;
    DAT x1_1 = x0 + q2 - x1;
    DAT x2_1 = x2 + x3;
    DAT x3_1 = x2 + q2 - x3;

    x3_1 = reduce(x3_1 * g1);

    //Stage3: assignement
    curr_y[0 * stride] = x0_1 + x2_1;
    curr_y[1 * stride] = x1_1 + x3_1;
    curr_y[2 * stride] = x0_1 - x2_1 + q2;
    curr_y[3 * stride] = x1_1 - x3_1 + q2;
}