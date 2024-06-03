#include "simd_based.h"
#include "fft_helper/helper.h"

#include <cmath>
#include <iostream>
#include <cassert>

#define PRINT_REG(reg) (cout << _mm256_extract_epi64(reg, 0) << " " << _mm256_extract_epi64(reg, 1) << " " << _mm256_extract_epi64(reg, 2) << " " << _mm256_extract_epi64(reg, 3) << endl);

using namespace std;

SIMD_Based::SIMD_Based(SIZ log2n, DAT q_p, DAT w_p): 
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

    SIZ base_8_stride = n >> 3;
    base_8_stride_offset = _mm256_set_epi64x(3 * base_8_stride, 1 * base_8_stride, 2 * base_8_stride, 0);
    base_8_stride4 = base_8_stride << 2;
    base_8_strided_g = getStridePointer(log2n - 3);

    
    for(SIZ i = 0; i < 2 * n; i++){
        g_enhanced[i] = reduce(g_enhanced[i] * r2);
    }
}

std::string SIMD_Based::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string SIMD_Based::get_static_name()
{
    return "simd-based";
}

ULL SIMD_Based::get_ops()
{
    return 16*n + get_ops_rec(n);
}

void SIMD_Based::print_status(){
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

ULL SIMD_Based::get_ops_rec(SIZ curr_n){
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

void SIMD_Based::run()
{
    ireg r2_reg = SIMD_Based::r2_reg;
    ireg q_reg = SIMD_Based::q_reg;
    ireg mu_reg = SIMD_Based::mu_reg;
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
DAT SIMD_Based::reduce(DAT x){
    ULL m = (mu * x) & R;
    DAT res = (m * q + x) >> word_size;
    return res;
}

FORCE_INLINE
ireg SIMD_Based::reduce_simd(ireg x_reg, ireg mu_reg, ireg q_reg){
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

void SIMD_Based::fft_rec2(SIZ curr_log2n, DAT*__restrict__ curr_x, DAT *__restrict__ curr_y)
{
    // if (curr_log2n == 0)
    // {
    //     curr_y[0] = curr_x[0];
    //     return;
    // }

    SIZ stride_log2n = log2n - curr_log2n;
    SIZ stride = 1 << stride_log2n;
    
    // Base case of n = 2 enough
    if (curr_log2n == 0)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    if(curr_log2n == 3){
        fft_base_case8(curr_x, curr_y);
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
        x_reg = _mm256_mul_epi32(v_reg, curr_g_reg);
        // u = reduce(x);
        u_reg = reduce_simd(x_reg, mu_reg, q_reg);
        // t1 = t + u;
        t1_reg = _mm256_add_epi64(t_reg, u_reg);
        // t2 = t + q2 - u;
        t2_reg = _mm256_add_epi64(t_reg, q2_reg);
        t3_reg = _mm256_sub_epi64(t2_reg, u_reg);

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

    // if(curr_y - y == 8 * 616 && curr_log2n == 5){
    //     cout << curr_y[4] << endl;
    // }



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

    // cout << "D\n";
    // for(SIZ i = 0; i < (1 << curr_log2n); i++){
    //     cout << curr_y[i] << " ";
    // }
    // cout << endl;
    // cout << (1 << curr_log2n) << " ";
    // cout << (curr_y - y) / sizeof(DAT) << endl;
}

FORCE_INLINE
void SIMD_Based::fft_base_case8(DAT* curr_x, DAT* curr_y) {

    // Stage 1: Load (at a stride)
    ireg x_11 = _mm256_i64gather_epi64((LL*)curr_x, base_8_stride_offset, 8);
    ireg x_12 = _mm256_i64gather_epi64((LL*)(curr_x + base_8_stride4), base_8_stride_offset, 8);

    ireg g1_reg = _mm256_load_si256((ireg*)(base_8_strided_g));
    // ireg g2_reg = _mm256_permute4x64_epi64(g1_reg, _MM_SHUFFLE(2, 0, 2, 0));
    ireg g2_reg = _mm256_permute4x64_epi64(g1_reg, _MM_SHUFFLE(2, 0, 2, 0));


    // Stage 2:
    ireg x_2p = _mm256_add_epi64(x_11, x_12);
    ireg x_2m_tmp = _mm256_sub_epi64(x_11, x_12);
    ireg x_2m = _mm256_add_epi64(x_2m_tmp, q2_reg);

    ireg x_2lo = _mm256_unpacklo_epi64(x_2p, x_2m);
    ireg x_2hi = _mm256_unpackhi_epi64(x_2p, x_2m);
    // ireg x_2lo = _mm256_permute2x128_si256(x_2m, x_2p, 0x20);
    // ireg x_2hi = _mm256_permute2x128_si256(x_2m, x_2p, 0x31);

    ireg x_21 = x_2lo;
    ireg x_22_tmp = _mm256_mul_epi32(x_2hi, g2_reg);
    ireg x_22 = reduce_simd(x_22_tmp, mu_reg, q_reg);


    // Stage 3:
    ireg x_3p = _mm256_add_epi64(x_21, x_22);
    ireg x_3m_tmp = _mm256_sub_epi64(x_21, x_22);
    ireg x_3m = _mm256_add_epi64(x_3m_tmp, q2_reg);

    ireg x_3lo = _mm256_permute2x128_si256(x_3p, x_3m, 0x20);
    ireg x_3hi = _mm256_permute2x128_si256(x_3p, x_3m, 0x31);
    // ireg x_3lo = _mm256_unpacklo_epi64(x_3p, x_3m);
    // ireg x_3hi = _mm256_unpackhi_epi64(x_3p, x_3m);

    ireg x_31 = x_3lo;
    ireg x_32_tmp = _mm256_mul_epu32(x_3hi, g1_reg);
    ireg x_32 = reduce_simd(x_32_tmp, mu_reg, q_reg);


    // Stage 4:
    ireg x_4p = _mm256_add_epi64(x_31, x_32);
    ireg x_4m_tmp = _mm256_sub_epi64(x_31, x_32);
    ireg x_4m = _mm256_add_epi64(x_4m_tmp, q2_reg);


    // Stage 4: Store
    _mm256_store_si256((ireg*)(curr_y), x_4p);
    _mm256_store_si256((ireg*)(curr_y + 4), x_4m);
}