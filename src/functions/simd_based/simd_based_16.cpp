#include "simd_based_16.h"
#include "fft_helper/helper.h"

#include <cmath>
#include <iostream>
#include <cassert>

using namespace std;

SIMD_Based_16A::SIMD_Based_16A(SIZ log2n, DAT q_p, DAT w_p):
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
    base_16_strided_g = getStridePointer(log2n - 4);

    for(SIZ i = 0; i < 2 * n; i++){
        g_enhanced[i] = reduce(g_enhanced[i] * r2);
    }
}

std::string SIMD_Based_16A::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string SIMD_Based_16A::get_static_name()
{
    return "simd-based-16a";
}

ULL SIMD_Based_16A::get_ops()
{

    // return 16*n + get_ops_rec(log2n);
    return 23 * n + 6 * n * log2n;
}

void SIMD_Based_16A::print_status(){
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

ULL SIMD_Based_16A::get_ops_rec(SIZ curr_log2n)
{
    SIZ curr_n = 1 << curr_log2n;
    SIZ stride_log2n = log2n - curr_log2n;
    if (curr_log2n == 0)
    {
        return 0;
    }
    if(curr_log2n == 4){
        return 29 * 4 + 5 * 4 * 4; // ops (add, sub, mul) + reduce
    }

    ULL op_count = 0;
    SIZ m = 1 << (curr_log2n - 1);

    // Split on tasks
    op_count += 2 * get_ops_rec(curr_log2n - 1);

    auto loop_lambda = [&](){
        return 4 * 4 + 5 * 4;
    };

    DAT* strided_g = getStridePointer(stride_log2n);

    SIZ k = 0;

    constexpr SIZ unr = 4;
    for (; SIZ_SIGNED(k) < SIZ_SIGNED(m - 4 * unr + 1); k += 4 * unr)
    {
        // Compute stage
        op_count += 4 * loop_lambda();
    }

    for (; k < m; k ++)
    {
        op_count += 1;
        op_count += 5;
        op_count += 1;
        op_count += 3;
    }
    return op_count;
}


void SIMD_Based_16A::run()
{
    // Apply bit reverse permutation on input
    efficient_bit_reverse_permute(x_in, log2n);

    ireg r2_reg = SIMD_Based_16A::r2_reg;
    ireg q_reg = SIMD_Based_16A::q_reg;
    ireg mu_reg = SIMD_Based_16A::mu_reg;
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

// 5 ops
FORCE_INLINE
DAT SIMD_Based_16A::reduce(DAT x){
    ULL m = (mu * x) & R;
    DAT res = (m * q + x) >> word_size;
    return res;
}

// 4 * 4 ops
FORCE_INLINE
ireg SIMD_Based_16A::reduce_simd(ireg x_reg, ireg mu_reg, ireg q_reg){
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

void SIMD_Based_16A::fft_rec2(SIZ curr_log2n, DAT*__restrict__ curr_x, DAT *__restrict__ curr_y)
{
    // if (curr_log2n == 0)
    // {
    //     curr_y[0] = curr_x[0];
    //     return;
    // }

    SIZ stride_log2n = log2n - curr_log2n;
    // SIZ stride = 1 << stride_log2n;

    // Base case of n = 2 enough
    if (curr_log2n == 0)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    // if(curr_log2n == 3){
    //     fft_base_case8(curr_x, curr_y);
    //     return;
    // }
    if(curr_log2n == 4){
        fft_base_case16(curr_x, curr_y);
        return;
    }

    SIZ m = 1 << (curr_log2n - 1);

    // Split on tasks
    fft_rec2(curr_log2n - 1, curr_x, curr_y);
    fft_rec2(curr_log2n - 1, curr_x + m, curr_y + m);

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

FORCE_INLINE
void SIMD_Based_16A::fft_base_case16(DAT* curr_x, DAT* curr_y) {
    static ireg stride_offset = _mm256_set_epi64x(12, 8, 4, 0);

    // Stage 0: Load (at a stride)
    ireg x0_1i = _mm256_i64gather_epi64((LL*)curr_x, stride_offset, 8);
    ireg x1_1i = _mm256_i64gather_epi64((LL*)(curr_x + 1), stride_offset, 8);
    ireg x2_1i = _mm256_i64gather_epi64((LL*)(curr_x + 2), stride_offset, 8);
    ireg x3_1i = _mm256_i64gather_epi64((LL*)(curr_x + 3), stride_offset, 8);

    ireg g4a_reg = _mm256_load_si256((ireg*)(base_16_strided_g));
    ireg g4b_reg = _mm256_load_si256((ireg*)(base_16_strided_g + 4));
    ireg g2_reg = _mm256_load_si256((ireg*)(base_8_strided_g));
    ireg g1_reg = _mm256_permute4x64_epi64(g2_reg, _MM_SHUFFLE(2, 2, 2, 2));


    // Stage 1:
    ireg x0_1 = _mm256_add_epi64(x0_1i, x1_1i);
    ireg x1_1q = _mm256_sub_epi64(x0_1i, x1_1i);
    ireg x1_1 = _mm256_add_epi64(x1_1q, q2_reg);

    ireg x2_1 = _mm256_add_epi64(x2_1i, x3_1i);
    ireg x3_1q = _mm256_sub_epi64(x2_1i, x3_1i);
    ireg x3_1 = _mm256_add_epi64(x3_1q, q2_reg);

    ireg x0_1s = x0_1;
    ireg x1_1s = x1_1;
    ireg x2_1s = x2_1;
    ireg x3_1s = x3_1;

    // Stage 2:
    ireg x3_2r = _mm256_mul_epi32(x3_1s, g1_reg);
    ireg x3_2i = reduce_simd(x3_2r, mu_reg, q_reg);
    ireg x0_2i = x0_1s;
    ireg x1_2i = x1_1s;
    ireg x2_2i = x2_1s;

    ireg x0_2 = _mm256_add_epi64(x0_2i, x2_2i);
    ireg x2_2q = _mm256_sub_epi64(x0_2i, x2_2i);
    ireg x2_2 = _mm256_add_epi64(x2_2q, q2_reg);

    ireg x1_2 = _mm256_add_epi64(x1_2i, x3_2i);
    ireg x3_2q = _mm256_sub_epi64(x1_2i, x3_2i);
    ireg x3_2 = _mm256_add_epi64(x3_2q, q2_reg);

    ireg t1 = _mm256_unpacklo_epi64(x0_2, x1_2);
    ireg t2 = _mm256_unpacklo_epi64(x2_2, x3_2);
    ireg t3 = _mm256_unpackhi_epi64(x0_2, x1_2);
    ireg t4 = _mm256_unpackhi_epi64(x2_2, x3_2);

    ireg t5 = _mm256_blend_epi32(t1, t2, 0x0F);
    ireg t6 = _mm256_blend_epi32(t3, t4, 0x0F);

    ireg t7 = _mm256_permute4x64_epi64(t5, _MM_SHUFFLE(1, 0, 3, 2));
    ireg t8 = _mm256_permute4x64_epi64(t6, _MM_SHUFFLE(1, 0, 3, 2));

    ireg x0_2s = _mm256_blend_epi32(t1, t7, 0xF0);
    ireg x2_2s = _mm256_blend_epi32(t2, t7, 0x0F);
    ireg x1_2s = _mm256_blend_epi32(t3, t8, 0xF0);
    ireg x3_2s = _mm256_blend_epi32(t4, t8, 0x0F);

    // Stage 3:
    ireg x1_3r = _mm256_mul_epi32(x1_2s, g2_reg);
    ireg x1_3i = reduce_simd(x1_3r, mu_reg, q_reg);
    ireg x3_3r = _mm256_mul_epi32(x3_2s, g2_reg);
    ireg x3_3i = reduce_simd(x3_3r, mu_reg, q_reg);
    ireg x0_3i = x0_2s;
    ireg x2_3i = x2_2s;

    ireg x0_3 = _mm256_add_epi64(x0_3i, x1_3i);
    ireg x1_3q = _mm256_sub_epi64(x0_3i, x1_3i);
    ireg x1_3 = _mm256_add_epi64(x1_3q, q2_reg);

    ireg x2_3 = _mm256_add_epi64(x2_3i, x3_3i);
    ireg x3_3q = _mm256_sub_epi64(x2_3i, x3_3i);
    ireg x3_3 = _mm256_add_epi64(x3_3q, q2_reg);

    ireg x0_3s = x0_3;
    ireg x1_3s = x1_3;
    ireg x2_3s = x2_3;
    ireg x3_3s = x3_3;

    // Stage 4:
    ireg x2_4r = _mm256_mul_epi32(x2_3s, g4a_reg);
    ireg x2_4i = reduce_simd(x2_4r, mu_reg, q_reg);
    ireg x3_4r = _mm256_mul_epi32(x3_3s, g4b_reg);
    ireg x3_4i = reduce_simd(x3_4r, mu_reg, q_reg);
    ireg x0_4i = x0_3s;
    ireg x1_4i = x1_3s;

    ireg x0_4 = _mm256_add_epi64(x0_4i, x2_4i);
    ireg x2_4q = _mm256_sub_epi64(x0_4i, x2_4i);
    ireg x2_4 = _mm256_add_epi64(x2_4q, q2_reg);

    ireg x1_4 = _mm256_add_epi64(x1_4i, x3_4i);
    ireg x3_4q = _mm256_sub_epi64(x1_4i, x3_4i);
    ireg x3_4 = _mm256_add_epi64(x3_4q, q2_reg);

    // Stage 5: Store
    _mm256_store_si256((ireg*)(curr_y), x0_4);
    _mm256_store_si256((ireg*)(curr_y + 4), x1_4);
    _mm256_store_si256((ireg*)(curr_y + 8), x2_4);
    _mm256_store_si256((ireg*)(curr_y + 12), x3_4);
}

SIMD_Based_16B::SIMD_Based_16B(SIZ log2n, DAT q_p, DAT w_p):
    BaseNTT(log2n, q_p, w_p),
    SIMD_Based_16A(log2n, q_p, w_p)
{}

std::string SIMD_Based_16B::get_static_name()
{
    return "simd-based-16b";
}

std::string SIMD_Based_16B::get_name()
{
    return get_static_name() + "_" + to_string(n);
}

FORCE_INLINE
void SIMD_Based_16B::fft_base_case16(DAT* curr_x, DAT* curr_y) {
    static ireg stride_offset = _mm256_set_epi64x(12, 8, 4, 0);

    // Stage 0: Load (at a stride)
    ireg x0_1i = _mm256_i64gather_epi64((LL*)curr_x, stride_offset, 8);
    ireg x1_1i = _mm256_i64gather_epi64((LL*)(curr_x + 1), stride_offset, 8);
    ireg x2_1i = _mm256_i64gather_epi64((LL*)(curr_x + 2), stride_offset, 8);
    ireg x3_1i = _mm256_i64gather_epi64((LL*)(curr_x + 3), stride_offset, 8);

    ireg g4a_reg = _mm256_load_si256((ireg*)(base_16_strided_g));
    ireg g4b_reg = _mm256_load_si256((ireg*)(base_16_strided_g + 4));
    ireg g2_reg = _mm256_load_si256((ireg*)(base_8_strided_g));
    ireg g1_reg = _mm256_permute4x64_epi64(g2_reg, _MM_SHUFFLE(2, 2, 2, 2));


    // Stage 1:
    ireg x0_1 = _mm256_add_epi64(x0_1i, x1_1i);
    ireg x1_1q = _mm256_sub_epi64(x0_1i, x1_1i);
    ireg x1_1 = _mm256_add_epi64(x1_1q, q2_reg);

    ireg x2_1 = _mm256_add_epi64(x2_1i, x3_1i);
    ireg x3_1q = _mm256_sub_epi64(x2_1i, x3_1i);
    ireg x3_1 = _mm256_add_epi64(x3_1q, q2_reg);

    ireg x0_1s = x0_1;
    ireg x1_1s = x1_1;
    ireg x2_1s = x2_1;
    ireg x3_1s = x3_1;

    // Stage 2:
    ireg x3_2r = _mm256_mul_epi32(x3_1s, g1_reg);
    ireg x3_2i = reduce_simd(x3_2r, mu_reg, q_reg);
    ireg x0_2i = x0_1s;
    ireg x1_2i = x1_1s;
    ireg x2_2i = x2_1s;

    ireg x0_2 = _mm256_add_epi64(x0_2i, x2_2i);
    ireg x2_2q = _mm256_sub_epi64(x0_2i, x2_2i);
    ireg x2_2 = _mm256_add_epi64(x2_2q, q2_reg);

    ireg x1_2 = _mm256_add_epi64(x1_2i, x3_2i);
    ireg x3_2q = _mm256_sub_epi64(x1_2i, x3_2i);
    ireg x3_2 = _mm256_add_epi64(x3_2q, q2_reg);

    ireg t1 = _mm256_unpacklo_epi64(x0_2, x1_2);
    ireg t2 = _mm256_unpacklo_epi64(x2_2, x3_2);
    ireg t3 = _mm256_unpackhi_epi64(x0_2, x1_2);
    ireg t4 = _mm256_unpackhi_epi64(x2_2, x3_2);

    ireg x0_2s = _mm256_permute2x128_si256(t1, t2, 0x20);
    ireg x2_2s = _mm256_permute2x128_si256(t1, t2, 0x31);
    ireg x1_2s = _mm256_permute2x128_si256(t3, t4, 0x20);
    ireg x3_2s = _mm256_permute2x128_si256(t3, t4, 0x31);

    // Stage 3:
    ireg x1_3r = _mm256_mul_epi32(x1_2s, g2_reg);
    ireg x1_3i = reduce_simd(x1_3r, mu_reg, q_reg);
    ireg x3_3r = _mm256_mul_epi32(x3_2s, g2_reg);
    ireg x3_3i = reduce_simd(x3_3r, mu_reg, q_reg);
    ireg x0_3i = x0_2s;
    ireg x2_3i = x2_2s;

    ireg x0_3 = _mm256_add_epi64(x0_3i, x1_3i);
    ireg x1_3q = _mm256_sub_epi64(x0_3i, x1_3i);
    ireg x1_3 = _mm256_add_epi64(x1_3q, q2_reg);

    ireg x2_3 = _mm256_add_epi64(x2_3i, x3_3i);
    ireg x3_3q = _mm256_sub_epi64(x2_3i, x3_3i);
    ireg x3_3 = _mm256_add_epi64(x3_3q, q2_reg);

    ireg x0_3s = x0_3;
    ireg x1_3s = x1_3;
    ireg x2_3s = x2_3;
    ireg x3_3s = x3_3;

    // Stage 4:
    ireg x2_4r = _mm256_mul_epi32(x2_3s, g4a_reg);
    ireg x2_4i = reduce_simd(x2_4r, mu_reg, q_reg);
    ireg x3_4r = _mm256_mul_epi32(x3_3s, g4b_reg);
    ireg x3_4i = reduce_simd(x3_4r, mu_reg, q_reg);
    ireg x0_4i = x0_3s;
    ireg x1_4i = x1_3s;

    ireg x0_4 = _mm256_add_epi64(x0_4i, x2_4i);
    ireg x2_4q = _mm256_sub_epi64(x0_4i, x2_4i);
    ireg x2_4 = _mm256_add_epi64(x2_4q, q2_reg);

    ireg x1_4 = _mm256_add_epi64(x1_4i, x3_4i);
    ireg x3_4q = _mm256_sub_epi64(x1_4i, x3_4i);
    ireg x3_4 = _mm256_add_epi64(x3_4q, q2_reg);

    // Stage 5: Store
    _mm256_store_si256((ireg*)(curr_y), x0_4);
    _mm256_store_si256((ireg*)(curr_y + 4), x1_4);
    _mm256_store_si256((ireg*)(curr_y + 8), x2_4);
    _mm256_store_si256((ireg*)(curr_y + 12), x3_4);
}
