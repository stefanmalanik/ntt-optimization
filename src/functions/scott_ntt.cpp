#include "scott_ntt.h"
#include "fft_helper/helper.h"

#include <cmath>
#include <iostream>
#include <cassert>

using namespace std;

ScottNTT::ScottNTT(SIZ log2n, DAT q_p, DAT w_p): 
    BaseNTT(log2n, q_p, w_p)
{}

std::string ScottNTT::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTT::get_static_name()
{
    return "scott-ntt";
}

ULL ScottNTT::get_ops()
{
    return 16*n + get_ops_rec(n);
}

void ScottNTT::print_status(){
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

ULL ScottNTT::get_ops_rec(SIZ curr_n){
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

void ScottNTT::run()
{
    // Start recursion
    for(SIZ i = 0; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec2(n, x_in, y, 1);

    for(SIZ i = 0; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}

DAT ScottNTT::reduce(DAT x){
    ULL m = (mu * x) & R;
    DAT res = (m * q + x) >> word_size;
    return res;
}

void ScottNTT::fft_rec2(SIZ curr_n, DAT* curr_x, DAT* curr_y, SIZ stride)
{
    // print_status();
    if (curr_n <= 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    SIZ radix = 2;
    SIZ m = curr_n / radix;

    // Split on tasks
    fft_rec2(m, curr_x, curr_y, radix * stride);
    fft_rec2(m, curr_x + stride, curr_y + m, radix * stride);

    // Calculate DFT
    for (SIZ k = 0; k < m; k++)
    {
        DAT curr_g = reduce(g[k * (n / curr_n)] * r2); // curr_n root of unity
        // ll r = (((curr_g * curr_y[k + m] * mu) >> word_size + 1) * q) >> word_size;
        DAT t = curr_y[k];
        DAT u = reduce(curr_y[k + m] * curr_g);

        curr_y[k] = t + u;
        curr_y[k + m] = t + 2*q - u;
    }
}



ScottNTT_Prec::ScottNTT_Prec(SIZ log2n, DAT q_p, DAT w_p): 
    BaseNTT(log2n, q_p, w_p)
{
    for(SIZ i = 0; i < n; i++){
        g[i] = reduce(g[i] * r2);
    }
}

std::string ScottNTT_Prec::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTT_Prec::get_static_name()
{
    return "scott-ntt-prec";
}

ULL ScottNTT_Prec::get_ops()
{
    return 18*n + get_ops_rec(n);
}

void ScottNTT_Prec::print_status(){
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

ULL ScottNTT_Prec::get_ops_rec(SIZ curr_n){
    ULL ops = 5;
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

void ScottNTT_Prec::run()
{
    // Start recursion
    for(SIZ i = 0; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec2(n, x_in, y, 1);

    for(SIZ i = 0; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}

DAT ScottNTT_Prec::reduce(DAT x){
    ULL m = (mu * x) & R;
    DAT res = (m * q + x) >> word_size;
    return res;
}

void ScottNTT_Prec::fft_rec2(SIZ curr_n, DAT* curr_x, DAT* curr_y, SIZ stride)
{
    // print_status();
    if (curr_n <= 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    SIZ radix = 2;
    SIZ m = curr_n / radix;

    // Split on tasks
    fft_rec2(m, curr_x, curr_y, radix * stride);
    fft_rec2(m, curr_x + stride, curr_y + m, radix * stride);

    // Calculate DFT
    for (SIZ k = 0; k < m; k++)
    {
        DAT curr_g = g[k * (n / curr_n)]; // curr_n root of unity

        DAT t = curr_y[k];
        DAT u = reduce(curr_y[k + m] * curr_g);

        curr_y[k] = t + u;
        curr_y[k + m] = t + 2*q - u;
    }
}


ScottNTT_Prec_SR::ScottNTT_Prec_SR(SIZ log2n, DAT q_p, DAT w_p): 
    BaseNTT(log2n, q_p, w_p)
{
    word_mask = word_size - 1;
    q2 = 2 * q_p;
    R_mask = R-1;

    for(SIZ i = 0; i < n; i++){
        g[i] = reduce(g[i] * r2);
    }
}

std::string ScottNTT_Prec_SR::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTT_Prec_SR::get_static_name()
{
    return "scott-ntt-prec-sr";
}

ULL ScottNTT_Prec_SR::get_ops()
{
    return 18*n + get_ops_rec(n);
}

void ScottNTT_Prec_SR::print_status(){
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

ULL ScottNTT_Prec_SR::get_ops_rec(SIZ curr_n){
    ULL ops = 9;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (SIZ k = 0; k < curr_n / 2; k++)
    {
        ops += 14;
    }
    return ops;
}

void ScottNTT_Prec_SR::run()
{
    // Start recursion
    for(SIZ i = 0; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec2(n, log2n, x_in, y, 1);

    for(SIZ i = 0; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>word_mask)&q;
    }
}

DAT ScottNTT_Prec_SR::reduce(DAT x){
    ULL m = (mu * x) & R;
    DAT res = (m * q + x) >> word_size;
    return res;
}

void ScottNTT_Prec_SR::fft_rec2(SIZ curr_n, SIZ curr_log2n, DAT* curr_x, DAT* curr_y, SIZ stride)
{
    // print_status();
    if (curr_n <= 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    // SIZ radix = 2;
    SIZ m = curr_n >> 1;

    // Split on tasks
    fft_rec2(m, curr_log2n - 1, curr_x, curr_y, stride << 1);
    fft_rec2(m, curr_log2n - 1, curr_x + stride, curr_y + m, stride << 1);

    SIZ g_stride = 1 << (log2n - curr_log2n);

    // Calculate DFT
    for (SIZ k = 0, g_idx = 0; k < m; k++, g_idx += g_stride)
    {
        DAT curr_g, t, v;
        DAT x, u, t1, t2;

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


ScottNTT_RedOpt::ScottNTT_RedOpt(SIZ log2n, DAT q_p, DAT w_p): 
    BaseNTT(log2n, q_p, w_p)
{
    mu_g = new (std::align_val_t(ALIGNMENT)) DAT[n];
    word_mask = word_size - 1;
    q2 = 2 * q_p;
    R_mask = R-1;

    for(SIZ i = 0; i < n; i++){
        g[i] = mu_reduce(g[i] * r2);
        mu_g[i] = mu * g[i];
    }
}

ScottNTT_RedOpt::~ScottNTT_RedOpt()
{
    operator delete[] (mu_g, std::align_val_t(ALIGNMENT));
}

std::string ScottNTT_RedOpt::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTT_RedOpt::get_static_name()
{
    return "scott-ntt-redopt";
}

ULL ScottNTT_RedOpt::get_ops()
{
    return 20*n + get_ops_rec(n);
}

void ScottNTT_RedOpt::print_status(){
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

ULL ScottNTT_RedOpt::get_ops_rec(SIZ curr_n){
    ULL ops = 9;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (SIZ k = 0; k < curr_n / 2; k++)
    {
        ops += 13;
    }
    return ops;
}

void ScottNTT_RedOpt::run()
{
    // Start recursion
    for(SIZ i = 0; i < n; i++){
        x_in[i] = mu_reduce(x_in[i] * r2);
    }

    fft_rec2(n, log2n, x_in, y, 1);

    for(SIZ i = 0; i < n; i++){
        y[i]=mu_reduce(y[i]);
		y[i]-=q;
		y[i]+=(y[i]>>word_mask)&q;
    }
}

DAT ScottNTT_RedOpt::mu_reduce(DAT x){
    ULL m = (mu * x) & R;
    DAT res = (m * q + x) >> word_size;
    return res;
}

DAT ScottNTT_RedOpt::reduce(DAT x, DAT y){
    ULL m = y & R;
    DAT res = (m * q + x) >> word_size;
    return res;
}

void ScottNTT_RedOpt::fft_rec2(SIZ curr_n, SIZ curr_log2n, DAT* curr_x, DAT* curr_y, SIZ stride)
{
    // print_status();
    if (curr_n <= 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    // SIZ radix = 2;
    SIZ m = curr_n >> 1;

    // Split on tasks
    fft_rec2(m, curr_log2n - 1, curr_x, curr_y, stride << 1);
    fft_rec2(m, curr_log2n - 1, curr_x + stride, curr_y + m, stride << 1);

    SIZ g_stride = 1 << (log2n - curr_log2n);

    // Calculate DFT
    for (SIZ k = 0, g_idx = 0; k < m; k++, g_idx += g_stride)
    {
        DAT curr_g, t, v, curr_mu_g;
        DAT x, u, t1, t2, h;

        curr_g = g[g_idx]; // curr_n root of unity
        curr_mu_g = mu_g[g_idx];
        t = curr_y[k];
        v = curr_y[k + m];
        
        x = v * curr_g;
        h = v * curr_mu_g;
        u = reduce(x, h);
        t1 = t + u;
        t2 = t + q2 - u;

        curr_y[k] = t1;
        curr_y[k + m] = t2;
    }
}
