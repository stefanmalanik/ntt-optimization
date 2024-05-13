#include "evaluable_function.h"
#include "fft_helper/helper.h"

#include <iostream>

void EvaluableFunction::reinitialize(){}

ull EvaluableFunction::get_ops(){
    return 0;
}

BaseNTT::BaseNTT(int log2n, ll q, ll w):
    n(1 << log2n),
    log2n(log2n),
    q(q),
    w(w),
    g(roots_array(w, q, log2n)),
    x(n)
{
    reinitialize();
}

void BaseNTT::set_input(std::vector<ll> x_p){
    x = x_p;
}

std::vector<ll> BaseNTT::get_output(){
    return x;
}

void BaseNTT::reinitialize(){
    for(int i = 0; i < n; i++){
        x[i] = rand() % q;
    }
}

std::string BaseNTT::get_static_name()
{
    std::cerr << "Uninitialized name" << std::endl;
    exit(1);
}
