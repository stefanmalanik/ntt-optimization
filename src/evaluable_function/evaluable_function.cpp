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
    q2(2*q),
    w(w)
{
    x_in = new (std::align_val_t(ALIGNMENT)) ll[n];
    reinitialize();
}

BaseNTT::~BaseNTT()
{
    operator delete[] (x_in, std::align_val_t(ALIGNMENT)) ;
}

void BaseNTT::set_input(std::vector<ll> x_p){
    if(x_p.size() == (unsigned)n){
        for(int i = 0; i < n; i++){
            x_in[i] = x_p[i];
        }
    }
    else{
        std::cerr << "Input size does not match n" << std::endl;
        exit(1);
    }
}

std::vector<ll> BaseNTT::get_output(){
    return std::vector<ll>(x_in, x_in + n);
}

void BaseNTT::reinitialize(){
    for(int i = 0; i < n; i++){
        x_in[i] = rand() % q;
    }
}

std::string BaseNTT::get_static_name()
{
    std::cerr << "Uninitialized name" << std::endl;
    exit(1);
}
