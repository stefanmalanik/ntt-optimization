#include "evaluable_function.h"
#include "fft_helper/helper.h"

#include <iostream>

ULL EvaluableFunction::get_ops(){
    return 0;
}

BaseNTT::BaseNTT(SIZ log2n, DAT q, DAT w):
    n(1 << log2n),
    log2n(log2n),
    q(q),
    q2(2 * q),
    w(w),
    x_in(nullptr)
{}

void BaseNTT::set_input(std::vector<DAT> x_p){
    if(x_p.size() == (unsigned)n){
        for(SIZ i = 0; i < n; i++){
            x_in[i] = x_p[i];
        }
    }
    else{
        std::cerr << "Input size does not match n" << std::endl;
        exit(1);
    }
}

std::vector<DAT> BaseNTT::get_output(){
    return std::vector<DAT>(x_in, x_in + n);
}

std::string BaseNTT::get_static_name()
{
    std::cerr << "Uninitialized name" << std::endl;
    exit(1);
}
