#include "bases.h"
#include "fft_helper/helper.h"

#include <iostream>

BaseSimpleG::BaseSimpleG()
{
    g = new (std::align_val_t(ALIGNMENT)) DAT[n];
    roots_array(w, q, g, n);
}

BaseSimpleG::~BaseSimpleG()
{
    operator delete[] (g, std::align_val_t(ALIGNMENT));
}

BaseEnhancedG::BaseEnhancedG()
{
    g_enhanced = new (std::align_val_t(ALIGNMENT)) DAT[2 * n];
    roots_array(w, q, g_enhanced, n);

    SIZ curr_id = n, stride = 2;
    while(stride < n){
        // TODO add assert
        for(SIZ i = 0; i < n; i += stride){
            g_enhanced[curr_id] = g_enhanced[i];
            curr_id++;
        }
        stride *= 2;
    }
}

BaseEnhancedG::~BaseEnhancedG()
{
    operator delete[] (g_enhanced, std::align_val_t(ALIGNMENT));
}

BaseSimpleY::BaseSimpleY():
    y(nullptr)
{}

BaseSimpleY::~BaseSimpleY()
{}

std::vector<DAT> BaseSimpleY::get_output()
{
    return std::vector<DAT>(y, y + n);
}

BaseStatics::BaseStatics()
{
    R = (1UL << word_size);
    mu = inverse((1UL << word_size) - q, 1UL << word_size);
    r2 = (1UL << word_size) % q;
    r2 = (r2 * r2) % q;
}
