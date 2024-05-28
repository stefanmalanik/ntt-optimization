#include "bases.h"
#include "fft_helper/helper.h"

#include <iostream>

BaseSimpleG::BaseSimpleG(): 
    g(new ll[n])
{
    roots_array(w, q, g, n);
}

BaseSimpleG::~BaseSimpleG()
{
    delete[] g;
}

BaseSimpleY::BaseSimpleY():
    y(new ll[n])
{
}

BaseSimpleY::~BaseSimpleY()
{
    delete[] y;
}

std::vector<ll> BaseSimpleY::get_output()
{
    return std::vector<ll>(y, y + n);
}

BaseStatics::BaseStatics()
{
    R = (1UL << word_size);
    mu = inverse((1UL << word_size) - q, 1UL << word_size);
    r2 = (1UL << word_size) % q;
    r2 = (r2 * r2) % q;
}
