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
