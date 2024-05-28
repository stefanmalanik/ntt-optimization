#include "bases.h"
#include "fft_helper/helper.h"

#include <iostream>

BaseWithSimpleG::BaseWithSimpleG(int log2n, ll q, ll w): 
    BaseNTT(log2n, q, w),
    g(new ll[n])
{
    roots_array(w, q, g, n);
}

BaseWithSimpleG::~BaseWithSimpleG()
{
    delete[] g;
}

BaseWithSimpleGY::BaseWithSimpleGY(int log2n, ll q, ll w):
    BaseWithSimpleG(log2n, q, w),
    y(new ll[n])
{
}

BaseWithSimpleGY::~BaseWithSimpleGY()
{
    delete[] y;
}

std::vector<ll> BaseWithSimpleGY::get_output()
{
    return std::vector<ll>(y, y + n);
}
