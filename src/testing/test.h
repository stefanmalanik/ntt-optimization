#pragma once

#include <vector>

#include "functions/basic_ntt.h"
#include "benchmarking/datagen.h"

// load tests, evaluate function on tests and given parameters, compare output
namespace testing{

bool test_function(NTTFactoryBase &factory, Injector& inj);

std::vector<ll> get_lls_on_separator(const char *s_p, char sep);
bool run_test(std::vector<ll> &inputs, std::vector<ll> &outputs, ll q, ll w, int log2n, NTTFactoryBase &factory, Injector& inj);

}