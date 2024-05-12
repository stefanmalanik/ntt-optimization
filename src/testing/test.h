#pragma once

#include "functions/basic_ntt.h"

#include <vector>

// load tests, evaluate function on tests and given parameters, compare output
namespace testing{

template <class T>
bool test_function();

std::vector<ll> get_lls_on_separator(const char *s_p, char sep);

}