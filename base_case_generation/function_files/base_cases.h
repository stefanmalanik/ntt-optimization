
#pragma once

#include "evaluable_function/bases.h"
#include "fft_helper/helper.h"

#include <vector>

typedef unsigned __int128 __uint128_t;


#define use_base_case(num) \
    bool use_base_case##num();

#define fft_base_case(num) \
    void fft_base_case##num(DAT* curr_x, DAT* curr_y, SIZ stride);

#define fft_scaled(num) \
    void fft_scaled##num(DAT* curr_y, SIZ stride, SIZ idx);


// Version optimized with strength reduction, common subexpression elimination
class Base_cases : public BaseSimpleY, public BaseSimpleG, public BaseStatics
{
public:

    Base_cases(SIZ log2n, DAT q_p, DAT w_p);
    ~Base_cases();
    static std::string get_static_name();
    
    std::string get_name() override;
    ULL get_ops() override;
    void run() override;

    ULL get_ops_rec(DAT curr_n);
    void print_status();
protected:
    DAT reduce(DAT x);
    std::string get_name_base_cases();
    std::string get_name_radix();
    SIZ get_log_radix();
    use_base_case(2);
    use_base_case(4);
    use_base_case(8);
    use_base_case(16);
    use_base_case(32);
    use_base_case(64);
    use_base_case(128);
    use_base_case(256);
    void fft_rec(SIZ curr_n, SIZ log2_curr_n, SIZ q2, DAT* curr_x, DAT* curr_y, SIZ stride);
    fft_base_case(2);
    fft_base_case(4);
    fft_base_case(8);
    fft_base_case(16);
    fft_base_case(32);
    fft_base_case(64);
    fft_base_case(128);
    fft_base_case(256);
    fft_scaled(2);
    fft_scaled(4);
    fft_scaled(8);
    fft_scaled(16);
    fft_scaled(32);
    fft_scaled(64);
};
