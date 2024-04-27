#include <vector>
#include <iostream>
#include <cassert>
#include <filesystem>
#include <fstream>
#include <stdlib.h>
#include <chrono>
#include <cstring>
#include <set>
#include <random>
#include <algorithm>

#include "../benchmarks/optimized-number-theoretic-transform-implementations/include/ntt_radix4.h"
#include "../benchmarks/optimized-number-theoretic-transform-implementations/tests/test_cases.h" 

typedef uint64_t ull;

// https://stackoverflow.com/questions/8496182/calculating-powa-b-mod-n
ull modpow(ull base, ull exp, ull modulus) {
  base %= modulus;
  ull result = 1;
  while (exp > 0) {
    if (exp & 1) result = (result * base) % modulus;
    base = (base * base) % modulus;
    exp >>= 1;
  }
  return result;
}

// https://rosettacode.org/wiki/Modular_inverse#C
long mul_inv(long a, long b)
{
    long t, nt, r, nr, q, tmp;
    if (b < 0) b = -b;
    if (a < 0) a = b - (-a % b);
    t = 0;  nt = 1;  r = b;  nr = a % b;
    while (nr != 0) {
        q = r/nr;
        tmp = nt;  nt = t - q*nt;  t = tmp;
        tmp = nr;  nr = r - q*nr;  r = tmp;
    }
    if (r > 1) return -1;  /* No inverse */
    if (t < 0) t += b;
    return t;
}

bool is_prime(const ull N){
    std::set small_primes = std::set({2,3,5,7,11,13,17,19});
    if(small_primes.find(N) != small_primes.end()) return true;
    std::vector<ull> div_candidates;
    for(ull i = 2; i < ull(sqrt(N))+1; i++) div_candidates.push_back(i);
    std::random_shuffle(div_candidates.begin(), div_candidates.end());
    for(auto div: div_candidates){
        if(N % div == 0) return false;
    }
    return true;
}

std::vector<ull> unique_prime_factors(ull N){
    std::vector<ull> factors;
    ull i = 2, end = sqrt(N);
    while(i <= end){
        if(N % i == 0){
            N /= i;
            factors.push_back(i);
            while(N % i == 0) N /= i;
            end = sqrt(N);
        }
        i++;
    }
    if(N > 1) factors.push_back(N);
    return factors;
}

ull find_prime(const ull l){
    ull n = 1 << l;
    std::vector<ull> k_candidates;
    for(ull i = 1; i < 1 << (l / 2 + 1); i++) k_candidates.push_back(i);
    std::random_shuffle(k_candidates.begin(), k_candidates.end());
    for(auto k : k_candidates){
        if(is_prime(k * n + 1)) return (k*n + 1);
    }
    return 0;
}

ull find_generator(const ull N, const ull l){
    ull n = 1 << l, k = (N-1)/n;
    std::vector<ull> factors = unique_prime_factors(N-1);
    std::vector<ull> candidates;
    for(ull i = 2; i < N - 1; i++) candidates.push_back(i);
    std::random_shuffle(candidates.begin(), candidates.end());
    for(auto g : candidates){
        std::vector<ull> residues;
        for(auto p : factors) residues.push_back(modpow(g, (N-1)/p, N));
        if(modpow(g, N-1, N) == 1 && std::all_of(residues.begin(), residues.end(), [](ull i){ return i != 1; }))
            return g;
    }
    return 0;
}

bool is_generator(ull g, ull N){
    std::vector<ull> factors = unique_prime_factors(N-1);
    std::vector<ull> residues;
    for(auto p : factors) residues.push_back(modpow(g, (N-1)/p, N));
    return std::all_of(residues.begin(), residues.end(), [](ull i){ return i != 1; });
}

bool is_prim_root(ull w, ull n, ull N){
    std::vector<ull> factors = unique_prime_factors(n);
    std::vector<ull> residues;
    for(auto p : factors) residues.push_back(modpow(w, n/p, N));
    return (modpow(w, n, N) == 1 && std::all_of(residues.begin(), residues.end(), [](ull i){ return i != 1; }));
}

std::string get_tc_folder(ull log2n){
    std::string folder; 
    if(log2n <=7) folder = "tiny"; // what happens here?
    else if(log2n <= 14) folder = "small"; // L1d cache: 128 KiB = 2^14 64-bit integers
    else if(log2n <= 17) folder = "medium"; // L2 cache = 1 MiB = 2^17 64-bit integers
    else if(log2n <= 20) folder = "large"; // L3 cache = 8 MiB = 2^20 64-bit integers
    else folder = "huge"; 
    return "testcases/" + folder + "/" + std::to_string(log2n);
}


int main(int argc, char** argv){
    if(argc != 4){
        std::cerr << "expects three arguments: min(log2(input size)) max(log2(input size)), no. of testcases per input size\n";
    }
    ull min_i = atoi(argv[1]), max_i = atoi(argv[2]), t = atoi(argv[3]);
    for(int i = min_i; i <= max_i; i++){
        ull n = 1 << i;

        std::string tc_dir = get_tc_folder(i);
        if(!std::filesystem::exists(tc_dir)){
            std::filesystem::create_directories(tc_dir);
        }
        std::ofstream param_file(tc_dir + "/params.txt");

        for(int tc = 0; tc < t; tc++){
            ull N = find_prime(i), g = find_generator(N, i);
            assert(is_generator(g, N));
            ull k = (N-1)/n, w = modpow(g, k, N);
            ull w_inv = mul_inv(w, N), n_inv = mul_inv(n, N);
            assert(is_prim_root(w, n, N));

            test_case_t t; t.m = i; t.n = n; t.q = N; t.w = w; t.w_inv = w_inv; t.n_inv.op = n_inv;
            _init_test(&t);

            ull input[n], ntt_output[n], intt_output[n];
            for(int i = 0; i < n; i++){
                input[i] = rand() % N;
            }
            memcpy(ntt_output, input, sizeof(input));

            auto start = std::chrono::system_clock::now();
            fwd_ntt_radix4_lazy(ntt_output, n, N, t.w_powers_r4.ptr, t.w_powers_con_r4.ptr);
            auto end = std::chrono::system_clock::now();
            std::cout << i << " = " << std::chrono::duration_cast<std::chrono::microseconds>(end - start).count() << "us\n"; 

            memcpy(intt_output, ntt_output, sizeof(ntt_output));
            inv_ntt_radix4(intt_output, n, N, t.n_inv, t.w_inv_powers_r4.ptr, t.w_inv_powers_con_r4.ptr);

            std::vector<ull> diffs;
            for(int i = 0; i < n; i++) diffs.push_back(input[i] - intt_output[i]);
            if(std::all_of(diffs.begin(), diffs.end(), [](ull i){return i == 0;})){
                std::cout << i << " " << tc << ": Success! writing testcase...\n";
                param_file << std::to_string(N) << ","
                        << std::to_string(w) << ","
                        << std::to_string(w_inv) << ","
                        << std::to_string(n_inv) << "\n";

                std::string filename = tc_dir + "/" 
                        + std::to_string(N) + "_"
                        + std::to_string(w) + "_"
                        + std::to_string(w_inv) + "_"
                        + std::to_string(n_inv);

                std::ofstream in_file(filename + ".in"), out_file(filename + ".out");
                for(int i = 0; i < n-1; i++){
                    in_file << input[i] << ",";
                    out_file << ntt_output[i] << ",";
                }
                in_file << input[n-1];
                out_file << ntt_output[n-1];
            }
        }

    }
}