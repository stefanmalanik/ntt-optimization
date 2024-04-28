#include <set>
#include <random>
#include <algorithm>
#include <vector>
#include <iostream>
#include <cassert>
#include <filesystem>
#include <fstream>
#include <stdlib.h>
#include <chrono>
#include <cstring>

typedef unsigned long long ull;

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
    for(ull i = 1; i < std::min(400, 1 << (l/2 + 1)); i++) k_candidates.push_back(i);
    std::random_shuffle(k_candidates.begin(), k_candidates.end());
    for(auto k : k_candidates){
        if(is_prime(k * n + 1)) return (k*n + 1);
    }
    std::cerr << "No prime found!\n";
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

void run_tests(){
    assert(is_prime(2));
    assert(is_prime(4253024257));
    assert(is_generator(316, 673));
    assert(is_prim_root(64, 8, 673));
    assert(is_prim_root(326, 8, 673));
    
    std::vector<ull> factors = unique_prime_factors(1001);
    assert(factors[0] == 7);
    assert(factors[1] == 11);
    assert(factors[2] == 13);
}

ull reverse(ull x, ull bits){
    ull y = 0;
    for(int i = 0; i < bits; i++){
        y = (y << 1) | (x & 1);
        x >>= 1;
    }
    return y;
}

void transform(ull* input, ull n, ull root, ull mod){
    ull levels = ceil(log2(n));
    for(int i = 0; i < n; i++){
        ull j = reverse(i, levels);
        if(j > i) std::swap(input[i], input[j]);
    }
    
    std::vector<ull> powtable;
    ull temp = 1;
    for(int i = 0; i < ull(n / 2); i++){
        powtable.push_back(temp);
        temp = temp * root % mod;
    }

    ull size = 2;
    while(size <= n){
        ull halfsize = ull(size / 2), tablestep = ull(n / size);
        for(int i = 0; i < n; i+= size){
            ull k = 0;
            #pragma GCC unroll 4
            for(int j = i; j < i + halfsize; j++){
                ull l = j + halfsize;
                long left = input[j];
                long right = (input[l] * powtable[k]) % mod;
                input[j] = (left + right) % mod;
                input[l] = (left - right + mod) % mod;
                k += tablestep;
            }
        }
        size *= 2;
    }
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
    run_tests(); ull min_i = atoi(argv[1]), max_i = atoi(argv[2]), t = atoi(argv[3]);

    for(int i = min_i; i <= max_i; i++){
        srand(time(NULL));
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
	    std::cout << N << " " << k << " " << g << " " << w << "\n";  
	    assert(is_prim_root(w, n, N));

            ull* input = (ull*) malloc(n * sizeof(ull));
            ull* ntt_output = (ull*) malloc(n * sizeof(ull));
            ull* intt_output = (ull*) malloc(n * sizeof(ull));

            for(int j = 0; j < n; j++){
                input[j] = rand() % N;
            }

            memcpy(ntt_output, input, n * sizeof(ull));

            // std::cout << N << " " << w << "\n";

            auto start = std::chrono::system_clock::now();
            transform(ntt_output, n, w, N);
            auto end = std::chrono::system_clock::now();
            std::cout << i << " = " << std::chrono::duration_cast<std::chrono::microseconds>(end - start).count() << "us\n"; 

            // for(int i =0; i < n;i++){
            //     std::cout << input[i] << ", ";
            // }
            // std::cout <<"\n";
            
            memcpy(intt_output, ntt_output, n * sizeof(ull));
            transform(intt_output, n, w_inv, N);
            for(int j = 0; j < n; j++){
                intt_output[j] = (intt_output[j] * n_inv) % N;
            }

            // for(int j =0; j < n; j++){
            //     if(intt_output[j] != input[j])
            //         std::cout << j << " " << input[i] << " " << ntt_output[i] << ", ";
            // }
            // std::cout <<"\n";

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
                in_file << input[n-1]; out_file << ntt_output[n-1];
                in_file.close(); out_file.close();
            } else {
                std::cerr << "Failed!\n";
            }

            free(input); free(intt_output); free(ntt_output);
        } 
    }
}
