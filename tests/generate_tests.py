import random
import math
import itertools
from typing import List, Tuple
import os
from tqdm import tqdm
from copy import deepcopy

def is_prime(N):
    assert N < 2 ** 32
    if N in [2, 3, 5, 7, 11, 13, 17, 19]:
        return True
    div_candidates = list(range(2, int(math.sqrt(N))+1))
    random.shuffle(div_candidates)
    for d in div_candidates:
        if N % d == 0:
            return False
    return True

# Consider Procedure for the NTT from https://www.nayuki.io/page/number-theoretic-transform-integer-dft
# Assume input vector length n is a power of 2.
# First, we want a prime N = k * n + 1. These are called Proth primes.
# https://en.wikipedia.org/wiki/Proth_prime
# GIven log2(n), below function returns a random Proth prime N.
def find_prime(log2_n):
    assert log2_n > 0
    n = 2 ** log2_n
    k_candidates = list(range(1, 2 ** (log2_n // 2 + 1)))
    random.shuffle(k_candidates)
    for k in k_candidates:
        if is_prime(k * n + 1):
            return k * n + 1

# Now that we have N, we must find a generator g.
# For this, we first find the primitive (N-1)th root of unity.
# This is also guaranteed to be a generator, so just return the first random value.
# g is a generator and (N-1)th root of unity.
# pow(g, k, N) = w is a nth root of unity.
def find_generator(N, log2_n):
    n = 2 ** log2_n
    k = (N-1) // n
    factors = unique_prime_factors(N-1)
    candidates = list(range(2, N-1))
    random.shuffle(candidates)
    for g in candidates:
        if pow(g, N-1, N) == 1 and all((pow(g, (N-1) // p, N) != 1) for p in factors):
            return g, pow(g, k, N)

def is_generator(g, N):
    factors = unique_prime_factors(N-1)
    return all((pow(g, (N-1) // p, N) != 1) for p in factors)

def is_prim_root(w, n, N):
    factors = unique_prime_factors(n)
    return pow(w, n, N) == 1 and all((pow(w, n // p, N) != 1) for p in factors)


# From https://www.nayuki.io/res/number-theoretic-transform-integer-dft/numbertheoretictransform.py
def unique_prime_factors(N):
    assert N > 1
    factors = []
    i = 2
    end = math.sqrt(N)
    while i <= end:
        if N % i == 0:
            N //= i
            factors.append(i)
            while N % i == 0:
                N //= i
            end = math.sqrt(N)
        i += 1
    if N > 1:
        factors.append(N)
    return factors

def run_tests():
    assert (is_prime(2))
    assert set(unique_prime_factors(1001)) == set([13,7,11])
    assert (is_prime(4253024257))
    # print(find_prime(5))
    # print(find_generator(find_prime(5), 5))
    N = find_prime(5)
    g, w = find_generator(N, 5)
    assert (is_generator(g, N))
    # print(find_generator(673, 3))
    assert (is_generator(316, 673))
    assert (is_prim_root(64, 8, 673))
    assert (is_prim_root(326, 8, 673))

# From https://www.nayuki.io/res/number-theoretic-transform-integer-dft/numbertheoretictransform.py
# Computes the forward number-theoretic transform of the given vector in place,
# with respect to the given primitive nth root of unity under the given modulus.
# The length of the vector must be a power of 2.
# def transform(vector: List[int], root: int, mod: int) -> None:
#     n: int = len(vector)
#     levels: int = n.bit_length() - 1
#     if 1 << levels != n:
#         raise ValueError("Length is not a power of 2")

#     def reverse(x: int, bits: int) -> int:
#         y: int = 0
#         for i in range(bits):
#             y = (y << 1) | (x & 1)
#             x >>= 1
#         return y
#     for i in range(n):
#         j: int = reverse(i, levels)
#         if j > i:
#             vector[i], vector[j] = vector[j], vector[i]

#     powtable: List[int] = []
#     temp: int = 1
#     for i in range(n // 2):
#         powtable.append(temp)
#         temp = temp * root % mod
#     size: int = 2
#     while size <= n:
#         halfsize: int = size // 2
#         tablestep: int = n // size
#         for i in range(0, n, size):
#             k: int = 0
#             for j in range(i, i + halfsize):
#                 l: int = j + halfsize
#                 left: int = vector[j]
#                 right: int = vector[l] * powtable[k]
#                 vector[j] = (left + right) % mod
#                 vector[l] = (left - right) % mod
#                 k += tablestep
#         size *= 2

# n^2 naive transform, works fast for n <= 10
def naive_transform(vector: List[int], root: int, mod: int):
    n = len(vector)
    output = [0 for _ in range(n)]
    for i in range(n):
        for j in range(n):
            output[i] += pow(root, i * j, mod) * vector[j]
            output[i] %= mod
    for i in range(n):
        vector[i] = output[i]

# From https://www.nayuki.io/res/number-theoretic-transform-integer-dft/numbertheoretictransform.py
# Returns the inverse number-theoretic transform of the given vector with
# respect to the given primitive nth root of unity under the given modulus.
def inverse_transform(invec: List[int], root: int, mod: int) -> List[int]:
	naive_transform(invec, pow(root, -1, mod), mod)
	scaler: int = pow(len(invec), -1, mod)
	return [(val * scaler % mod) for val in invec]


def generate_cases(i, num_tc):
    n = 2 ** i

    # L1 : 2 ** 12 64-bit integers
    # L2 : 2 ** 14 64-bit integers
    # L3 : 2 ** 17 64-bit integers
    size = 'tiny' if i <= 6 else 'small' if i <= 12 else 'medium' if i <= 14 else 'large' if i <= 17 else 'huge'
    save_dir = "/".join(['testcases',size,str(i)])
    if not os.path.exists(save_dir):
         os.makedirs(save_dir)

    tc = 0
    while tc < num_tc:
        N = find_prime(i)
        g, w = find_generator(N, i)
        input = [random.randint(0, N-1) for _ in range(n)]
        assert all(0 <= x < N for x in input)
        working_input = deepcopy(input)
        naive_transform(working_input, w, N)
        output = deepcopy(working_input) # working_input has NTT
        inv_input = inverse_transform(working_input, w, N)
        with open(save_dir + "/params.txt", "a+") as f:
            f.write(",".join([str(N), str(w)]))
            f.write("\n")
        tc_name = save_dir + "/" + str(tc) + "_" + "_".join([str(N), str(w)])
        if inv_input == input:
            with open(tc_name + ".in", "w+") as f:
                f.write(",".join([str(x) for x in input]))
            with open(tc_name + ".out", "w+") as f:
                f.write(",".join([str(x) for x in output]))
            tc += 1
        else:
             print("Failure!")
             print(input, output, working_input, inv_input)
             return False
    return True


if __name__ == "__main__":
    run_tests()
    print("Validations passed.. Generating testcases.")
    for i in tqdm(range(2, 15)):
        succ = generate_cases(i, 5)
        if(not succ): 
            break
