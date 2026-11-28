#!/usr/bin/env python3
"""Recompute T(27) and T(29) from the per-orbit data files and run the published checks.

Usage: python3 verify.py
No dependencies beyond the Python standard library.
"""
import gzip
import math
from decimal import Decimal, getcontext

M = 2**64
P = 2**61 - 1
getcontext().prec = 50


def total(path):
    s64 = sP = rows = wsum = 0
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            _, _, w, c64, cP = line.split()
            s64 = (s64 + int(c64)) % M
            sP = (sP + int(cP)) % P
            wsum += int(w)
            rows += 1
    # CRT: the unique T in [0, M*P) with T = s64 mod 2^64 and T = sP mod P
    T = s64 + M * (((sP - s64) * pow(M, -1, P)) % P)
    return T, rows, wsum


for n in (27, 29):
    T, rows, wsum = total(f"data/order{n}_per_orbit.txt.gz")
    b = T // n
    ratio = Decimal(T) / (Decimal(math.factorial(n)) ** 2 * Decimal(-0.5).exp() / Decimal(n) ** (n - 1))
    print(f"n={n}: orbits={rows}, orbit sizes sum to {wsum} (expect {2**n - 1})")
    print(f"  T(n)   = {T}   ({T.bit_length()} bits; a wrong channel would give ~125 bits)")
    print(f"  T(n)/n = {b}   remainder {T % n}")
    print(f"  b odd: {b % 2 == 1};  b mod 3 = {b % 3};  b mod n = {b % n}")
    print(f"  ratio to e^(-1/2) n!^2 / n^(n-1) = {ratio:.6f}")
