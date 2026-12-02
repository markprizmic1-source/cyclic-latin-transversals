# Transversals of the cyclic Latin squares of orders 27 and 29

New terms for OEIS [A006717](https://oeis.org/A006717) and [A003111](https://oeis.org/A003111). These count the transversals of the Cayley table of Z_n, equivalently orthomorphisms, complete mappings, or toroidal semi-queens solutions. The previous record was order 25 (2006).

| n  | T(n) (A006717)               | T(n)/n (A003111)          |
|----|------------------------------|---------------------------|
| 25 | 41609568918940625 (known)    | 1664382756757625 (known)  |
| **27** | **4431651025621584195**      | **164135223171169785**        |
| **29** | **541552703138974221087**    | **18674231142723249003**      |

Paper: [`paper/transversals_27_29.pdf`](paper/transversals_27_29.pdf)

## Method (short version)

The count is computed as

```
T(n) = sum over R, S ⊆ Z_n of (-1)^(|R|+|S|) * prod_j |R ∩ (S − j)|
```

which is inclusion–exclusion over rows and symbols. Two reductions make it feasible:

- R is reduced to orbit representatives under the affine group x ↦ ux + t, weighted by orbit size.
- S is reduced to binary necklaces under translation, weighted by period.

For n = 29 this leaves 662,369 × 18,512,792 pairs, each needing 29 popcounts. Pairs that cannot contribute are skipped by a weight bound and a fast coverage test. Arithmetic is exact in two independent channels, mod 2^64 and mod 2^61 − 1, and the two are combined by the Chinese remainder theorem.

## Checks

- The code reproduces every previously known term (n ≤ 25).
- Orbit sizes sum to 2^n − 1, and necklace weights sum to 2^n.
- CRT consistency: the two residue channels combine to a 62-bit (n = 27) or 69-bit (n = 29) value. An error in either channel would give a value of about 125 bits.
- All Cavenagh–Wanless congruences hold. In particular T(29)/29 ≡ −2 (mod 29) and 3 | T(29)/29.
- For n = 27, two independent full runs (Windows/clang, 8 threads and Linux/gcc, 2 threads) agree.
- For n = 29, an independent Windows run agrees orbit by orbit on the 440,113 orbits (about two thirds) it covered before being stopped.
- The ratio to the Eberhard–Manners–Mrazović asymptotic e^(−1/2) n!² / n^(n−1) continues its smooth trend: 1.0130, 1.0121, 1.0112.

## Reproduce

Check the published totals from the data (seconds, standard-library Python only):

```
python3 verify.py
```

Recompute from scratch (Linux/macOS, gcc or clang):

```
gcc -O3 -march=native -o transversals code/transversals.c -lpthread
./transversals 19 4 ck19.txt   # seconds
./transversals 25 8 ck25.txt   # ~30 min
./transversals 29 8 ck29.txt   # several days; resumable, rerun the same command to continue
```

## Files

- `code/transversals.c`: the counting program, resumable through a checkpoint file.
- `data/order{27,29}_per_orbit.txt.gz`: one line per affine orbit. Columns: index, R as a bitmask, orbit size, contribution mod 2^64, contribution mod 2^61 − 1. Summing the last two columns gives T(n) by CRT.
- `data/order{25,27,29}_result.txt`: raw program output.
- `verify.py`: re-sums the per-orbit files and runs the checks.

## Credits

Mark Vladimir Prizmic (markvprizmic@alumni.ucla.edu). The computations, code and paper draft were produced with the assistance of Claude (Anthropic).

## License

Code: [MIT](LICENSE). Data and paper: [CC BY 4.0](LICENSE-TEXT.md).
