# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/adzinsyariif/crack128-1215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/adzinsyariif/crack128-1215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

`main.py` factors batches of up to 128 integers below 2^62 into primes,
reading `/input/<id>.in` and writing `/output/<id>.out` (with a
stdin/stdout fallback for local checks). Pure Python 3 standard library,
run as `python3 -P -s main.py`.

## Approach

Least CPU time wins, so each stage is ordered by cost:

1. **Batch small-factor removal.** One `gcd(n, primorial)` against the
   product of all primes up to 1000 tells whether any small prime
   divides `n`, and if so exactly which ones to extract. This is much
   cheaper than trial-dividing every number by 168 primes, and it
   clears smooth numbers and repeated small factors immediately.
2. **Perfect powers.** An `isqrt` square check and a float cube-root
   check (verified exactly with integer arithmetic) split prime squares
   and cubes instantly instead of sending them to rho.
3. **Deterministic Miller-Rabin.** Bases are chosen by size: (2, 7, 61)
   below 2^32, the first five/six prime bases below their known
   strong-pseudoprime bounds, and the seven-base set proven for all
   n < 2^64 above that. Primes — the bulk of some tests — exit here.
4. **Pollard-Brent rho with batched gcd** (batch 128, unrolled inner
   loops) for the remaining composites, with **Pollard p-1 stages
   interleaved**: once rho's round size passes 256, a p-1 stage to
   B=1000 runs; past 2048, stages extend to B=4000 in exponent chunks
   with a gcd check per chunk. The built-in `pow` does the p-1
   exponentiation in C, so a stage costs far less than the rho steps it
   saves whenever a prime factor's p-1 is smooth. Rho runs first at
   each gate, so numbers with a small factor never pay for p-1.

Results are cached per distinct input value, factors are sorted
non-decreasing, and output is one line per input.

## Local check

```sh
python3 -P -s main.py < sample.txt
```

with `sample.txt` containing `3`, `360`, `999999937`,
`1000000016000000063` prints `2 2 2 3 3 5`, `999999937`, and
`1000000007 1000000009`. The program was verified byte-for-byte against
all four public examples in the competition kit, plus stress batches
(hard 31-bit semiprimes, primes near 2^62, prime powers, strong
pseudoprimes, Carmichael numbers, smooth numbers, duplicates, uniform
62-bit draws), each checked by multiplying the factors back and testing
each factor for primality independently.

## License

MIT — see `LICENSE`.
