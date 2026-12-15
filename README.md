# Crack 128 Big Numbers — Fastest Python Factorer

Prime factorization of up to 128 integers up to 2^62-1 per test, in pure
Python 3.13 (standard library only), written for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)
![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/basecil/crack-128-big-numbers/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/basecil/crack-128-big-numbers/reward.svg)

## Method

- **Primorial-GCD strip.** One `gcd` against the product of all primes
  below 1000 detects every small factor at once; the actual primes are
  then pulled out of that (usually tiny) gcd.
- **Deterministic Miller-Rabin** with the 7 bases that are exact for
  n < 2^64, so primes and pseudoprime/Carmichael traps are settled at
  C speed via built-in modular `pow`. Perfect squares are caught with
  `isqrt` before that.
- **Pollard p-1 stage** on large composites: `pow(2, lcm(1..2000), n)`
  catches any factor p whose p-1 is 2000-smooth before any rho walk.
- **Simultaneous Brent rho (CRT batching).** The remaining composites
  are split in groups: one Brent walk modulo the product of the group
  advances every member's rho search at once (same seed and polynomial
  project onto each modulus), batched gcds against the product detect
  collisions, and solved members drop out so the modulus shrinks.
  Measured about 20% faster end-to-end than one-by-one rho on
  hidden-test-shaped mixes (5 hard semiprimes, 6 medium, primes,
  smooth, traps), where the plain recipe takes ~200 ms per 128-number
  test on this machine and this entry takes ~160 ms.
- Duplicate inputs are factored once and cached.

## I/O contract

Reads the single file in `/input/<id>.in` (first line N, then N
integers), writes `/output/<id>.out` with the prime factors of each
integer in non-decreasing order, space-separated, one line each.

## Local validation

- All 4 kit examples match the reference output exactly
  (ex1-brief 14 ms, ex2-edges 43 ms, p1-practice 57 ms, p2-full 43 ms,
  best of 5, compute only).
- 8 simulated hidden-shaped tests of 128 numbers plus edge sets
  (Carmichael numbers, strong pseudoprimes, prime powers, 2^61-1,
  2^62-57, 2^62-1, duplicates, 2..129) all verified: factors multiply
  back to the input, are sorted, and pass an independent primality
  check.

## License

MIT — see `LICENSE`.
