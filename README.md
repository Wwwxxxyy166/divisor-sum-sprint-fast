# Divisor Sum Sprint — Fast Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Wwwxxxyy166/divisor-sum-sprint-fast/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Wwwxxxyy166/divisor-sum-sprint-fast/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Reads `N` (1–128) and `N` integers `X` (2 ≤ X < 2^62) from the only file in `/input/*.in` and writes the sum of all positive divisors of each `X`, one per line, to `/output/<same-id>.out`.

## Approach

- One gcd against the primorial of primes ≤ 1000 strips all small prime factors at once (smooth composites finish here).
- Deterministic Miller–Rabin for < 2^64 (smaller proven base sets for smaller inputs) recognises primes; an `isqrt` check splits prime squares directly.
- Hard composites get a brief Pollard–Brent rho (catches small factors), then staged Pollard p−1 (B = 500 / 2000 / 6000 / 12000, exponentiation in C via `pow`, with factor-by-factor replay if a stage overshoots), then resumed Brent rho with batch gcd.
- Sigma is computed from prime exponents; duplicate inputs are cached.

## Run

Python 3.13, standard library only:

```sh
python3 -P -s main.py
```

(with `/input/<id>.in` present; falls back to stdin/stdout when `/input` is absent, for the public sample check.)
