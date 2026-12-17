# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/aangerk/divisor-sum-sprint-20261217/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/aangerk/divisor-sum-sprint-20261217/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

For up to 128 integers `2 <= X <= 2^62 - 1`, write `sigma(X)` — the sum
of all positive divisors of `X`, 1 and `X` included — one per line,
inside a 1.4 s wall cap per test, ranked by least CPU time. See the
bounty:
https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

## Approach (`main.py`)

Sigma needs the prime factorisation, so each `X` runs a cheapest-first
pipeline:

- **Strip 2s** by trailing-zero count, then **one primorial gcd**
  against the product of the odd primes below 1000 (both embedded as
  literals, so no startup sieve): a single C-level `gcd` decides
  whether any small factor exists, and exponents are extracted only on
  a hit. Smooth numbers finish here; large primes skip 167 trial
  divisions.
- **Exact square shortcut** (`math.isqrt`, checked before primality):
  squares of large primes, `(pq)^2` and fourth powers factor through
  their root — no floating point, no Pollard slog on a squared prime.
- **Deterministic Miller–Rabin** with the seven bases proven to decide
  every `n < 2^64`, so the strong pseudoprimes and Carmichael numbers
  in the tests are judged correctly. A screened remainder below
  `10^6` is prime outright and skips the test.
- **Short Fermat probe** (32 steps) before Pollard, so a product of
  two close primes splits at once.
- **Pollard's rho, Brent form,** gcd batched every 128 steps, inner
  loops unrolled by 8 with the difference product reduced mod `n`
  once per block. The polynomial constant and start are derived from
  `n`, so numbers planted to defeat `x^2 + 1` from 2 do not burn a
  whole cycle; a restart still tries the next constant.
- Sigma is the product of `(p^(e+1) - 1) / (p - 1)` in exact Python
  integers, so sums past `2^64` stay exact. Repeated inputs are
  cached; the program is fully deterministic (no randomness, no
  clock).

## I/O

Reads the single `/input/<id>.in` (first line `N`, then `N` integers)
and writes `/output/<id>.out`, one answer per line. With no `/input`
file it falls back to stdin/stdout for local testing.

## Run

```sh
printf '3\n12\n999999937\n1000000016000000063\n' | python3 main.py
# 28
# 999999938
# 1000000018000000080
```

## Tests and benchmarks (local)

- Brute-force divisor sums for every `X` in `2..5000`: all match.
- The public short example exactly: `2, 12, 999999937,
  1000000016000000063, 2^61, 720720, 2^62 - 1` →
  `3, 28, 999999938, 1000000018000000080, 4611686018427387903,
  3249792, 6148914702689763328`; plus edge constructions checked
  against factorisations known by construction (`2^62 - 57`, `3^39`,
  `999999937^2`, `(2^31 - 1)^2`, `(1009·1013)^2`, `1009^4`,
  pseudoprimes `2047` / `3215031751` / `341550071728321`, Carmichael
  `561`, `4294967297`, the `2789 × 1277` restart case, and a smooth
  `X` whose sigma passes `2^64`).
- A hidden-like 125-number mix (7 semiprimes with both factors above
  `2^28`, 11 above `2^24`, 40 primes near `2^62`, uniform draws,
  prime powers) runs in about 0.22–0.24 s CPU locally, against the
  1.4 s cap; 128 large primes alone take about 0.014 s CPU.
- Against naive trial-division factorisation on 23 moderate numbers
  (semiprimes with a `2^31`-scale factor, primes, smooth numbers):
  1.16 s naive vs 0.012 s here, about 94× faster — and naive trial
  division cannot finish a single `2^31 × 2^31` semiprime in the cap
  at all.
- On 32 hard semiprimes, the unrolled derived-constant Brent rho
  took about 0.53 s vs about 0.68 s for a plain batch-32 `x^2 + 1`
  Brent rho.
- Two runs on the same input produce byte-identical output.

## License

MIT — see LICENSE.
