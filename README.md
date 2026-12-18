# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ming35753-g/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ming35753-g/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty
[u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
given `N` (1–128) and `N` integers `X` with `2 <= X <= 2^62 - 1`, write
`sigma(X)`, the exact sum of all positive divisors of each `X`, one per
line. The program reads `/input/<id>.in` and writes `/output/<id>.out`
(honouring `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` when set), Python
3.13 standard library only, fully deterministic.

## Approach

`main.py` factors each `X` and multiplies out
`prod((p**(e+1) - 1) // (p - 1))` in exact integer arithmetic:

- **Small factors** up to 997 are stripped with gcds against primorial
  chunks (each chunk product kept below 2^62), trial-dividing only the
  chunk that shares a factor — much cheaper than dividing by all 168
  primes for every number, and smooth numbers factor instantly.
- **Primality** is deterministic Miller-Rabin with base sets chosen by
  size: the proven first-prime-base bounds for smaller `n`, and the
  seven Sinclair bases that decide every integer below 2^64 for the
  largest. Strong pseudoprimes and Carmichael numbers are handled.
- **Composites** first get a perfect-square and perfect-cube check
  (a square of a 31-bit prime would otherwise cost a full Pollard run),
  then a short Fermat scan for products of two close primes, then
  Brent's Pollard rho with batched gcds. The rho polynomial starts at
  `x^2 + 7` (not `x^2 + 1`) and retries with the next constant if a
  cycle closes without a factor.
- Repeated inputs are answered from a cache.

## Tests

```sh
PYTHONDONTWRITEBYTECODE=1 python3 tests/test_main.py
```

Differential tests against brute-force divisor sums (exhaustive below
3000, random below 5,000,000), known large values (including
`2^62 - 1`, the largest prime below 2^62, Carmichael and strong
pseudoprime cases), prime squares/cubes, and a close-prime product.
All four public examples from the kit reproduce byte-for-byte.

## License

MIT — see [LICENSE](LICENSE).
