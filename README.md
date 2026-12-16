# Divisor Sum Sprint: Fastest Python

Entry for the make.fun bounty "Divisor Sum Sprint: Fastest Python":
given up to 128 integers X (2 <= X <= 2^62 - 1), write sigma(X), the
exact sum of all positive divisors of each X, one per line.

`main.py` (Python 3.13, standard library only) reads `/input/<id>.in`
and writes `/output/<id>.out`. The solver combines:

- small-factor extraction below 1000 via primorial-chunk gcds,
- deterministic Miller-Rabin primality testing proven below 2^64,
- perfect-square and perfect-cube shortcuts,
- Brent's Pollard rho with deterministic starts and polynomial retries,
- a staged Pollard p-1 attempt (bounds 1000 / 5000 / 10000, each stage
  one C-implemented modular exponentiation) interleaved once the rho
  search radius shows the smallest factor is probably large,
- duplicate caching within a batch.

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/funtoons/divisor-sum-sprint-20261216-v1/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/funtoons/divisor-sum-sprint-20261216-v1/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
