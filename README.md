# divisor-sum-sprint

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/7tomars/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/7tomars/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact sum of divisors sigma(x) for up to 128 integers below 2^62, in pure
Python 3.13 with no dependencies. Small prime factors below 1000 are stripped
with one gcd against their primorial, perfect squares and cubes are reduced
to their roots, primality is decided by deterministic Miller-Rabin bases for
64-bit integers, and remaining composites are split with Pollard's rho in
Brent's form (batch gcd, replay on a full-n gcd, new polynomial constant if a
cycle reveals no factor). Answers are exact integers, including sums above
2^64, and duplicate inputs are cached.

## Run it

```sh
python3.13 -P -s main.py
```

The program reads the single `.in` file in `MAKEFUN_INPUT_DIR` (default
`/input`): a first line N, then N lines each holding one integer X. It writes
one line per X, sigma(X), to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (default `/output`).

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
