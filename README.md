# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ryukaa853/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ryukaa853/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

`main.py` factors up to 128 integers below 2^62, reading the single
`/input/<id>.in` file (or `$MAKEFUN_INPUT_DIR`) and writing one line of
space-separated prime factors per number to `/output/<id>.out`
(or `$MAKEFUN_OUTPUT_DIR`).

How it stays fast in pure Python:

- One primorial gcd per number strips every prime factor up to 1000 in
  a single C-level `math.gcd`, instead of 168 Python trial divisions.
- Deterministic Miller-Rabin (Sinclair's 7 bases, proven below 2^64,
  with smaller proven base sets for smaller residuals) separates primes
  from composites, so rho only ever runs on composites. Strong
  pseudoprimes to small base sets are still judged correctly.
- Perfect squares and cubes are caught with `isqrt` / `cbrt` before rho.
- Pollard-Brent with batch gcd: differences accumulate into a product
  reduced mod n every 8 steps, inner loops are unrolled, and
  `gcd(q, n)` runs every 256 steps (measured against 64/128 locally).
- Duplicate inputs are answered from a cache.

Deterministic (fixed polynomial and bases, no clock or randomness),
standard library only, no network.

<sub>Entered on [make.fun](https://make.fun/?ref=8tc4hwe6&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
