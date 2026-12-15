# crack-128-big-numbers-factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/savanastigmata-sys/crack-128-big-numbers-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/savanastigmata-sys/crack-128-big-numbers-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fastest-Python factorer for batches of up to 128 integers below 2^62.
Small factors up to 1000 are stripped with a single primorial gcd in C,
primality is decided by deterministic Miller-Rabin base sets (Sinclair's
seven bases below 2^64, smaller proven sets below their bounds), perfect
squares and cubes are caught by exact root checks, and the remaining
composites are factored by Pollard-Brent walks packed across numbers:
several walks share one residue modulo the product of their moduli, so
one big-int step in C advances every walk at once.

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

The program reads the single `<id>.in` file in the input directory
(line 1 is N, then N integers) and writes `<id>.out` with the prime
factors of each integer in non-decreasing order, one line per integer.

---

<sub>Entered on [make.fun](https://make.fun/?ref=6dbr02mm&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
