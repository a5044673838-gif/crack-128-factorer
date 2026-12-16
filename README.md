# crack-128-factorer

[![u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/a5044673838-gif/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/a5044673838-gif/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fast prime factorization in pure Python 3.13 (standard library only):
up to 128 integers, each between 2 and 2^62 - 1, factored into primes
in non-decreasing order, one line per input number.

## Algorithm

- Small factors below 1000 are stripped with a single gcd against the
  primorial (the product of all primes below 1000). Only when that gcd
  is nontrivial are the individual primes tested, in chunks of 16
  guarded by their own chunk products, so large primes and hard
  semiprimes skip trial division entirely.
- A residual below 1009^2 with no factor below 1000 is prime. Larger
  residuals get a deterministic Miller-Rabin test: proven small base
  sets for smaller ranges and the seven bases that decide every
  integer below 2^64 for the rest, so strong pseudoprimes and
  Carmichael numbers are judged correctly.
- Composite residuals are split with Pollard's rho using Brent's cycle
  search and a batched gcd every 128 steps; perfect squares are caught
  first with an integer square root. Rho parameters are fixed, so
  repeated runs write identical bytes. Duplicate inputs are answered
  from a cache.

## Run it

The grader contract: the program reads the single `.in` file in
`$MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching `.out`
file in `$MAKEFUN_OUTPUT_DIR` (default `/output`). The input's first
line is N, followed by N integers, one per line.

```sh
mkdir -p /tmp/in /tmp/out
printf '3\n360\n999999937\n1000000016000000063\n' > /tmp/in/sample.in
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out python3 -P -s main.py
cat /tmp/out/sample.out
```

Output:

```text
2 2 2 3 3 5
999999937
1000000007 1000000009
```

For a quick local check, when no input file exists the program reads
the same format from stdin and writes the answers to stdout:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
```
