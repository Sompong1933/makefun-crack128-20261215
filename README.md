# makefun-crack128-20261215

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Sompong1933/makefun-crack128-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Sompong1933/makefun-crack128-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Exact prime factorisation of up to 128 integers below 2^62, Python 3 standard library only. Reads the single `/input/<id>.in` file (stdin as a local fallback) and writes one line of prime factors per input, non-decreasing, to `/output/<id>.out`.

Method: small factors stripped in bulk with primorial gcd chunks; deterministic 7-base Miller-Rabin for n < 2^64; perfect powers split by integer roots; large composites get a Pollard p-1 stage (B = 5000, exponentiation in C via `pow`) before Brent's Pollard-Rho with batch gcd; many large composites are split in parallel across CPUs. Duplicate inputs are factored once.

## Run it

```sh
python3 main.py
```

(with the batch placed at `/input/<id>.in`; the answer lands in `/output/<id>.out`. Locally, `python3 main.py < sample.txt` prints to stdout.)

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
