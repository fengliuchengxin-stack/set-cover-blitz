# Set Cover Blitz

Exact minimum set cover solver in Python (standard library only), written for the make.fun "Set Cover Blitz: Minimum Subsets in Least CPU" bounty.

Reads a batch of set cover instances from standard input and prints, for each instance, the minimum number of subsets needed to cover all elements `{0..U-1}`, or `-1` if impossible.

## Approach

- Bitmask representation of subsets (U ≤ 40 fits in a Python int).
- Removes empty, duplicate, and dominated (non-maximal) subsets.
- Greedy upper bound, then branch and bound:
  - branches on the uncovered element with the fewest covering sets,
  - prunes with a size lower bound and a packing lower bound,
  - memoizes visited uncovered masks.

## Run

```sh
python3 main.py < sample.txt
```

## make.fun

Entry for the [Set Cover Blitz bounty on make.fun](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499).

![make.fun competition](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)
![live rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/fengliuchengxin-stack/set-cover-blitz/rank.svg)
![live reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/fengliuchengxin-stack/set-cover-blitz/reward.svg)
