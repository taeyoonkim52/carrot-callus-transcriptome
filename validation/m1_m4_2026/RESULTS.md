# Numerical results

All numbers below are from the byte-preserved tables; no new primary analysis. Full uncertainty, all support rules and all split configurations are included, not selected for favorable results.

## M1

- C815: RMS 1.0078596; conditional bootstrap interval 0.9974920–1.1029963.
- C819: RMS 0.8511016; conditional bootstrap interval 0.8243620–0.9306549.
- C824: RMS 1.0079125; conditional bootstrap interval 0.9968422–1.1334323.
- Ws: RMS 0.7994681; conditional bootstrap interval 0.7737120–0.9053369.

Descriptive all-dish split medians: C815 0.8830, C819 0.8645, C824 0.8094, Ws 0.7977. Ws has the smallest RMS point estimate, but its interval overlaps C819. Its reliability is close to C824 with overlapping split ranges; do not infer a categorical low-reliability class.

Training cutoff 0.5 in BOTH pair members, median held-out r:
- C815 / C819: 0.7468.
- C815 / C824: 0.6840.
- C815 / Ws: -0.0005.
- C819 / C824: 0.6861.
- C819 / Ws: 0.0879.
- C824 / Ws: -0.2507.

## M4

| Minimum | Maximum range | Candidates | Original overlap | Jaccard | Stable | Stable fraction |
|---|---|---|---|---|---|---|
| 0.3 | 0.75 | 1674 | 671 | 0.3404 | 1357 | 0.8106 |
| 0.3 | 1 | 2224 | 968 | 0.4353 | 1851 | 0.8323 |
| 0.3 | 1.5 | 2895 | 968 | 0.3344 | 2411 | 0.8328 |
| 0.5 | 0.75 | 671 | 671 | 0.6932 | 529 | 0.7884 |
| 0.5 | 1 | 968 | 968 | 1.0000 | 800 | 0.8264 |
| 0.5 | 1.5 | 1359 | 968 | 0.7123 | 1164 | 0.8565 |
| 1 | 0.75 | 86 | 86 | 0.0888 | 49 | 0.5698 |
| 1 | 1 | 143 | 143 | 0.1477 | 101 | 0.7063 |
| 1 | 1.5 | 242 | 143 | 0.1340 | 193 | 0.7975 |

Five of all nine settings meet the original core-level >=80% stability benchmark (four of the eight non-original settings). Strictest setting: 49/86 = 56.98%; original: 800/968 = 82.64%. A shared directional component persists, but exact counts and memberships are threshold-dependent. These are internal sensitivities, not external or functional validation. No permutation p value was calculated.
