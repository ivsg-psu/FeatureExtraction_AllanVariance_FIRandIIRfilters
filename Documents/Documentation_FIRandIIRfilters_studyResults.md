# Results of the study scripts that had not been run before

**Status:** run on the night of 2026-12-25 by Claude, unattended (W014), with AllanVarianceClassLibrary AVAR_2026_12_25. Not yet seen by Sean. The study scripts were not changed.

The next release, AVAR_2026_12_25b, came out after these runs. It cannot change the results, so nothing was run again: it differs only for data that is not 2^p+1 points long, for intervals that are too long, and for times that do not increase, and no script here has any of these. Two saved figures, the three demos and all 10 tests gave the same with it.

## Review now

1. Section 2: two settings of `script_AVAR_analyzeRWinFIRfilter.m` look wrong (Q013, in `Documents/Claude/work_queue.md`).
2. Section 3: with a constant as the true signal, the area under the Allan variance and the mean squared error do not always point to the same filter.
3. Section 4: how the matching FIR order compares with the difference of the two filters' outputs.

## 1. Summary

| Script | Runs without error | Known answer it was compared with | Agrees? |
|---|---|---|---|
| `script_AVAR_findAVAREquiFIR2IIR_MSE.m` | yes, 3 s | the FIR copy must come closer to the IIR filter with every added weight, on the whole | yes: from 2.3 unit^2 at order 1 to 8e-8 at order 23 and 2e-16 at order 50 |
| `script_AVAR_analyzeRWinFIRfilter_EG.m` | yes, 63 s | the Allan variance calculated from the filter's weights | yes, within 4.1 percent; best order 132 in both, as the figure marks |
| `script_AVAR_analyzeRWinFIRfilter.m` | yes, 65 s | the same | yes, within 3.2 percent; the same best order at all 7 cutoffs. See section 2 |
| `script_AVAR_analyzeCONSTANTinFIRfilter.m` | yes, with 2 repeats; all 1000 by the short calculation | the same | yes, within 1.0 percent; the same best order at all 9 cutoffs. See section 3 |
| `script_AVAR_findAVAREquiFIR2IIR_new.m` | yes, with 2 repeats; all 500 by the short calculation | the Allan variance curves of `script_AVAR_findAVAREquiFIR2IIR.m` | yes, equal. See section 4 |

What the short calculation is: `Documents/Claude/long_runs.md`.

## 2. `script_AVAR_analyzeRWinFIRfilter.m`: two settings

Both came in with commit fa66e83 (2026-12-14). The saved figures are not affected; they come from the settings of January 2024.

1. **Figures 4 and 104 show another cutoff than the one their marks belong to.** `index_freq = 5` used to pick cutoff 0.1. The list of cutoffs is shorter now, so it picks 0.4. The marked "good" order, 32, is the best one for cutoff 0.1; at 0.4 the best is order 8.

   ![Figure 104 of the script: the area under the Allan variance at cutoff 0.4 is lowest at order 8, but order 32 is marked; the mean squared error jumps up and down](../Images/studyResults_RWinFIR_figure104.png)

2. **One repeat only.** With `number_of_iterations = 1`, the "mean squared error" is a single squared error at each point. It jumps up and down (dash-dotted line above) and says nothing about the filters. The area under the Allan variance does not need repeats, and is smooth.

Best order at each cutoff, for a random walk 100 times weaker than in January:

| Cutoff | 0.02 | 0.06 | 0.1 | 0.2 | 0.4 | 0.6 | 0.8 |
|---|---|---|---|---|---|---|---|
| Best order (estimated and calculated) | 164 | 50 | 32 | 16 | 8 | 6 | 1 |

## 3. `script_AVAR_analyzeCONSTANTinFIRfilter.m`: a constant as the true signal

![Top: mean squared error over filter order at three time steps, for nine cutoffs. Bottom: area under the Allan variance](../Images/studyResults_constant.png)

1. The error grows with time in all filters (top row, left to right), because the random walk is now part of the error and no filter removes it.
2. For cutoffs of 0.2 and higher, both measures have their lowest point at a similar order, from 1 to 16.
3. For low cutoffs, the mean squared error is flat from about order 40 on, so its lowest point is decided by chance (orders 64 to 740). The area under the Allan variance has a clear lowest point:

| Cutoff | 0.02 | 0.04 | 0.06 | 0.08 | 0.1 | 0.2 | 0.4 | 0.6 | 0.8 |
|---|---|---|---|---|---|---|---|---|---|
| Lowest area at order | 164 | 80 | 50 | 40 | 32 | 16 | 8 | 6 | 1 |
| Lowest mean squared error at order | 100 | 516 | 356 | 740 | 64 | 16 | 8 | 8 | 1 |

4. The script's third figure marks order 80 for cutoff 0.02. The lowest area is at order 164.

## 4. `script_AVAR_findAVAREquiFIR2IIR_new.m`: two ways to choose the matching FIR filter

For an IIR filter of order 3 and cutoff 0.25:

![Relative distance of the Allan variance curves, and the scaled mean squared difference of the two filters' outputs, over the FIR order; both fall steadily](../Images/studyResults_matchingFilter.png)

1. Both measures fall steadily with the FIR order. The mean squared difference (MSE, scaled to start at the same point) falls faster.
2. At the matching order, 23, the outputs of the two filters differ by a mean square of 1.0e-7 unit^2 at the last time step. The noise that the IIR filter lets through is about 0.005 unit^2 (estimated: a quarter of the white noise's variance, 0.02), some 50,000 times more, so the difference does not matter in practice.
3. The difference grows with time: at a third and at two thirds of the signal it is 0.32 and 0.66 of the value at the end. The Allan variance does not depend on the time.
4. The script's own figure shows orders up to 100. Here the MSE stops at order 50, since beyond it the difference is rounding only (below 1e-15).

## 5. Not checked

- The full scripts with 1000 and 500 repeats were not run; the short calculation gives the same numbers, checked with 2 repeats.
- `Documents/Documentation_FIRandIIRfilters_figureCheck.md` covers the saved figures; none was changed by these runs.

## Tests for the user

(none)

## Open questions

Q013, in `Documents/Claude/work_queue.md`.

## Change log

- 2026-12-25, Claude (unattended, W014): page written.
