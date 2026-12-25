# Check of the saved figures against their scripts

**Status:** checked and corrected 2026-12-25 by Claude (W010, W011). Nine figures were made again; Sean looks at them with the merge.

## Review now

The nine new figures, in sections 2 and 3. Please judge the look (labels, legends, line styles); the numbers were checked by code.

## 1. Which script and settings give each figure

Every one of the 21 `.fig` files in `Images/` was compared, number by number, with what its script gives. The random seed is fixed, so "equal" means equal to rounding error (less than 1 part in 10^9 of the curve's maximum).

| Figure | Script | Settings | State |
|---|---|---|---|
| `fir_effectOfOrder` | `script_AVAR_effectOfFIROrder` | present, `flagUseBandPass = false` | equal |
| `fir_effectOfNormalizedFreq` | `script_AVAR_effectOfFIRNormalizedFreq` | present, `flagUseBandPass = false` | equal |
| `fir_type1InOutAVAR` | `script_AVAR_demonstrateAVAROfFIR` | present | equal |
| `fir_type1CompareOutAVAR` | `script_AVAR_demonstrateAVAROfFIR` | present (two legend names changed) | equal |
| `iir_effectOfNormalizedFreq` | `script_AVAR_effectOfIIRNormalizedFreq` | present | equal |
| `iir_InOutDemo` | `script_AVAR_demonstrateAVAROfIIR` | present | equal |
| `iir_type1InOutAVAR` | `script_AVAR_demonstrateAVAROfIIR` | present | equal |
| `iir_avarRelativeDistance` | `script_AVAR_findAVAREquiFIR2IIR` | present | **new** |
| `iir_avarRelativeDifference` | `script_AVAR_findAVAREquiFIR2IIR` | present | **new** |
| `iir_avarEquiFIR` | `script_AVAR_effectOfIIROnAVAREquiFIRfilter` | present | **new** |
| `iir_avarEquiFIReg1`, `eg2`, `eg3` | `script_AVAR_demoAVAREquivalentFIR2IIR` | present, `index_iir_filter` = 1, 2, 3 | **new** |
| `fir_type1AreaOfAVARplusSignalEg2` | `script_AVAR_analyzeRWinFIRfilter` | January 2024, corrected (section 5) | **new** |
| `iir_type1ConstantMSE` | `script_AVAR_analyzeRWinIIRfilter` | January 2024, corrected (section 5) | **new** |
| `iir_type1AreaOfAVARvsMSE` | `script_AVAR_analyzeRWinIIRfilter` | January 2024, corrected (section 5) | **new** |
| `fir_InOutDemo` | `script_AVAR_demonstrateAVAROfFIR` | January 2024: without the start of the signal | equal |
| `fir_type1ConstantMSE` | `script_AVAR_analyzeRWinFIRfilter` | January 2024 (section 5) | equal |
| `fir_type1AreaOfAVARvsMSE` | `script_AVAR_analyzeRWinFIRfilter` | January 2024 (section 5) | equal |
| `fir_type1AreaOfAVARplusSignal` | `script_AVAR_analyzeRWinFIRfilter` | January 2024 (section 5) | equal |
| `fir_type1AreaOfAVARplusSignalEg3` | `script_AVAR_analyzeRWinFIRfilter_EG` | January 2024: calculated AVAR, order 550 instead of 548 | equal |

So 13 figures come from the present scripts, and 8 from the settings of January 2024.

## 2. Three figures had wrong values (D010)

### 2.1 `fir_type1AreaOfAVARplusSignalEg2`

The curve is labelled as cutoff 0.1, but it mixed two cutoffs: half of each sum was taken from cutoff 0.02. The old curve was up to 35 percent too low, with its lowest point at order 40. For cutoff 0.1 alone the lowest point is at order 32, so the new figure marks and shows order 32.

![Area of AVAR over filter order: the old curve lies below the correct one from order 10 on](../Images/check_firAreaEg2.png)

The new figure:

![Left: area of AVAR with orders 3, 32 and 550 marked. Right: the signals filtered with these orders](../Images/fir_type1AreaOfAVARplusSignalEg2.png)

### 2.2 `iir_type1ConstantMSE` and `iir_type1AreaOfAVARvsMSE`

The old way of filtering loses accuracy at high orders (B001). Only the last point of the lowest cutoff was visibly wrong: at order 10 and cutoff 0.02 the MSE was up to 9 percent off, and the area under the AVAR curve about 3 percent. The conclusion for this cutoff does not change: from order 2 on, the error grows with the order.

![MSE over filter order: old and accurate values agree up to order 9 and differ at order 10](../Images/check_iirMSE_cutoff002.png)

The new figures:

![MSE over IIR filter order at three time steps, for nine cutoffs](../Images/iir_type1ConstantMSE.png)

![MSE and area of AVAR over IIR filter order, for nine cutoffs](../Images/iir_type1AreaOfAVARvsMSE.png)

## 3. The matching FIR filter: from the AVAR of the error (D011)

In January 2024 the matching ("AVAR-equivalent") FIR order was found from the AVAR of the filter's **output**. The papers use the AVAR of the **error** (true signal minus output), as the scripts do since 2026-12-14. The orders differ:

| IIR filter | From the output (old figures) | From the error (new figures) |
|---|---|---|
| order 3, cutoff 0.25 | 17 | 23 |
| order 3, cutoff 0.02 | 118 | 226 |
| order 5, cutoff 0.02 | 182 | 352 |

(The order at which one more weight changes the AVAR curve by a relative distance below 0.01.)

**A text that quotes 17, 118 or 182 fits the old figures only.**

The new figures (the thick grey curve labelled "IIR" is now the estimate; it was the lower confidence bound):

![AVAR of the error for three IIR filters and FIR filters of growing order](../Images/iir_avarEquiFIR.png)

![Example 1: IIR filter of order 3, cutoff 0.25; the matching FIR order is 23](../Images/iir_avarEquiFIReg1.png)

![Example 2: IIR filter of order 3, cutoff 0.02; the matching FIR order is 226](../Images/iir_avarEquiFIReg2.png)

![Example 3: IIR filter of order 5, cutoff 0.02; the matching FIR order is 352](../Images/iir_avarEquiFIReg3.png)

![AVAR of the error for FIR orders 2 (black) and 100 (red)](../Images/iir_avarRelativeDistance.png)

![Relative distance between the AVAR curves of neighbouring FIR orders](../Images/iir_avarRelativeDifference.png)

## 4. How it was checked

1. The curves of each `.fig` file were read and compared with those of the script, run hidden in MATLAB R2025b.
2. Where the present script gives another figure, the settings of commit 5c80a17 (2024-01-19) were put into a temporary copy, and that was compared.
3. The two studies with 500 repeats were compared at the time steps that the figures show, with the same random numbers. The new IIR figures come from the full run.
4. In the new `fir_type1AreaOfAVARplusSignalEg2`, only the area curve and the signal of the best order differ from the old figure; the other curves are equal.

**Not checked by code:** the `.eps` files, the two block diagrams, and labels, colors and axis limits.

## 5. The settings of January 2024

For `script_AVAR_analyzeRWinFIRfilter`:

```matlab
number_of_iterations = 500;
list_of_fir_filter_orders = [(1:4), (6:2:16), (24:8:48), 50, (56:8:96), (100:32:1000)]';
list_of_normalized_cutoff_frequencies = [(0.02:0.02:0.1), (0.2:0.2:0.8)];
number_of_time_steps = 2^19;
target_points = [round(number_of_time_steps/3), round(2*number_of_time_steps/3), number_of_time_steps];
random_walk_coefficient = 0.02;
```

The area curves beside the signals used `calculated_AVAR` instead of `estimated_AVAR`; the marked orders were 3, 80 and 550 (cutoff 0.02), and 3, 40 and 550 (cutoff 0.1; now 3, 32 and 550).

For `script_AVAR_analyzeRWinIIRfilter`: the same `target_points` and list of cutoffs, the rest as now.

## Tests for the user

(none)

## Open questions

### Question list

(none)

## Change log

- 2026-12-25 12:12 AM, Claude: page written (W010).
- 2026-12-25, Sean, about 12:18 AM: Q008 (make the three figures with wrong values again?) answered A, with the settings of January 2024; Q009 (which definition of the matching FIR filter do the papers use?) answered A, the AVAR of the error. Both came up in the check of the figures.
- 2026-12-25, Claude: nine figures made again (W011).

## Sources

- The scripts in `Functions/` and their git history, commits 9e6b8d2 (2024-01-03) to 505e8eb (2026-12-24). The old figures are in git history, up to commit 505e8eb.
