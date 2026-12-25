# Check of the saved figures against their scripts

**Status:** checked 2026-12-25 by Claude (W010). Two questions wait for Sean (Q008, Q009).

## Review now

1. Section 2: three saved figures hold wrong values. Q008 asks whether to make them again.
2. Section 3: six figures use an older definition of the matching FIR filter. Q009 asks which definition the papers use.

## 1. Result for each figure

Every one of the 21 `.fig` files in `Images/` was compared, number by number, with what its script gives. The random seed is fixed, so "equal" means equal to rounding error (less than 1 part in 10^9 of the curve's maximum).

| Figure | Script | Present script gives it? | With the settings of January 2024 |
|---|---|---|---|
| `fir_effectOfOrder` | `script_AVAR_effectOfFIROrder` | yes, with `flagUseBandPass = false` | |
| `fir_effectOfNormalizedFreq` | `script_AVAR_effectOfFIRNormalizedFreq` | yes, with `flagUseBandPass = false` | |
| `fir_type1InOutAVAR` | `script_AVAR_demonstrateAVAROfFIR` | yes | |
| `fir_type1CompareOutAVAR` | `script_AVAR_demonstrateAVAROfFIR` | yes (two legend names changed) | |
| `iir_effectOfNormalizedFreq` | `script_AVAR_effectOfIIRNormalizedFreq` | yes | |
| `iir_InOutDemo` | `script_AVAR_demonstrateAVAROfIIR` | yes | |
| `iir_type1InOutAVAR` | `script_AVAR_demonstrateAVAROfIIR` | yes | |
| `fir_InOutDemo` | `script_AVAR_demonstrateAVAROfFIR` | no: it now shows the start of the signal too | equal |
| `fir_type1ConstantMSE` | `script_AVAR_analyzeRWinFIRfilter` | no: other noise, 1 repeat, other cutoffs | equal |
| `fir_type1AreaOfAVARvsMSE` | `script_AVAR_analyzeRWinFIRfilter` | no: same reason | equal |
| `fir_type1AreaOfAVARplusSignal` | `script_AVAR_analyzeRWinFIRfilter` | no: same reason | equal |
| `fir_type1AreaOfAVARplusSignalEg2` | `script_AVAR_analyzeRWinFIRfilter` | no: same reason | equal, but **wrong** (section 2.1) |
| `fir_type1AreaOfAVARplusSignalEg3` | `script_AVAR_analyzeRWinFIRfilter_EG` | no: AVAR is now estimated, order 548 instead of 550 | equal |
| `iir_type1ConstantMSE` | `script_AVAR_analyzeRWinIIRfilter` | no: other cutoffs and time steps | equal up to order 8, **wrong** at order 10 (section 2.2) |
| `iir_type1AreaOfAVARvsMSE` | `script_AVAR_analyzeRWinIIRfilter` | no: same reason | same as the line above |
| `iir_avarRelativeDistance` | `script_AVAR_findAVAREquiFIR2IIR` | no: AVAR of the error (section 3) | equal |
| `iir_avarRelativeDifference` | `script_AVAR_findAVAREquiFIR2IIR` | no: same reason | equal |
| `iir_avarEquiFIR` | `script_AVAR_effectOfIIROnAVAREquiFIRfilter` | no: same reason | equal |
| `iir_avarEquiFIReg1`, `eg2`, `eg3` | `script_AVAR_demoAVAREquivalentFIR2IIR` | no: same reason | equal |

So 7 figures come from the present scripts and 14 only from the older settings.

## 2. Figures with wrong values

### 2.1 `fir_type1AreaOfAVARplusSignalEg2`, left panel

The curve is labelled as cutoff 0.1, but it mixes two cutoffs: half of each sum was taken from cutoff 0.02. The saved curve is up to 35 percent too low, and its lowest point is at order 40. For cutoff 0.1 alone the lowest point is at order 32. The right panel (signals) is correct, but it shows order 40 as the best one.

The present script no longer has this slip, and it uses order 32.

![Area of AVAR over filter order: the saved curve lies below the correct one from order 10 on](../Images/check_firAreaEg2.png)

### 2.2 `iir_type1ConstantMSE` and `iir_type1AreaOfAVARvsMSE`, cutoff 0.02

The old way of filtering loses accuracy at high orders (B001). In these figures only the last point of the lowest cutoff is visibly wrong: at order 10 the MSE is up to 9 percent off, and the area under the AVAR curve about 3 percent. At order 9 the MSE is off by less than 0.1 percent, and at lower orders much less. The conclusion of the figures does not change: the error still grows with the order.

![MSE over filter order: saved and accurate values agree up to order 9 and differ at order 10](../Images/check_iirMSE_cutoff002.png)

## 3. The definition of the matching FIR filter changed

In January 2024 the matching ("AVAR-equivalent") FIR order was found from the AVAR of the filter's **output**. Since 2026-12-14 the scripts use the AVAR of the **error** (true signal minus output). Both are sound, but they give different orders:

| IIR filter | From the output (saved figures) | From the error (present scripts) |
|---|---|---|
| order 3, cutoff 0.25 | 17 | 23 |
| order 3, cutoff 0.02 | 118 | 226 |
| order 5, cutoff 0.02 | 182 | 352 |

(The order at which one more weight changes the AVAR curve by a relative distance below 0.01.)

A paper that shows the saved figures and quotes orders from the present scripts would contradict itself.

Also, in `iir_avarEquiFIR` and `iir_avarEquiFIReg1` to `eg3`, the thick grey curve labelled "IIR" is the lower confidence bound, not the estimate itself.

## 4. How it was checked

1. The curves of each `.fig` file were read and compared with those of the script, run hidden in MATLAB R2025b.
2. Where the present script gives another figure, the settings of commit 5c80a17 (2024-01-19) were put into a temporary copy, and that was compared.
3. The two studies with 500 repeats were calculated only at the time steps that the figures show, with the same random numbers. This gives the same values in about a minute instead of hours.
4. In the IIR figures of section 2.2, the small differences at orders 7 to 10 come from rounding in the old filter; they cannot be reproduced exactly.

**Not checked:** the `.eps` files (each was committed together with its `.fig`), the two block diagrams, and labels, colors and axis limits.

## Tests for the user

(none)

## Open questions

### Question list

- **Q008.** Should Claude make the three figures with wrong values again: `fir_type1AreaOfAVARplusSignalEg2`, `iir_type1ConstantMSE` and `iir_type1AreaOfAVARvsMSE`?
  (A) Yes, with the settings of January 2024 and the errors corrected, so they fit the other saved figures. *Recommended*
  (B) Yes, with the settings of the present scripts; the other FIR and IIR error figures are then made again too, so that they fit.
  (C) No: they stay, and this page keeps the warning.

- **Q009.** Which definition of the matching FIR filter do the papers use?
  (A) The AVAR of the error, as in the present scripts: Claude makes the six figures of section 3 again. *Recommended*
  (B) The AVAR of the output, as in the saved figures: Claude sets the scripts back to it.
  (C) Both: a switch at the top of each script, and a figure for each.

## Change log

- 2026-12-25 12:12 AM, Claude: page written (W010).

## Sources

- The scripts in `Functions/` and their git history, commits 9e6b8d2 (2024-01-03) to 505e8eb (2026-12-24).
