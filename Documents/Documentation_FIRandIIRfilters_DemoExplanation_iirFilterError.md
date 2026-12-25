# Demo: the best cutoff of an IIR filter

**DRAFT, not yet seen by Sean Brennan (2026-12-25).**

*Script `DemoScripts/script_demo_FIRandIIRfilters_iirFilterError.m`; it shows `fcn_AVAR_filterButterworth` and `fcn_AVAR_favar`. Menu option 2 of `script_demo_FIRandIIRfilters`.*

## How to run it

After `script_demo_FIRandIIRfilters` has run once (it sets the path), type:
```
script_demo_FIRandIIRfilters_iirFilterError
```
To open it at the Allan variance curves, panel 6:
```
demoStartPanel = 6; script_demo_FIRandIIRfilters_iirFilterError
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 8 | The goal: which cutoff frequency is best? | An empty plot of amplitude against time |
| 2 of 8 | The setup: the true signal (black) and the measurement (grey dots) | 40 s of a 44-minute signal |
| 3 of 8 | Cutoff 0.4 | Too high: much of the noise passes |
| 4 of 8 | Cutoff 0.002 | Too low: the output is late and misses the changes |
| 5 of 8 | Cutoff 0.015 | The output follows the signal, with little noise |
| 6 of 8 | The Allan variance of the error, for the three filters | Noise is high on the left, a late output in the middle |
| 7 of 8 | The area under that curve, for 14 cutoffs | One lowest point, at cutoff 0.015 |
| 8 of 8 | The summary: area and mean squared error together | Both are lowest at cutoff 0.015 |

## The idea

A Butterworth filter keeps what lies below its cutoff frequency. A high cutoff lets noise through; a low one also removes quick changes of the signal, and its output is late. Here the Allan variance is estimated from the error itself.

```matlab
filteredSignal = fcn_AVAR_filterButterworth(3, 0.015, noisySignal);
filterError    = trueSignal - filteredSignal;
allanVariance  = fcn_AVAR_favar([filterError; 0], 2.^(0:14)');
```

Cutoffs are normalized: 1 is half the sampling frequency. At 50 Hz, 0.015 is 0.375 Hz.

## The last panel

![The last panel of the demo: the area under the Allan variance and the mean squared error over the cutoff frequency; both are lowest at 0.015](../Images/DemoExplanation_iirFilterError_lastPanel.png)

## Try this

- Change `filterOrder` to 1: the best cutoff is about half as high, 0.007.
- Change `powerSpectralDensity` to 0.004, ten times the noise: the best cutoff falls to 0.005.

## Where it is tested

`Functions/script_test_fcn_AVAR_filterButterworth.m` and `Functions/script_test_fcn_AVAR_favar.m`. The full study is `Functions/script_AVAR_analyzeRWinIIRfilter.m`.
