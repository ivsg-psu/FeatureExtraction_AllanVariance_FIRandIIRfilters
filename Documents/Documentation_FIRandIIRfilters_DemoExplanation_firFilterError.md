# Demo: how much FIR filtering is enough

**DRAFT, not yet seen by Sean Brennan (2026-12-25).**

*Script `DemoScripts/script_demo_FIRandIIRfilters_firFilterError.m`; it shows `fcn_AVAR_avarFIR`. Menu option 1 of `script_demo_FIRandIIRfilters`.*

## How to run it

After `script_demo_FIRandIIRfilters` has run once (it sets the path), type:
```
script_demo_FIRandIIRfilters_firFilterError
```
To open it at the Allan variance curves, panel 6:
```
demoStartPanel = 6; script_demo_FIRandIIRfilters_firFilterError
```
It calculates for about 10 s before the figure opens.

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 8 | The goal: how long should a filter be? | An empty plot of amplitude against time |
| 2 of 8 | The setup: the true signal (black) and the measurement (grey dots) | 40 s of a 44-minute signal |
| 3 of 8 | Order 3 | Too little: much of the noise is left |
| 4 of 8 | Order 548 | Too much: the output rises about 5 s late |
| 5 of 8 | Order 80 | The output follows the signal, with little noise |
| 6 of 8 | The Allan variance of the error, for the three filters | Noise is high on the left, delay in the middle; order 80 avoids both |
| 7 of 8 | The area under that curve, for 21 filter orders | One lowest point, at order 80 |
| 8 of 8 | The summary: area and mean squared error together | Both are lowest at order 80 |

## The idea

A longer filter averages over more samples, so it removes more noise, but its output is later. The mean squared error finds the best balance, if the true signal is known. The Allan variance of the error can be calculated from three things: the size of the noise, how fast the signal wanders, and the filter's weights. The area under its curve is lowest for the same filter.

```matlab
filterWeights = fir1(80, 0.02);
allanVariance = fcn_AVAR_avarFIR(0.0004, 0.02, 2.^(0:14)', 80, filterWeights, 1/50, 1);
areaOfAVAR    = 0.5*sum(allanVariance(1:end-1)+allanVariance(2:end));
```

## The last panel

![The last panel of the demo: the area under the Allan variance and the mean squared error over the filter order; both are lowest at order 80](../Images/DemoExplanation_firFilterError_lastPanel.png)

## Try this

- Change `cutoffFrequency` to 0.1: the best order falls to 32.
- Change `randomWalkCoefficient` to 0.002: the signal wanders less, so a longer filter is best, order 132.

## Where it is tested

`Functions/script_test_fcn_AVAR_avarFIR.m`. The full study is `Functions/script_AVAR_analyzeRWinFIRfilter.m`.
