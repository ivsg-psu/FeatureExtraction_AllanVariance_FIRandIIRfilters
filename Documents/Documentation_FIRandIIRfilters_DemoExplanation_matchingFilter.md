# Demo: the FIR filter that acts like an IIR filter

**DRAFT, not yet seen by Sean Brennan (2026-12-25).**

*Script `DemoScripts/script_demo_FIRandIIRfilters_matchingFilter.m`; it shows `fcn_AVAR_avarFIR` and `fcn_AVAR_filterButterworth`. Menu option 3 of `script_demo_FIRandIIRfilters`.*

## How to run it

After `script_demo_FIRandIIRfilters` has run once (it sets the path), type:
```
script_demo_FIRandIIRfilters_matchingFilter
```
To open it where the order is chosen, panel 5:
```
demoStartPanel = 5; script_demo_FIRandIIRfilters_matchingFilter
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal: how many past inputs does an FIR filter need? | An empty plot of filter output against time step |
| 2 of 6 | The IIR filter's answer to a single 1 | It rings, and fades to almost nothing after about 20 steps |
| 3 of 6 | The first 8 values, used as the weights of an FIR filter | What lies beyond is left out |
| 4 of 6 (4 steps) | The Allan variance of the error, for p = 3, 7, 11 and 23 | Short filters go wrong at long times first |
| 5 of 6 | How much the curve changes with one more weight | From p = 23 on, less than 0.01 |
| 6 of 6 | The summary: both filters on the same noisy signal | The two outputs lie on each other |

## The idea

An IIR filter uses its own past output, so in theory it never forgets. In practice its answer to a single 1 fades. Cut off after p steps, that answer gives the weights of an FIR filter. The Allan variance of the error says how large p must be: the curve stops changing once the missing part no longer matters.

```matlab
impulseResponse = fcn_AVAR_filterButterworth(3, 0.25, [1; zeros(40,1)]);
filterWeights   = impulseResponse(1:24)';     % order p = 23 has 24 weights
allanVariance   = fcn_AVAR_avarFIR(0.0004, 0.02, 2.^(0:16)', 23, filterWeights, 1/50, 1);
```

The papers and the study scripts use the same rule: the Allan variance of the **error**, and a change below 0.01.

## The last panel

![The last panel of the demo: the output of the IIR filter and of the FIR filter of order 23 lie on each other](../Images/DemoExplanation_matchingFilter_lastPanel.png)

## Try this

- Change `iirCutoff` to 0.1 and `largestFIROrder` to 120: the filter rings for longer, and p grows to 55.

## Where it is tested

`Functions/script_test_fcn_AVAR_avarFIR.m`. The full study is `Functions/script_AVAR_demoAVAREquivalentFIR2IIR.m`.
