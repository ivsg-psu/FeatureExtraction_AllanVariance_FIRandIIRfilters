# FeatureExtraction_AllanVariance_FIRandIIRfilters

<!-- PROJECT LOGO -->
<p align="center">
  <img src="./Images/iir_effectOfOrder.png" alt="Allan variance of a noisy signal before and after IIR filters of order 2 to 95" width="500">
  <br>
  <em>Fig. 1 - Allan variance of a noisy signal (black) and of the same kind of signal after low-pass IIR filters of order M = 2 to 95.</em>
</p>

This repo uses the Allan variance to study digital filters. It shows how the order and the cutoff frequency of FIR and IIR filters change the noise that is left in a signal, and how to pick an FIR filter that behaves like a given IIR filter.

***

<!-- TABLE OF CONTENTS -->
## Table of Contents

1. [About the Project](#about-the-project)
2. [Getting Started](#getting-started)
   * [Installation](#installation)
3. [Repo Structure](#repo-structure)
   * [Directories](#directories)
   * [Dependencies](#dependencies)
4. [Functions](#functions)
   * [Core Functions](#core-functions)
   * [Basic Support Functions](#basic-support-functions)
5. [Usage](#usage)
   * [Demos](#demos)
   * [Study Scripts](#study-scripts)
   * [Tests](#tests)
6. [Known Limits](#known-limits)
7. [License](#license)
8. [Release Notes](#release-notes)
9. [Contact](#contact)

***

<!-- ABOUT THE PROJECT -->
## About the Project

A filter that removes noise also delays and smooths the signal. Too little filtering leaves noise in; too much filtering loses the signal. The mean squared error (MSE) can show the best setting, but only when the true signal is known.

The Allan variance (AVAR) looks at how much the average of a signal changes from one stretch of time to the next, for short stretches and long ones. The scripts here compare what AVAR says about a filter with what MSE says, on simulated signals where the truth is known.

<p align="center">
  <img src="./Images/fir_SystemRep.svg" alt="Block diagram: a reference input plus noise goes into an FIR filter" width="600">
  <br>
  <em>Fig. 2 - The system studied: a reference signal r(k) plus noise v(k) gives the filter input u(k).</em>
</p>

* Inputs, all simulated:
  * a random walk with white noise added, or a constant with both added
  * the noise is set by a power spectral density [unit^2 s] and a random walk coefficient [unit/sqrt(s)]
* Results, as figures:
  * AVAR of the filter's input, output and error
  * MSE and the area under the AVAR curve, for many filter orders and cutoff frequencies
  * the FIR filter order at which the AVAR curve matches the one of an IIR (Butterworth) filter

[Back to top](#featureextraction_allanvariance_firandiirfilters)

***

<!-- GETTING STARTED -->
## Getting Started

### Installation

1. Install MATLAB R2025b or later, with the Signal Processing Toolbox and the Statistics and Machine Learning Toolbox.

2. Clone the repo:

   ```sh
   git clone https://github.com/ivsg-psu/FeatureExtraction_AllanVariance_FIRandIIRfilters
   ```

3. In MATLAB, run the main script in the root of the folder:

   ```matlab
   script_demo_FIRandIIRfilters
   ```

   It installs the libraries this repo needs into a folder `Utilities` (the first time, this needs an internet connection), puts all folders on the MATLAB path, and opens a menu of demos. Run it once in each MATLAB session, also before the study scripts and the tests.

4. Confirm it works: click a demo in the menu (or type its number). It plays as panels, with buttons along the bottom to step back and forward, pause, change speed, and close.

**Note:** the study scripts (`script_AVAR_...`) start with `clear all`, `close all` and `clc`. Save your own work in MATLAB before running one.

[Back to top](#featureextraction_allanvariance_firandiirfilters)

***

<!-- STRUCTURE OF THE REPO -->
## Repo Structure

### Directories

* `/Archive`: old copies of functions that now come from a library. Not on the MATLAB path.
* `/DemoScripts`: short demos, run from the menu of `script_demo_FIRandIIRfilters`.
* `/Functions`: all functions, their test scripts, and the study scripts.
* `/Images`: the figures, as `.fig` (opens in MATLAB) and `.eps` (for papers), and the pictures used in the documents.
* `/Data`: no data; all signals are simulated.
* `/Documents`: an explanation of each demo, the check of the figures, and records of the work on this repo.
* `/Installer`: the function that downloads the libraries listed in `dependencies.json`. It is a copy from [DebugTools](https://github.com/ivsg-psu/Errata_Tutorials_DebugTools).
* `/Utilities`: made by the installer, one folder per library. Not part of the repo.

### Dependencies

Listed in `dependencies.json`; `script_demo_FIRandIIRfilters` installs them:

* [AllanVarianceClassLibrary](https://github.com/ivsg-psu/FeatureExtraction_AllanVariance_AllanVarianceClassLibrary), release `AVAR_2026_12_25` or later: the Allan variance of a signal (`fcn_AVAR_favar`), its confidence curves, and the formulas for white noise and a random walk.
* [DebugTools](https://github.com/ivsg-psu/Errata_Tutorials_DebugTools): used by the installer and by the library above.

[Back to top](#featureextraction_allanvariance_firandiirfilters)

***

<!-- FUNCTION DEFINITIONS -->
## Functions

Type `help` and the function's name in MATLAB to see its inputs and outputs, for example `help fcn_AVAR_favar`.

### Core Functions

Functions marked *library* come from AllanVarianceClassLibrary.

| Function | What it does |
|---|---|
| `fcn_AVAR_favar` (*library*) | Allan variance of a signal, with a fast method for intervals of 1, 2, 4, 8 ... samples |
| `fcn_AVAR_avarFIR` | Allan variance of the output or the error of an FIR filter, calculated from its weights without simulation |
| `fcn_AVAR_filterButterworth` | Filters a signal with a Butterworth (IIR) filter; stays accurate at high orders |
| `fcn_AVAR_mseMA` | Mean squared error of a moving average filter, calculated |
| `fcn_AVAR_avarEmpiricalConfidenceCurves` (*library*) | Allan variance of a signal with its lower and upper confidence curves |

### Basic Support Functions

| Function | What it does |
|---|---|
| `fcn_AVAR_generateWhiteNoise` | Simulates white noise |
| `fcn_AVAR_generateRandomWalk` | Simulates a random walk |
| `fcn_AVAR_avarWhiteNoise` (*library*) | Allan variance of white noise, from its formula |
| `fcn_AVAR_avarRandomWalk` (*library*) | Allan variance of a random walk, from its formula |
| `fcn_AVAR_RDeltaWhiteNoise` | Autocorrelation used by `fcn_AVAR_avarFIR`, for white noise |
| `fcn_AVAR_RDeltaRandomWalk` | Autocorrelation used by `fcn_AVAR_avarFIR`, for a random walk |
| `fcn_AVAR_empiricalDOFofAVARofNoise` (*library*) | Degrees of freedom of an Allan variance estimate, used for the confidence curves |
| `fcn_AVAR_checkInputsToFunctions` (*library*) | Checks the inputs of the other functions |
| `fcn_FIRandIIRfilters_demoPanels` | Plays a demo as panels, with buttons to step through it |
| `fcn_FIRandIIRfilters_demoMenu` | The menu of demos |
| `fcn_FIRandIIRfilters_demoIcon` | Draws the icons on the buttons of the two functions above |

[Back to top](#featureextraction_allanvariance_firandiirfilters)

***

<!-- USAGE EXAMPLES -->
## Usage

The Allan variance of white noise, in four lines:

```matlab
whiteNoise    = randn(2^14,1);            % the signal
intervals     = 2.^(0:11)';               % 1, 2, 4, ... samples
allanVariance = fcn_AVAR_favar([whiteNoise; 0], intervals);
loglog(intervals, allanVariance)
```

The function wants 2^p+1 points and does not use the last one, so a zero is added at the end.

### Demos

The menu of `script_demo_FIRandIIRfilters` runs these. Each takes under a minute, and each has a page that explains it.

| Demo | What it shows |
|---|---|
| [firFilterError](Documents/Documentation_FIRandIIRfilters_DemoExplanation_firFilterError.md) | How much FIR filtering is enough |
| [iirFilterError](Documents/Documentation_FIRandIIRfilters_DemoExplanation_iirFilterError.md) | The best cutoff frequency of an IIR filter |
| [matchingFilter](Documents/Documentation_FIRandIIRfilters_DemoExplanation_matchingFilter.md) | The FIR filter that acts like a given IIR filter |

### Study Scripts

These made the figures in `/Images`. Start with the first two. The scripts marked *long* repeat a simulation hundreds of times; lower `number_of_iterations` near the top for a quick look.

| Script | What it shows |
|---|---|
| `script_AVAR_demonstrateAVAROfFIR` | An FIR filter in time, and AVAR of its input and output |
| `script_AVAR_demonstrateAVAROfIIR` | The same for an IIR filter (*long*) |
| `script_AVAR_effectOfFIROrder` | How FIR order changes the AVAR of the output. `flagUseBandPass` at the top picks a low-pass or a band-pass filter |
| `script_AVAR_effectOfFIRNormalizedFreq` | How FIR cutoff frequency changes it, with the same setting |
| `script_AVAR_effectOfIIROrder` | How IIR order changes the AVAR of the output (Fig. 1) |
| `script_AVAR_effectOfIIRNormalizedFreq` | How IIR cutoff frequency changes it |
| `script_AVAR_analyzeRWinFIRfilter` | MSE and AVAR of the error, FIR filter, random walk as the true signal |
| `script_AVAR_analyzeRWinFIRfilter_EG` | A second example of the same, with more white noise |
| `script_AVAR_analyzeCONSTANTinFIRfilter` | The same with a constant as the true signal (*long*, needs about 2 GB of memory) |
| `script_AVAR_analyzeRWinIIRfilter` | MSE and AVAR of the error, IIR filter (*long*) |
| `script_AVAR_findAVAREquiFIR2IIR` | How the AVAR curve settles as an FIR copy of an IIR filter gets longer |
| `script_AVAR_findAVAREquiFIR2IIR_MSE` | The same question, answered with the difference of the two outputs |
| `script_AVAR_findAVAREquiFIR2IIR_new` | Both answers in one figure (*long*) |
| `script_AVAR_effectOfIIROnAVAREquiFIRfilter` | The matching FIR order for three IIR filters |
| `script_AVAR_demoAVAREquivalentFIR2IIR` | Finds the matching FIR filter and compares the two in time |

### Tests

Each function in `/Functions` has a test script beside it, named `script_test_` and the function's name. For example:

```matlab
script_test_fcn_AVAR_avarFIR
```

A test that ends without an error has passed. Problems that are known but not fixed yet are listed at the end of the test scripts, under "Fail conditions".

[Back to top](#featureextraction_allanvariance_firandiirfilters)

***

## Known Limits

* Some figures in `/Images` were made with other settings than the scripts have now. `Documents/Documentation_FIRandIIRfilters_figureCheck.md` lists the script and the settings of each figure.
* The formulas treat a random walk as continuous. For sampled data they are too low at very short intervals: by a third at 1 sample, by about 3 percent at 4 samples, by less than 1 percent from 8 samples on.
* Give `fcn_AVAR_favar` 2^p+1 points. With another number of points it cuts the data, and it also replaces your list of intervals with its own.

[Back to top](#featureextraction_allanvariance_firandiirfilters)

***

<!-- LICENSE -->
## License

Distributed under the MIT License. See `LICENSE` for more information.

***

## Release Notes

No release yet. The changes since the first version are in the revision history of `script_demo_FIRandIIRfilters.m`.

***

<!-- CONTACT -->
## Contact

Sean Brennan - sbrennan@psu.edu

The functions and study scripts were written by Satya Prasad.

Project Link: [https://github.com/ivsg-psu/FeatureExtraction_AllanVariance_FIRandIIRfilters](https://github.com/ivsg-psu/FeatureExtraction_AllanVariance_FIRandIIRfilters)

[Back to top](#featureextraction_allanvariance_firandiirfilters)
