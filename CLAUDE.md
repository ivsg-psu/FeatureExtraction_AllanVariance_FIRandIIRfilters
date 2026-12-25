# FIRandIIRfilters   (project code FILTR)
<!-- Kit v0.9 (DRAFT), roles per KIT-D029. Made from Claude_BrennanStarterKit profiles: core, matlab on 2026-12-24. Fill in every <...>; delete sections that don't apply. Keep under ~100 lines: this file loads in every session in this repo. -->

**Owner: Sean Brennan (sbrennan@psu.edu)**   <!-- The repo owner (KIT-D029): reviews and merges into main (in branch mode Claude makes its own claude/ branches, KIT-D053; in owner-commits mode the owner makes them), approves exceptions, deletions and copies between repos. Skills say "the repo owner" and mean this person. -->

**Session marker: 🌊 FIRandIIRfilters**   <!-- One icon per project, from the list in the kit README; no two projects share one (KIT-D022). Every message starts with it, then the time. A second session on this project at the same time adds its role: 🌊 FIRandIIRfilters·UI. -->

**This file and `Documents/Claude/` are this project's rules and record.** Nothing else holds project rules (no copies in a Claude app project, no stray how-we-work files). If another document disagrees with this one, say so to the user.

## Never open   <!-- KIT-D042. Files and folders Claude must never read, search, copy or check, even when asked indirectly. Each line here ALSO gets deny rules in .claude/settings.json, so Claude Code enforces it: "Read(/<path>)", "Edit(/<path>)" and "Bash(*<distinctive part of the name>*)" (a single leading / means "from the repo root"; use /<folder>/** for a whole folder). Never "//C:/...": with the colon it matches nothing (sandbox test 2026-12-07). The Read rule stops Claude's file tools and cat; only the Bash rule stops Windows type and Get-Content; the rule in the global CLAUDE.md covers everything else (scripts, MATLAB, wildcard names). Delete this section only if the repo has no such files. -->
- (none: Sean Brennan, 2026-12-24)

## Git
- GitHub: ivsg-psu/FeatureExtraction_AllanVariance_FIRandIIRfilters
- **Git mode: branch mode**   <!-- "branch mode" (default: Claude commits and pushes only claude/… branches; the repo owner merges into main) or "owner commits" (opt-out: Claude never commits). The two modes differ in .claude/settings.json. To switch modes, the repo owner runs the kit's update_repo_kit.ps1 -GitMode branch (or owner): it changes this line and the settings together, keeping the repo's own rules. Details: skill git-workflow. -->
- File sizes: under 20 MB may be committed; over 20 MB goes to `LargeData/` (never committed) unless the repo owner approves an exception, recorded in `Documents/Claude/style_exceptions.md` (KIT-D030). (GitHub warns at 50 MB and refuses 100 MB.) No `LargeData/` folder yet. Three tracked `.fig` files in `Images/` over 20 MB are approved exceptions (D005, `Documents/Claude/style_exceptions.md`).

## Purpose
MATLAB scripts and functions that use Allan variance (AVAR) to study FIR and IIR low-pass filters: how filter order and cutoff frequency change the AVAR of the output and of the error, how that compares with mean squared error (MSE), and which FIR order is "AVAR-equivalent" to a given IIR (Butterworth) filter. The input is simulated: a random walk or a constant, corrupted by noise. (from the Purpose lines of `Functions/script_AVAR_*.m`)
Written by Satya Prasad, 2021 to 2024 (from the file headers); some figures are labelled "Plots for MECC" (from Functions/script_AVAR_analyzeRWinFIRfilter.m:374). Used by Sean's group for papers on Allan variance (D009).
State: needs AllanVarianceClassLibrary (release AVAR_2026_12_25b) and DebugTools, installed into `Utilities/` by the demo script. All 10 test scripts pass (2026-12-25, R2025b). All 15 study scripts run without error: 12 in full as they are; `script_AVAR_analyzeRWinIIRfilter.m` in full with the settings of January 2024; `script_AVAR_analyzeCONSTANTinFIRfilter.m` and `script_AVAR_findAVAREquiFIR2IIR_new.m` with 2 repeats, and all repeats by a short calculation (`Documents/Documentation_FIRandIIRfilters_studyResults.md`, W014).

## Start here
- State: `Documents/Claude/handoff.md`, `work_queue.md`, `decisions.md` (the kit's start-up hook, installed on each computer, shows Claude the top of the handoff and the open work at session start).
- Paths on this computer (where this repo is, Claude's work folder `Project_FIRandIIRfilters`, git, MATLAB version): `CLAUDE.local.md`, one per computer, not committed. If it is missing, ask the user and create it from the kit's template.
- Design and reference docs: `Documents/Documentation_FIRandIIRfilters_<topic>.md`.
- Using the Claude app instead of Claude Code: paste `Documents/Claude/claude_app_project_instructions.md` into the app project's instructions.

## Commands
- Demo: `script_demo_FIRandIIRfilters` at the repo root. It installs the libraries, sets the path and opens the demo menu; run it first in every MATLAB session, also before study scripts and tests. Hidden: `setenv('MATLABFLAG_FIRANDIIRFILTERS_DEMO_MENU_RESPONSES','1|2|3|q')` plays all three demos.
- Study scripts: `Functions/script_AVAR_*.m`, each on its own. `script_AVAR_demonstrateAVAROfFIR.m` and `script_AVAR_demonstrateAVAROfIIR.m` introduce the two filter types (from their Purpose lines). Before a long one, read `Documents/Claude/long_runs.md`.
- Shortest scripts, by their loops (not timed): `script_AVAR_effectOf*Order.m` and `script_AVAR_effectOf*NormalizedFreq.m`, one signal per curve.
- Tests: one `Functions/script_test_fcn_*.m` per function, 10 in all: the 7 `fcn_AVAR_` ones take a few seconds together, the 3 of the demo menu and player about 2.5 minutes. There is no single command for all of them; run each by name, after the demo script has set the path.
- Rebuild or batch command: none; the scripts only draw figures, they save nothing.
- Toolboxes: Signal Processing (`fir1`, `butter`), Statistics and Machine Learning (`normrnd`, `icdf`) (from the calls in `Functions/`).

## Layout (only what differs from the profile's standard)
- `Functions/`: 7 functions `fcn_AVAR_*` and 3 `fcn_FIRandIIRfilters_demo*` (the template's, renamed), with their test scripts, and 15 study scripts `script_AVAR_*` (from the file list).
- `DemoScripts/`: three short demos; one explanation page each in `Documents/`.
- `Archive/`: old copies of functions that now come from the library. Never on the path (D013).
- `Images/`: figures as `.eps` and `.fig` pairs, two system diagrams as `.eps` and `.svg`; `fir_*` and `iir_*` by filter type (from the file list).
- `Data/`: no data; all signals are simulated (from Data/README_DATA.md).

## Single sources ("one list in one place")
- Dependencies: `dependencies.json`. Demos in the menu: `demoList` in `script_demo_FIRandIIRfilters.m`.
- Input types and their checks: the library's `fcn_AVAR_checkInputsToFunctions.m`. The functions here repeat its error texts inside `assert`: after a new library release, run the tests.
- Noise and sampling values are NOT in one place: each script sets its own, and they differ between scripts (from Functions/script_AVAR_analyzeRWinFIRfilter.m:39-40 and script_AVAR_analyzeRWinFIRfilter_EG.m:39-40).

## Conventions for this repo
- Units: signal in a generic `unit`; time in s; sampling frequency in Hz; power spectral density in unit^2 s; random walk coefficient in unit/sqrt(s); AVAR in unit^2 (from Functions/fcn_AVAR_avarFIR.m:14-19, 184). No spatial axes.
- Correlation interval = number of samples; correlation time = interval times the sampling interval, in s (from Functions/script_AVAR_analyzeRWinFIRfilter.m:31-32).
- Cutoff frequency is normalized: fc/(fs/2), between 0 and 1 (from Functions/script_AVAR_findAVAREquiFIR2IIR.m:33).
- `fcn_AVAR_favar` takes 2^p+1 points and does not use the last one, so the scripts append a zero: `[signal; 0]` (from the library's fcn_AVAR_favar.m and script_AVAR_demonstrateAVAROfFIR.m:57).

## Related repos
- Change requests to any repo go to the shared folder `%USERPROFILE%\Desktop\Claude\Requests\<that repo>\`, never into that repo (skill `change-requests`, KIT-D052).   <!-- kit line: update_repo_kit.ps1 keeps it current -->
- AllanVarianceClassLibrary: installed into `Utilities/`; six `fcn_AVAR_*` functions used here come from it. Never fix a library function here: send a request. The seven `fcn_AVAR_*` functions in `Functions/` are not in the library, so they are this repo's to fix (compared 2026-12-25, W009).
- Errata_Tutorials_DebugTools: installed with it; no code here calls it.
- Errata_MATLAB_Templates: the source of the demo script, installer and demo functions (template v1.10).
- FAVAR, MAFilter: sibling repos on the same subject (not read from here).
- FeatureExtraction_DataClean_BreakDataIntoLaps: this repo began as a copy of it; its code was removed in commit 269db7a (from git log).

## Glossary
- AVAR: Allan variance. FAVAR: the fast, recursive way to compute it, for intervals 1, 2, 4, 8 … (from the library's fcn_AVAR_favar.m).
- MSE: mean squared error. MA: moving average (from Functions/fcn_AVAR_mseMA.m).
- Area of AVAR: the sum over neighbouring correlation intervals of the mean of their two AVAR values (from Functions/script_AVAR_analyzeRWinFIRfilter.m:152).
- AVAR-equivalent FIR: the IIR impulse response cut at order p, with p large enough that the AVAR curve stops changing (from Functions/script_AVAR_demoAVAREquivalentFIR2IIR.m:147-180).
- `p`: FIR filter order in figure labels, but log2 of the signal length in the code. `M`: IIR filter order (from Functions/script_AVAR_demoAVAREquivalentFIR2IIR.m:26, 96, 118).
- `noise_model`: 0 AVAR of the output, 1 error with a random walk as true input, 2 error with a constant as true input (from Functions/fcn_AVAR_avarFIR.m:20-23).

## Gotchas
- Files changed by running: `script_demo_FIRandIIRfilters` downloads into `Utilities/`, may update `Installer/fcn_DebugTools_autoInstallRepos.m`, and the menu writes `Data/answersSoFar_*.mat` (git-ignored). The study scripts save nothing; the figures in `Images/` were saved by hand or by Claude's helper scripts.
- `Utilities/AVAR_*/CLAUDE.md` holds the library's own rules; they do not apply here.
- Every script starts with `clear all`, `close all`, `clc` (from Functions/script_AVAR_demonstrateAVAROfFIR.m:10-12): never run one in Sean's MATLAB.
- Long runs: `script_AVAR_analyzeCONSTANTinFIRfilter.m` (about 9.6 h, 1.9 GB), `script_AVAR_findAVAREquiFIR2IIR_new.m` (about 25 min), `script_AVAR_analyzeRWinIIRfilter.m` (9 min). Read `Documents/Claude/long_runs.md` first: a short calculation gives the same numbers in minutes.
- High-order IIR filters: use `fcn_AVAR_filterButterworth`, never `[b,a] = butter(...)` with `filter`, which gave Inf from order 50 (B001).
- Saved figures: 13 of the 21 come from the present scripts, 8 from the settings of January 2024. `Documents/Documentation_FIRandIIRfilters_figureCheck.md` lists each one with its settings (W010, W011). The random seed is fixed, so a script and its figure can be compared number by number. The figures go into papers: replace one only with Sean's yes.
- "AVAR-equivalent" FIR order: always from the AVAR of the error (D011): 23, 226 and 352 for the three examples. Texts or figures from before 2026-12-25 may hold the orders from the AVAR of the output: 17, 118 and 182.
- `fcn_AVAR_favar` with a number of points other than 2^p+1 cuts the data; an interval that is too long gives NaN (release AVAR_2026_12_25b, from the Kit's message). No script here does either.
