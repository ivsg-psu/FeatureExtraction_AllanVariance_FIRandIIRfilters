# Long runs: one row per run over 5 minutes

*Read this before starting a long simulation. A run whose code, settings and inputs have not changed since its row is not repeated. (Sean, 2026-12-25, through the Kit: "avoid repeated testing on some of the very lengthy simulation tests".) All times are Eastern. All scripts use `rng('default')`, so the same settings give the same numbers.*

| Script | Commit | Settings | Start and end | Results | What it showed |
|---|---|---|---|---|---|
| `script_AVAR_analyzeRWinIIRfilter.m` | 505e8eb, the script unchanged since | January 2024: 500 repeats, cutoffs 0.02 to 0.1 by 0.02 and 0.2 to 0.8 by 0.2, 2^19 time steps, shown at steps N/3, 2N/3 and N | 2026-12-25, about 12:23 AM to 12:32 AM (9 min) | `Images/iir_type1ConstantMSE.fig` and `Images/iir_type1AreaOfAVARvsMSE.fig` (the curves are in the files) | Equal to the figures of January 2024 up to order 8; at order 10 and cutoff 0.02 the old values were up to 9 percent off (B001) |

## Short calculations that replace a long run

The figures show the mean squared error at three time steps only. A short calculation uses the same random numbers and filters, but works out the output only at those three steps. Checked against the scripts with 2 repeats: the same numbers, to rounding error.

| Script | Full script would take | Short calculation | Results |
|---|---|---|---|
| `script_AVAR_analyzeCONSTANTinFIRfilter.m`, 1000 repeats | about 9.6 h (measured on 2 repeats) | 88 s, 2026-12-25 1:14 AM | `../Documentation_FIRandIIRfilters_studyResults.md`, section 3 |
| `script_AVAR_findAVAREquiFIR2IIR_new.m`, 500 repeats | about 25 min (measured on 2 repeats) | 4 min, FIR orders 1 to 50, 2026-12-25 1:22 AM | the same page, section 4 |

The numbers are in `Project_FIRandIIRfilters\scratch\studyResults\*.mat` (Claude's work folder on PROTOWERPLUS), made by `claudeRun_shortConstant.m` and `claudeRun_shortNew.m` beside that folder.

## Runs under 5 minutes, for the record

| Script | Time | Date |
|---|---|---|
| `script_AVAR_findAVAREquiFIR2IIR_MSE.m` | 3 s | 2026-12-25 |
| `script_AVAR_analyzeRWinFIRfilter_EG.m` | 63 s | 2026-12-25 |
| `script_AVAR_analyzeRWinFIRfilter.m` | 65 s | 2026-12-25 |
