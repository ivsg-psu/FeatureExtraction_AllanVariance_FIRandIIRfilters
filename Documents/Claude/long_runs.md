# Long runs: one row per run over 5 minutes

*Read this before starting a long simulation. A run whose code, settings and inputs have not changed since its row is not repeated. (Sean, 2026-12-25, through the Kit: "avoid repeated testing on some of the very lengthy simulation tests".) All times are Eastern. All scripts use `rng('default')`, so the same settings give the same numbers.*

| Script | Commit | Settings | Start and end | Results | What it showed |
|---|---|---|---|---|---|
| `script_AVAR_analyzeRWinIIRfilter.m` | 505e8eb, the script unchanged since | January 2024: 500 repeats, cutoffs 0.02 to 0.1 by 0.02 and 0.2 to 0.8 by 0.2, 2^19 time steps, shown at steps N/3, 2N/3 and N | 2026-12-25, about 12:23 AM to 12:32 AM (9 min) | `Images/iir_type1ConstantMSE.fig` and `Images/iir_type1AreaOfAVARvsMSE.fig` (the curves are in the files) | Equal to the figures of January 2024 up to order 8; at order 10 and cutoff 0.02 the old values were up to 9 percent off (B001) |

## Estimates of runs not started

| Script | Estimate | Why not started |
|---|---|---|
| (none yet) | | |
