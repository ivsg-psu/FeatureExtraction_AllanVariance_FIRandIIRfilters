# Archive

Old copies of functions that now come from the library AllanVarianceClassLibrary, release `AVAR_2026_12_25` (see `dependencies.json`). They are kept for the record and are not on the MATLAB path: **do not add this folder to the path**, or the old copies hide the library's functions.

| Function (with its test script) | Compared with the library on 2026-12-25 |
|---|---|
| `fcn_AVAR_favar` | equal; the library also gives right values for interval lists that start above 2, where this copy is wrong |
| `fcn_AVAR_avarEmpiricalConfidenceCurves` | equal for white noise and random walk; the library is also right for flicker noise at interval 1 |
| `fcn_AVAR_empiricalDOFofAVARofNoise` | the same |
| `fcn_AVAR_avarWhiteNoise` | equal |
| `fcn_AVAR_avarRandomWalk` | equal |
| `fcn_AVAR_checkInputsToFunctions` | replaced together with the functions that use it |

The functions that the library does not have stay in `Functions/`: `fcn_AVAR_avarFIR`, `fcn_AVAR_RDeltaRandomWalk`, `fcn_AVAR_RDeltaWhiteNoise`, `fcn_AVAR_generateRandomWalk`, `fcn_AVAR_generateWhiteNoise`, `fcn_AVAR_mseMA` and `fcn_AVAR_filterButterworth`.
