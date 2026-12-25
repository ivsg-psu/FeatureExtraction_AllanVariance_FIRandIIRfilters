# Work queue: FIRandIIRfilters   (updated 2026-12-25)
Next IDs: Q010 · S001 · W012 · D010 · T001 · B002 · L001 · R001
<!-- Kit v0.9. The kit's startup hook shows Claude this file from the top down to the Item notes, Finished or Done section, each line cut at about 260 characters: keep the important parts near the top, and every card shown (the start-up text ends with "cut for length" when it is not; long sections go below Item notes). The priorities are cards: skill session-handoff and its cards.md (template, fields, rules; Kit W084). Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
*Accepted by Sean on 2026-12-24 (D002).*
- **G1 The filter results are correct, and each saved figure can be made again from its script.** Done when: tests of the functions pass, and each figure in `Images/` is matched to the script that makes it.
- **G2 A new reader can learn from the README what this repo does and run it.** Done when: the README describes this repo and its steps work on a fresh copy.
- **G3 The Allan variance functions shared with the sibling repos have one home.** Done when: the home repo is named (AllanVarianceClassLibrary, D006) and the copies here are compared with it.

## Names
*Names a cold reader (who knows the user's projects but not this session) would not know.*
- **AVAR**: Allan variance, how much averages of a signal change from one stretch of time to the next.
- **FAVAR**: the fast, recursive way to compute AVAR (`fcn_AVAR_favar.m`); also the name of a sibling repo.
- **FIR, IIR**: the two filter types studied; here the IIR filters are Butterworth filters.
- **AVAR-equivalent FIR**: a shortened copy of an IIR filter whose AVAR curve has stopped changing with length.
- **Band-pass, low-pass**: a filter that keeps a middle range of frequencies, or only the low ones.
- **Shared functions**: the 12 `fcn_AVAR_` functions whose home is AllanVarianceClassLibrary. `fcn_AVAR_filterButterworth` is this repo's own.

## Priorities
*As of: 2026-12-25 00:13*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The saved figures are right, and fit what the papers say
*All 21 figures were compared with their scripts. 7 come from the present scripts, 14 only from the settings of January 2024; 3 of those hold wrong values.*
- **Status:** Waiting
- **Goal:** G1
- **What:** Make again the three figures with wrong values (`fir_type1AreaOfAVARplusSignalEg2`, `iir_type1ConstantMSE`, `iir_type1AreaOfAVARvsMSE`), and settle which definition of the matching FIR filter holds for the six "AVAR-equivalent" figures.
- **Why:** Sean's group uses the figures for papers. The two definitions give different orders (118 or 226 for the same IIR filter).
- **How:** `Documents/Documentation_FIRandIIRfilters_figureCheck.md` holds the result for each figure, two comparison pictures and the settings.
- **Then:** Claude makes the figures; Sean looks at them and merges.
- **Next by:** Sean
- **Next:** Answer Q008 and Q009.
- **Sean's part:** Light: two answers, then a look at the new figures
- **Duration:** Claude 30 min, Sean 10 min
- **Can start:** when Q008 or Q009 is answered
- **Waits on:** Q008, Q009
- **As of:** 2026-12-25 00:13
- **ID:** W011

### #2 The shared functions are corrected in their home and brought back here
*The home repo took the request. Its own copy already has the right flicker formula, and the lost error reasons are fixed on its branch, not released yet.*
- **Status:** Blocked
- **Goal:** G3
- **What:** Request REQ_FIRandIIRfilters_W009, taken there as its W009 on 2026-12-24: the flicker formula (right in its copy), lost error reasons (fixed, not released), a missing check (waits for a list of callers), a header line on sampled data (promised). `fcn_AVAR_avarFIR` and `fcn_AVAR_RDeltaRandomWalk` are not in that repo, so they are this repo's to fix; the wrong header of `fcn_AVAR_avarFIR` is corrected here. The interval-list problem of `fcn_AVAR_favar` (W003) is being tested there.
- **Why:** Other repos use the same functions. No script here uses flicker noise, and all interval lists here start at 1, so results here are not affected.
- **How:** When the receipt says Done, bring the corrected functions here and move the "KNOWN PROBLEM" cases of the tests to their BUG sections.
- **Then:** Claude compares all 12 copies with the home repo's, if Sean allows reading it.
- **Next by:** AllanVarianceClassLibrary
- **Next:** Release the corrected functions and add Done to the receipt.
- **Sean's part:** Unattended: nothing now
- **Duration:** Claude 20 min
- **Can start:** when the receipt says Done
- **Waits on:** AllanVarianceClassLibrary (REQ_FIRandIIRfilters_W009, taken)
- **As of:** 2026-12-25 00:13
- **ID:** W009

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q008**: Should Claude make the three figures with wrong values again: `fir_type1AreaOfAVARplusSignalEg2`, `iir_type1ConstantMSE` and `iir_type1AreaOfAVARvsMSE`? (A) Yes, with the settings of January 2024 and the errors corrected, so they fit the other saved figures. (B) Yes, with the settings of the present scripts; the other FIR and IIR error figures are then made again too. (C) No: they stay, and the figure-check page keeps the warning (W011).
- **Q009**: Which definition of the matching FIR filter do the papers use? (A) The AVAR of the error, as in the present scripts: Claude makes the six "AVAR-equivalent" figures again. (B) The AVAR of the output, as in the saved figures: Claude sets the scripts back to it. (C) Both: a switch at the top of each script, and a figure for each (W011).

### Tests to run
*T-step ranges and the design file they are in.*
- none

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- none

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- none

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*

### B001 (closed 2026-12-24)
- **Seen:** `script_AVAR_effectOfIIROrder.m` designed Butterworth filters with `[b,a] = butter(n,0.25)`. From order 50 on, the largest pole was outside the unit circle (1.28 at order 50, 2.61 at 95) and the output was Inf; at order 35 it was off by 0.2 percent. Also `script_AVAR_analyzeRWinIIRfilter.m`: at cutoff 0.02, order 9 was off by 0.9 and order 10 by 4.7 percent of the filter's error. The other IIR scripts (orders 3 and 5) were right to better than 1 part in a million.
- **Cause:** the coefficients of a high-order filter need more digits than a double holds.
- **Fix:** `fcn_AVAR_filterButterworth` (second-order sections), used by both scripts.
- **Guard:** `script_test_fcn_AVAR_filterButterworth.m`, cases 90001 and 90002.

### W007 (what was done with each slip)
1. `script_AVAR_effectOfIIROnAVAREquiFIRfilter.m` plotted the lower bound as the IIR curve: fixed, now the estimate, as in its sister script. Checked before (wrong) and after (right).
2. `script_AVAR_analyzeCONSTANTinFIRfilter.m` used index 1 instead of `index_freq`: fixed. Checked with `index_freq` 5 before (wrong) and after (right); the figure at the present value, 1, is unchanged.
3. Two headers carried another script's name: fixed (`..._MSE.m`, `..._new.m`).
4. A purpose text named the wrong input: fixed (`script_AVAR_analyzeCONSTANTinFIRfilter.m`).
5. The header of `fcn_AVAR_avarFIR.m`, and 6. the error texts that do not match: shared functions, sent as W009.

## Finished (newest first)
- 2026-12-25 W010 Each of the 21 saved figures is matched to its script and settings: `Documents/Documentation_FIRandIIRfilters_figureCheck.md`. What to do with the old ones is W011.
- 2026-12-24 MRG1 merged by Sean: `main` is at 505e8eb (kit setup and the first batch).
- 2026-12-24 W001 A switch in the two FIR effect scripts picks low-pass or band-pass (D007). With low-pass, both saved figures come out equal to rounding error. Commit: see git log.
- 2026-12-24 W008 The two Java crash logs are removed (D008); `.gitignore` keeps new ones out (same commit).
- 2026-12-24 W002 The IIR order study uses stable filters: bug confirmed (B001) and fixed (commit 7762f92).
- 2026-12-24 W005 Each of the 13 functions has a test script; all 13 pass (commit 7762f92).
- 2026-12-24 W007 Small slips in the scripts corrected; two went to the home repo as W009 (commit 7762f92).
- 2026-12-24 W004 New README, written from the code; Sean reviews it with the merge (commit 7762f92).
- 2026-12-24 W006 The six large figures stay in git; exceptions recorded in `style_exceptions.md` (D005, commit 7762f92).
- 2026-12-24 W003 `fcn_AVAR_favar` gives wrong values for a list that starts above 2: confirmed here; its home repo is testing it (W009 brings a fix back).
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
