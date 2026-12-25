# Work queue: FIRandIIRfilters   (updated 2026-12-24)
Next IDs: Q008 · S001 · W010 · D007 · T001 · B002 · L001 · R001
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
*As of: 2026-12-24 23:33*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The two FIR effect scripts and their saved figures show the same filter
*Both scripts first design a low-pass filter, then overwrite it on the next line with a band-pass one. The saved figures are from January 2024, before that line was added.*
- **Status:** Waiting
- **Goal:** G1
- **What:** Settle which filter is meant in `Functions/script_AVAR_effectOfFIROrder.m:58-59` and `Functions/script_AVAR_effectOfFIRNormalizedFreq.m:60-61`. In the first, the cutoff of 0.02 set on line 18 has no effect any more.
- **Why:** Running the scripts today does not give the figures `fir_effectOfOrder` and `fir_effectOfNormalizedFreq` in `Images/`.
- **How:** Commit fa66e83 (2026-12-14) added the band-pass lines. After the answer, keep one design per script, or a switch at the top; the README's script table follows.
- **Then:** Claude edits the scripts; Sean looks at the new figures.
- **Next by:** Sean
- **Next:** Answer Q004.
- **Sean's part:** Light: one answer, then a look at two figures
- **Duration:** Claude 10 min, Sean 5 min
- **Can start:** when Q004 is answered
- **Waits on:** Q004
- **As of:** 2026-12-24 23:33
- **ID:** W001

### #2 The two Java crash logs are out of the repo
*Two log files of about 0.75 MB each were committed with the code on 2026-12-14. A search found no user paths in them.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Remove `Functions/replay_pid20348.log` and `Functions/replay_pid20792.log`, and add `replay_pid*.log` to `.gitignore`.
- **Why:** They are left over from a crash and no script uses them.
- **How:** `git rm` in a commit Sean reviews.
- **Then:** Sean merges.
- **Next by:** Sean
- **Next:** Answer Q006.
- **Sean's part:** Light: one answer
- **Duration:** Claude 5 min, Sean 1 min
- **Can start:** when Q006 is answered
- **Waits on:** Q006
- **As of:** 2026-12-24 23:33
- **ID:** W008

### #3 The shared functions are corrected in their home and brought back here
*Tests here confirmed a wrong flicker-noise formula and three smaller problems in shared functions. They are not fixed here: the home repo does that.*
- **Status:** Blocked
- **Goal:** G3
- **What:** Request REQ_FIRandIIRfilters_W009: the flicker formula at interval 1, lost error reasons, a missing check, a wrong header. The interval-list problem of `fcn_AVAR_favar` (W003) is already being tested there.
- **Why:** Other repos use the same functions. No script here uses flicker noise, and all interval lists here start at 1, so results here are not affected.
- **How:** When the receipt says Done, bring the corrected functions here and move the "KNOWN PROBLEM" cases of the tests to their BUG sections.
- **Then:** Claude compares all 12 copies with the home repo's, if Sean allows reading it.
- **Next by:** AllanVarianceClassLibrary
- **Next:** Answer the request with a receipt.
- **Sean's part:** Unattended: nothing now
- **Duration:** Claude 20 min
- **Can start:** when the receipt says Done
- **Waits on:** AllanVarianceClassLibrary (REQ_FIRandIIRfilters_W009)
- **As of:** 2026-12-24 23:33
- **ID:** W009

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q004**: Which filter should the two scripts `script_AVAR_effectOfFIROrder.m` and `script_AVAR_effectOfFIRNormalizedFreq.m` use? Since 2026-12-14 a band-pass design overwrites the low-pass one, and the saved figures are older. (A) Both, chosen by a switch at the top, with low-pass as the start value, which matches the saved figures. (B) Band-pass only: the low-pass lines go, and the figures are made again. (C) Low-pass only: the band-pass lines were a trial and go (W001).
- **Q006**: May Claude remove the two Java crash logs `replay_pid20348.log` and `replay_pid20792.log` from `Functions/` of FIRandIIRfilters? (A) Yes: removed in a commit Sean reviews, and `.gitignore` keeps new ones out. (B) No, keep them (W008).
- **Q007**: Who uses FIRandIIRfilters now? The answer goes into the Purpose section of `CLAUDE.md` (it was the open part of Q001). (A) Sean's group, for papers on Allan variance. (B) Nobody at present: it is kept as the record of finished work. (C) Someone else: Sean names them.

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
- 2026-12-24 W002 The IIR order study uses stable filters: bug confirmed (B001) and fixed. Commit: see git log, the one that closes B001.
- 2026-12-24 W005 Each of the 13 functions has a test script; all 13 pass (same commit).
- 2026-12-24 W007 Small slips in the scripts corrected; two went to the home repo as W009 (same commit).
- 2026-12-24 W004 New README, written from the code; Sean reviews it with the merge (same commit).
- 2026-12-24 W006 The six large figures stay in git; exceptions recorded in `style_exceptions.md` (D005).
- 2026-12-24 W003 `fcn_AVAR_favar` gives wrong values for a list that starts above 2: confirmed here; its home repo is testing it (W009 brings a fix back).
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
