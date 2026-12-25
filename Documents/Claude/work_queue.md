# Work queue: FIRandIIRfilters   (updated 2026-12-24)
Next IDs: Q007 · S001 · W009 · D002 · T001 · B001 · L001 · R001
<!-- Kit v0.9. The kit's startup hook shows Claude this file from the top down to the Item notes, Finished or Done section, each line cut at about 260 characters: keep the important parts near the top, and every card shown (the start-up text ends with "cut for length" when it is not; long sections go below Item notes). The priorities are cards: skill session-handoff and its cards.md (template, fields, rules; Kit W084). Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
*Two to five goals: what will be true, for whom, and what shows it is reached. Every card names one. Claude drafts them marked (draft); the user confirms.*
- **G1 (draft) The filter results are correct, and each saved figure can be made again from its script.** Done when: tests of the functions pass, and each figure in `Images/` is matched to the script that makes it.
- **G2 (draft) A new reader can learn from the README what this repo does and run it.** Done when: the README describes this repo and its steps work on a fresh copy.
- **G3 (draft) The Allan variance functions shared with the sibling repos have one home.** Done when: the home repo is named and the copies here are compared with it.

## Names
*Names a cold reader (who knows the user's projects but not this session) would not know.*
- **AVAR**: Allan variance, how much averages of a signal change from one stretch of time to the next.
- **FAVAR**: the fast, recursive way to compute AVAR (`fcn_AVAR_favar.m`); also the name of a sibling repo.
- **FIR, IIR**: the two filter types studied; here the IIR filters are Butterworth filters.
- **AVAR-equivalent FIR**: a shortened copy of an IIR filter whose AVAR curve has stopped changing with length.
- **Band-pass, low-pass**: a filter that keeps a middle range of frequencies, or only the low ones.

## Priorities
*As of: 2026-12-24 23:17*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*
*All cards come from reading the code in the setup session; nothing was run. The order is Claude's proposal.*

### #1 The two FIR effect scripts and their saved figures show the same filter
*Both scripts first design a low-pass filter, then overwrite it on the next line with a band-pass one. The saved figures are from January 2024, before that line was added.*
- **Status:** Waiting
- **Goal:** G1
- **What:** Settle which filter is meant in `Functions/script_AVAR_effectOfFIROrder.m:58-59` and `Functions/script_AVAR_effectOfFIRNormalizedFreq.m:60-61`. In the first, the cutoff of 0.02 set on line 18 has no effect any more.
- **Why:** Running the scripts today does not give the figures `fir_effectOfOrder` and `fir_effectOfNormalizedFreq` in `Images/`.
- **How:** Commit fa66e83 (2026-12-14) added the band-pass lines. After the answer, keep one design per script, or a switch at the top.
- **Then:** Claude edits the scripts; Sean looks at the new figures.
- **Next by:** Sean
- **Next:** Answer Q004.
- **Sean's part:** Light: one answer, then a look at two figures
- **Duration:** Claude 20 min, Sean 5 min
- **Can start:** when Q004 is answered
- **Waits on:** Q004
- **As of:** 2026-12-24 23:17
- **ID:** W001

### #2 The IIR order study uses filters that are known to be stable
*Suspected from reading. The script designs Butterworth filters up to order 95 in the coefficient form, which is known to lose accuracy at high orders.*
- **Status:** Now
- **Goal:** G1
- **What:** Check the high orders in `Functions/script_AVAR_effectOfIIROrder.m:19, 69`.
- **Why:** An unstable filter gives a wrong or missing curve, and the fixed plot limits (line 84) could hide it. `Images/` has no figure from this script.
- **How:** Small test that settles it: for each order in the list, compute `max(abs(roots(den)))` after `butter`. A value of 1 or more means unstable. If so, it becomes a B-item, and second-order sections are the usual fix.
- **Then:** Claude proposes the fix; Sean decides which orders the study needs.
- **Next by:** Claude
- **Next:** Run the small test in a hidden MATLAB.
- **Sean's part:** Unattended: nothing until the result
- **Duration:** Claude 15 min
- **Can start:** now
- **As of:** 2026-12-24 23:17
- **ID:** W002

### #3 The fast AVAR function refuses interval lists it cannot handle
*Suspected from reading. The function builds each average from the one before, so a list that starts at 4 skips a step, and nothing stops it.*
- **Status:** Now
- **Goal:** G1
- **What:** Check `Functions/fcn_AVAR_favar.m:117-128` with a list that starts above 2; the input check (`fcn_AVAR_checkInputsToFunctions.m:266-273`) accepts it.
- **Why:** It would return wrong numbers with no warning. The scripts here all start at 1, so their results are not touched by this.
- **How:** Small test that settles it: on the same data, compare the value for interval 4 from the list `[1;2;4]` with the one from the list `4`. Different values prove the bug.
- **Then:** The fix goes to the function's home repo as a request, once Q005 names it.
- **Next by:** Claude
- **Next:** Run the small test in a hidden MATLAB.
- **Sean's part:** Unattended: nothing until the result
- **Duration:** Claude 15 min
- **Can start:** now
- **As of:** 2026-12-24 23:17
- **ID:** W003

### #4 The README describes this repo
*The whole README is still the one of BreakDataIntoLaps, the repo this one was copied from. Its code was removed here in December 2023.*
- **Status:** Waiting
- **Goal:** G2
- **What:** Replace the content of `README.md`: title, purpose, install steps, functions, examples and links all belong to the other repo, and its pictures are not in `Images/`.
- **Why:** A reader is told to clone another repo and run `script_demo_Laps`, which is not here.
- **How:** Keep the IVSG layout; take purpose, functions and scripts from the code. `Data/README_DATA.md` is an unfilled template and is handled with it.
- **Then:** Sean reviews the text and merges.
- **Next by:** Sean
- **Next:** Answer Q002.
- **Sean's part:** Light: one answer, then read the draft
- **Duration:** Claude 45 min, Sean 15 min
- **Can start:** when Q002 is answered
- **Waits on:** Q002
- **As of:** 2026-12-24 23:17
- **ID:** W004

### #5 The functions here have tests
*The function headers point to test scripts, but none is in this repo.*
- **Status:** Waiting
- **Goal:** G1
- **What:** Get or write a test for each of the 12 functions `fcn_AVAR_*`.
- **Why:** Without tests, no change here can be shown to be safe.
- **How:** First see whether the home repo has the tests the headers name. `fcn_AVAR_avarFIR` can be tested against `fcn_AVAR_favar` on simulated data, as `script_AVAR_demonstrateAVAROfFIR.m` does by eye.
- **Then:** Claude writes the missing tests; Sean merges.
- **Next by:** Sean
- **Next:** Answer Q005 (which repo is the home of the shared functions).
- **Sean's part:** Light: one answer
- **Duration:** Claude 2 h, Sean 5 min
- **Can start:** when Q005 is answered
- **Waits on:** Q005
- **As of:** 2026-12-24 23:17
- **ID:** W005

### #6 The large figure files follow the file-size rule
*Six `.fig` files of 21 to 43 MB are tracked. The kit's limit for a committed file is 20 MB.*
- **Status:** Waiting
- **Goal:** G1
- **What:** `Images/fir_type1AreaOfAVARplusSignal.fig`, `...Eg2.fig`, `...Eg3.fig` (about 43 MB each) and `Images/iir_avarEquiFIReg1.fig`, `...eg2.fig`, `...eg3.fig` (about 21 to 22 MB each).
- **Why:** They make up most of each fresh copy. Each one has a small `.eps` twin.
- **How:** Record an exception, or move them to `LargeData/`. Moving them does not shrink the git history.
- **Then:** Claude records the exception or prepares the move; Sean merges.
- **Next by:** Sean
- **Next:** Answer Q003.
- **Sean's part:** Light: one answer
- **Duration:** Claude 15 min, Sean 2 min
- **Can start:** when Q003 is answered
- **Waits on:** Q003
- **As of:** 2026-12-24 23:17
- **ID:** W006

### #7 Small slips in the scripts and headers are corrected
*Six small things found while reading; none changes a computed number today.*
- **Status:** Now
- **Goal:** G1
- **What:** The list is in Item notes, W007: one plotted curve, one fixed index, wrong names in headers, and error texts that do not match.
- **Why:** They mislead a reader, or hide the real error message.
- **How:** One small edit each, checked by running the script or a bad input.
- **Then:** Sean reviews and merges.
- **Next by:** Claude
- **Next:** Fix the plotted curve first and show it before and after.
- **Sean's part:** Light: look at one figure
- **Duration:** Claude 30 min, Sean 5 min
- **Can start:** now
- **As of:** 2026-12-24 23:17
- **ID:** W007

### #8 The two Java crash logs are out of the repo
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
- **As of:** 2026-12-24 23:17
- **ID:** W008

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q001**: Are these the right goals for FIRandIIRfilters: G1, the filter results are correct and each saved figure can be made again from its script; G2, a new reader can learn from the README what the repo does and run it; G3, the Allan variance functions shared with the sibling repos have one home? (A) Yes, all three: the "(draft)" marks come off. (B) Yes, but in another order: Sean gives the order, and the cards are ranked by it. (C) Other goals: Sean names them, and says who uses this repo now.
- **Q002**: May Claude replace the README of FIRandIIRfilters? All of it describes another repo, BreakDataIntoLaps. (A) Yes, a new README in the usual IVSG layout, written from the code, for Sean to review (W004). (B) Only a short README for now: title, purpose, list of scripts. (C) No, leave it: `CLAUDE.md` keeps the warning.
- **Q003**: What should happen to the six `.fig` files over 20 MB in `Images/` of FIRandIIRfilters (three of about 43 MB, three of about 21 to 22 MB)? (A) Keep them: Claude records an exception to the 20 MB rule. (B) Move them to `LargeData/`, which is not committed: Sean backs them up by hand, and the small `.eps` files stay (W006).
- **Q004**: Which filter should the two scripts `script_AVAR_effectOfFIROrder.m` and `script_AVAR_effectOfFIRNormalizedFreq.m` use? Since 2026-12-14 a band-pass design overwrites the low-pass one, and the saved figures are older. (A) Both, chosen by a switch at the top, with low-pass as the start value, which matches the saved figures. (B) Band-pass only: the low-pass lines go, and the figures are made again. (C) Low-pass only: the band-pass lines were a trial and go (W001).
- **Q005**: Which repo is the home of the shared `fcn_AVAR_*` functions, of which FIRandIIRfilters holds 12? (A) AllanVarianceClassLibrary: fixes go there, and the copies here are compared with it. (B) FAVAR or MAFilter: Sean names which. (C) None: each repo keeps its own copies (W003, W005).
- **Q006**: May Claude remove the two Java crash logs `replay_pid20348.log` and `replay_pid20792.log` from `Functions/` of FIRandIIRfilters? (A) Yes: removed in a commit Sean reviews, and `.gitignore` keeps new ones out. (B) No, keep them (W008).

### Tests to run
*T-step ranges and the design file they are in.*
- 

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- 

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- 

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*

### W007
1. `Functions/script_AVAR_effectOfIIROnAVAREquiFIRfilter.m:110` plots the lower bound as the IIR curve; the sister script plots the estimate itself (`script_AVAR_demoAVAREquivalentFIR2IIR.m:95`). Probably a slip.
2. `Functions/script_AVAR_analyzeCONSTANTinFIRfilter.m:176`: the second term uses index 1 instead of `index_freq`. Harmless while `index_freq` is 1.
3. `script_AVAR_findAVAREquiFIR2IIR_MSE.m:1` and `script_AVAR_findAVAREquiFIR2IIR_new.m:1` carry the name of the first script and its purpose text.
4. `script_AVAR_analyzeCONSTANTinFIRfilter.m:3-4` says the input is a random walk; the code uses a constant (line 20).
5. `fcn_AVAR_avarFIR.m:5-18` describes `fcn_AVAR_avarMA` and a `window_length` input it does not have.
6. Error texts do not match, so a bad input gives "Assertion failed" as the final error: `fcn_AVAR_favar.m:65` and `fcn_AVAR_avarEmpiricalConfidenceCurves.m:82` expect "N >= 5", the check says "N >= 3" (`fcn_AVAR_checkInputsToFunctions.m:229`); `fcn_AVAR_avarEmpiricalConfidenceCurves.m:90` expects "p >= 1", the check says "p >= 0" (`:271`).

## Finished (newest first)
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
