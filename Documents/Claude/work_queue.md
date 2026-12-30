# Work queue: FIRandIIRfilters   (updated 2026-12-29)
Next IDs: Q014 · S001 · W017 · D014 · T001 · B002 · L001 · R001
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
- **The library**: AllanVarianceClassLibrary, installed into `Utilities/` by the demo script.

## Priorities
*As of: 2026-12-29 22:24*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The repo follows the IVSG template v1.10
*Asked for by Sean through the Kit for the night of 2026-12-25 (unattended). The study scripts are a record of finished work and are not rewritten.*
- **Status:** Waiting
- **Waits on:** Sean's run of the demo script
- **Goal:** G2
- **What:** (written and tested hidden) Demo script with the template's bootstrap and menu, installer, `dependencies.json`, demo functions, `.gitignore`, README sections. The change list is in Item notes, W012.
- **Why:** Anyone in the lab can open the repo and know where to start.
- **How:** Copies from the Templates repo, renamed for this repo; nothing inside the bootstrap block is changed.
- **Then:** Sean runs the demo and merges.
- **Next by:** Sean
- **Next:** Run `script_demo_FIRandIIRfilters` once.
- **Sean's part:** Light: run the demo once, 5 min
- **Duration:** Sean 5 min
- **Can start:** now
- **As of:** 2026-12-25 01:06
- **ID:** W012

### #2 Three short demos show what the repo does
*Draft demos, not yet seen by Sean: FIR filter error, IIR filter error, and the matching FIR filter.*
- **Status:** Waiting
- **Waits on:** Sean's look at the drafts
- **Goal:** G2
- **What:** (written and tested hidden) Three demo scripts in `DemoScripts/`, each with an explanation page and a picture of its last panel.
- **Why:** The study scripts take minutes to hours; a new reader needs something short.
- **How:** Panels played by the template's navigator; each under a minute, from simulated data.
- **Then:** Sean watches them and says what to change.
- **Next by:** Sean
- **Next:** Watch the three demos from the menu and say what to change.
- **Sean's part:** Light: watch three demos, 10 min
- **Duration:** Sean 10 min
- **Can start:** now
- **As of:** 2026-12-25 01:06
- **ID:** W013

### #3 Two functions refuse or handle the inputs they now get wrong
*Found by reading on 2026-12-29 (REQ_0_AllanVarianceRoot_W002), not yet shown by a test. No study result here is affected, as far as reading the callers shows.*
- **Status:** Waiting
- **Waits on:** a request file from the coordinating agent, 0_AllanVarianceRoot, that gives the order of work
- **Goal:** G1
- **What:** (1) `fcn_AVAR_RDeltaRandomWalk` and `fcn_AVAR_RDeltaWhiteNoise` check the lag with the type 'non negative integer', which the library's checker does not have, so any lag is accepted. (2) `fcn_AVAR_mseMA`, noise model 2, is wrong at times shorter than the window: below 2/3 of the window its random-walk part is negative.
- **Why:** A wrong input gives a wrong number without an error.
- **How:** Failing tests first. The test of the lag now stands only under "Fail conditions" (`if 1==0`), so it never runs; the test of `fcn_AVAR_mseMA` looks only at sample 500, with windows up to 100.
- **Then:** Sean merges.
- **Next by:** Claude
- **Next:** Write the two failing tests.
- **Sean's part:** Unattended: nothing until the merge
- **Duration:** Claude 10 min
- **Can start:** when the order of work is given
- **As of:** 2026-12-29 22:24
- **ID:** W016

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q012**: Which files should papers use for `iir_avarEquiFIR` and `iir_avarEquiFIReg1` to `eg3`? Their new `.eps` files are bitmaps at 150 dots per inch, because `.eps` has no transparency. (A) The vector `.eps` files (`..._vector.eps`, plain greys) replace the bitmap ones under the old names; the `..._vector.pdf` files stay beside them. (B) Only the `.pdf` files; the bitmap `.eps` files stay. (C) The bitmap `.eps` files are good enough; the vector files go. Until then both kinds are kept.
- **Q013**: What should happen to two settings of `script_AVAR_analyzeRWinFIRfilter.m` that came in on 2026-12-14? First, `index_freq = 5` (figures 4 and 104) now picks cutoff 0.4, since the list of cutoffs got shorter; the orders marked there, 3, 32 and 548, belong to cutoff 0.1 (best order 32), while at 0.4 the best order is 8. Second, `number_of_iterations = 1`, so the "mean squared error" curves are single squared errors and jump up and down. (A) Correct both: pick the cutoff by its value, 0.1, and go back to 500 repeats, calculated at the plotted time steps only, so that it stays short. (B) Correct only the cutoff. (C) Leave the script: it is a trial, and the saved figures come from the settings of January 2024.

### Set aside for Sean (unattended work of 2026-12-25)
1. The merge MRG2 of branch `claude/2026-12-25-figure-check`: it holds the nine figures and the night's work. It waits until Sean is back.
2. A look at the nine new figures: `Documents/Documentation_FIRandIIRfilters_figureCheck.md`.
3. A look at the three draft demos: run `script_demo_FIRandIIRfilters`, then the menu.
4. The results of the study scripts: `Documents/Documentation_FIRandIIRfilters_studyResults.md`.
5. Q012 and Q013, above.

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

### W012 (change list: from no template to v1.10)
1. `script_demo_FIRandIIRfilters.m` (new): the template's main demo v1.9 with bootstrap v1.8, copied verbatim; short name `FIRandIIRfilters`; the demo menu.
2. `dependencies.json` (new): `[]` until AllanVarianceClassLibrary is released, then that library. No code here calls DebugTools.
3. `Installer/fcn_DebugTools_autoInstallRepos.m` (new): the template's copy.
4. `Functions/fcn_FIRandIIRfilters_demoPanels.m`, `_demoMenu.m`, `_demoIcon.m` with their tests (new): the template's copies, renamed.
5. `DemoScripts/` (new): the demos of W013.
6. `.gitignore`: the menu's memory file, `Data/answersSoFar_*.mat`.
7. README: installation through the demo script, directories, dependencies, demos, release notes. Its layout stays.
8. `Data/README_DATA.md`: says that there is no data yet, in place of the unfilled template.
9. `Images/README_IMAGES.md` (new): the template's copy, with a line on this repo's older figures.
10. `Functions/fcn_AVAR_filterButterworth.m`: its two debug flags carry this repo's name.
11. After the release (D013): the shared copies move to `Archive/` with `git mv`. Not deleted.

Not changed: names, inputs and outputs of functions; the 15 study scripts; the names of the saved figures.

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
- 2026-12-29 W015 Answered REQ_0_AllanVarianceRoot_W002: this repo's row of the Allan variance overview checked. Two findings confirmed by reading, now W016.
- 2026-12-25 W014 The five study scripts not run before were run: three in full, two with 2 repeats and all repeats by a short calculation that gives the same numbers. Results: `Documents/Documentation_FIRandIIRfilters_studyResults.md`; two settings to decide on, Q013.
- 2026-12-25 W009 The shared functions come from AllanVarianceClassLibrary, release AVAR_2026_12_25b (first AVAR_2026_12_25), which holds the corrections. Six functions were replaced; the old copies and their tests are in `Archive/` (D013), and gave the same results in every case used here. The last open item, times such as `[2;1]`, is refused since AVAR_2026_12_25b.
- 2026-12-25 W011 Nine figures made again (D010, D011): three with wrong values, six with the matching FIR filter found from the AVAR of the error. Every figure's script and settings are on the figure-check page.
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
