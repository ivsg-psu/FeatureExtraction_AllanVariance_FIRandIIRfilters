# Decisions: FIRandIIRfilters
<!-- Kit v0.9. Append-only: add entries at the bottom; never edit an old one. To change a decision, add a new entry that says "supersedes D###". Decisions in the words of the person who made them. -->

## Entry format

```
## D### · YYYY-MM-DD HH:MM ET · <who decided>
<What was decided.>  ← <Q-ID or S-ID it answers, if any>
Why: <reason>
Affects: <W-IDs, files, skills>
```

---

## D001 · 2026-12-24 · Sean Brennan (sbrennan@psu.edu)
Set up this repo from Claude_BrennanStarterKit with profiles core, matlab.
Why: uniform behavior across projects.
Affects: CLAUDE.md, .claude/, Documents/Claude/.

*D002 to D006: Sean clicked these answers in the Kit's chat (Kit Q322 to Q324); the Kit's session passed them on to this one at 11:22 PM. The words are the Kit's, not Sean's.*

## D002 · 2026-12-24 about 23:20 ET · Sean Brennan (through the Kit)
The three goals G1, G2 and G3 are accepted.  ← Q001
Why: not given.
Affects: work_queue.md, Goals. Who uses the repo now is still open (Q007).

## D003 · 2026-12-24 about 23:20 ET · Sean Brennan (through the Kit)
A new README in the usual IVSG layout, written from the code, for Sean to review.  ← Q002
Why: the old one described another repo.
Affects: README.md, W004.

## D004 · 2026-12-24 about 23:20 ET · Sean Brennan (through the Kit)
First work: a small failing test for each suspected bug, and fix only what a test confirms: W002 first, then W005 and W007.
Why: not given.
Affects: W002, W005, W007.

## D005 · 2026-12-24 about 23:20 ET · Sean Brennan (through the Kit)
The six large figures stay in git, as approved exceptions to the 20 MB rule.  ← Q003
Why: not given.
Affects: style_exceptions.md, W006.

## D006 · 2026-12-24 about 23:20 ET · Sean Brennan (through the Kit)
The home of the shared `fcn_AVAR_` functions is AllanVarianceClassLibrary. They are not fixed here; confirmed problems go there as requests.  ← Q005
Why: one home for shared code.
Affects: CLAUDE.md (Related repos), W003, W009.

## D007 · 2026-12-24 about 23:35 ET · Sean Brennan
"(A) Both, by a switch": the two FIR effect scripts offer low-pass and band-pass, starting at low-pass.  ← Q004
Why: low-pass matches the saved figures.
Affects: script_AVAR_effectOfFIROrder.m, script_AVAR_effectOfFIRNormalizedFreq.m, W001.

## D008 · 2026-12-24 about 23:35 ET · Sean Brennan
"(A) Yes, remove them": the two Java crash logs leave the repo; .gitignore keeps new ones out.  ← Q006
Why: no script uses them.
Affects: Functions/, .gitignore, W008.

## D009 · 2026-12-24 about 23:35 ET · Sean Brennan
"(A) Sean's group, for papers": who uses this repo now.  ← Q007
Why: it was the open part of Q001.
Affects: CLAUDE.md (Purpose).

## D010 · 2026-12-25 about 00:18 ET · Sean Brennan
"(A) Yes, January settings": the three saved figures with wrong values are made again with the settings of January 2024 and the errors corrected.  ← Q008
Why: so they fit the other saved figures.
Affects: Images/ (fir_type1AreaOfAVARplusSignalEg2, iir_type1ConstantMSE, iir_type1AreaOfAVARvsMSE), W011.

## D011 · 2026-12-25 about 00:18 ET · Sean Brennan
"(A) The error": the papers find the matching ("AVAR-equivalent") FIR filter from the Allan variance of the error, as the present scripts do.  ← Q009
Why: not given.
Affects: the six AVAR-equivalent figures, script_AVAR_findAVAREquiFIR2IIR_new.m, W011.

## D012 · 2026-12-25 about 00:40 ET · Sean Brennan
"(A) Yes, these releases": while Sean is away, the installer may download released ivsg-psu libraries into Utilities/ (DebugTools, and AllanVarianceClassLibrary once released), and Claude may run them hidden in MATLAB.  ← Q010
Why: to test the installer and use the library.
Affects: W012, W014.

## D013 · 2026-12-25 about 00:40 ET · Sean Brennan
"(A) To an Archive folder": once the release replaces them, the local copies of the shared functions move to Archive/ with git mv, off the MATLAB path.  ← Q011
Why: nothing is deleted, and it is easy to undo.
Affects: Functions/, W009, W012.
