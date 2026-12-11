# Decoding the reference: the instrumented-build workflow

When a gate disagreement needs the reference's own reasoning (not just
its output), build the InChI source with `fprintf` traces at the point
of doubt. This is how the allene walk, the BOND_TAUTOM seeding, the
multi-component /m /s conventions, and the stereo-CT component ordering
were decoded.

## Building the instrumented reference

1. Copy the InChI 1.07 source tree (`INCHI_BASE/src` + the `inchi-1`
   executable sources) to a scratch directory outside any repo.
2. Add trace prints in the function under question — e.g.
   `ichister.c` (`SbwDeck`, `SetTautomericBonds`), `ichimap2.c`
   (`RemoveCalculatedNonStereo`), `ichicans.c` (`CreateCheckSymmPaths`),
   `ichimak2.c` (`nCompInv2Abs`).
3. Build with the standard makefile (`INCHI_EXE`).

Traps learned the hard way:

- **Traces go to stdout** — redirect the process's stdout, not the
  `.log` file the executable writes separately.
- **Initialize doubles before printing**: one uninitialized value
  SIGTRAPs on arm64.
- Run as `INCHI_EXE/bin/Linux/inchi-1 FILE.mol OUT.txt -NoLabels
  -Wnumber:0 [-SUU]` — `-Std`/`-SNon` are "Unrecognized option"; the
  identifier lands in OUT.txt.
- The instrumented reader still needs a 39-char counts line and atom
  lines ≥ 69 chars; reversed wedges are inert (`ZTYPE_NONE`).
- Default runs print `pes=15`; a 2D-defined centre/bond stores
  `AB_PARITY_CALC` (6) until `SetKnownStereoBondParities`; unknown is 3
  (`u`), undefined 4 (`?`).

## Matching canonical numbering to input atoms

The AuxInfo record's `/N:` field maps canonical→input atom numbers —
use it to translate the reference's traces (which speak canonical
numbering) back onto the fixture's atoms.

## Custom deck dumps

Build a scratch worktree of this engine with an `INCHI_TRACE_BNS`
environment probe (the deck readings dump to stderr) to compare the
port's bond-type decks against the reference's `SbwDeck` output line by
line. Both must agree before a `/b` disagreement is trusted.

## Fitting constants against the oracle

Output-level disagreements that the source read cannot settle (e.g.
parity conventions, component ordering) are fitted with synthetic
molfiles of increasing specificity, run through the oracle, and pinned
as witnesses in `tests/`. The four-heavy stereo class (2026-12-11) was
fitted this way: the enantiomer-pair probes induced the
identical-component ordering rule (`m1` twin before `m0` twin within a
parity class), which the source then confirmed
(`nCompInv2Abs`, ichimak2.c — each component canonicalizes to the
lexically smaller of its absolute/inverted stereo CT).
