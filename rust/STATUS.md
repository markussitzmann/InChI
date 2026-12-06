# Rust rewrite status (branch `rewrite`)

Oracle: C `inchi-1` (build-test/bin/inchi-1, Release). Differential scripts in `scripts/`.

| Phase | Component | State | Evidence |
|---|---|---|---|
| 0 | Workspace, rustup toolchain (cargo 1.100.1) | done | `cargo test` green |
| 1 | `inchi-key` (SHA-256, base-26, InChIKey) | done | `scripts/diff_key.py`: 0 mismatches / 4629 keys (ci/inchi 2188, ci/mcule 2000, CCDC 441) |
| 2a | `inchi-mol` V2000 molfile/SDF reader + `inchi-data` element table | done | `scripts/diff_mol.sh` vs C oracle (`c-oracle/dump_mol.c`): byte-identical on 31,266 clean records (6 SDF corpora); `scripts/fuzz_mol.py`: 0 mismatches in 7,500 mutated inputs (error codes, `M  CHG/RAD/ISO`, aliases, CR/NUL/long lines) |
| 2b | V3000 reader (atoms, bonds, haptic ENDPTS, star atoms, collections STEABS/STEREL/STERAC, SGROUP/OBJ3D/LINKNODE skipping, `-` continuations) | done | byte-identical to C on `test_io.sdf` and 700 generated V3000 records (`scripts/gen_v3000.py`); 3,000 V3000 fuzz cases, 0 mismatches |
| 2c | `inchi-mol::atoms`: molfile -> internal atom array (`mol2atom.c`: element/alias resolution, bond list with MAXVAL/duplicate/aromatic handling, haptic bonds, implicit-H and valence rules from `util.c`) | done | `c-oracle/dump_atoms.c` vs `dump_atoms`: byte-identical on all 31k V2000 records, `test_io.sdf`, 700 V3000 records (except 3 haptic records whose endpoints index a dropped star atom: C writes `at[-2]`, undefined behaviour; Rust skips them); 7,500 fuzz cases, 0 mismatches |
| 3a | `inchi-core`: formula, canonical numbering, `/c`, `/h`, multiple components, mobile-H groups (1,3 shifts; `FindAccessibleEndPoints` ported with an own alternating-path test, directly bonded endpoint pairs (azoles) and pairs separated by one sp2 carbon (1,5 in 6-rings) and 4-pyridinol/pyridone ring pairs are merged, other ring-borne pairs up to 4 bonds apart that the 1,3 rule leaves unmerged are refused (acyclic 1,4/1,5 paths such as enaminones are not tautomeric in C)), `/q` for saturated onium centres, nitro groups and N-oxides (neutral result), sulfonamides (N-substituted sulfonamide N is no mobile-H site), `/p` for a single acid-type anion (O-/S- on a C=O/S=O centre, halide) or N+-H cation (proton transfer), tetrahedral stereo `/t /m /s1` (incl. `?` for unresolved centres with four distinct substituents and cis/trans ring pairs) (also in tautomeric structures, using bare-graph orbits), C=C and C=N `/b` (also in tautomeric structures; terminal =O/=S ends and possible meso compounds handled by skip/refusal) | in progress | `scripts/diff_inchi.py` vs C `inchi-1` (latest: PubChem slices of Compound_029500001 (2000 records each) 86-99% identical; mcule_20000 slices 74-79%; `inchi.sdf` 346 of 2188 (rest refused: charges, metals, isotopes, odd stereo); mcule (first 2000) 1500; always 0 differing. Explicit-H stereocentres, `?` parities for unresolved centres and 4-aminoazine/aminopyrazole/aminouracil tautomer rules, meso compounds with two centres, betaines, ammonium salts, explicit-H zwitterions and azides included). Phosphorus centres use the same rules as sulfur (substituted N skipped; the alternating-path guard refuses what remains unclear). Refused (reported `UNSUPPORTED`, never guessed): other charges, tautomers needing the full BNS/special ring handlers, metals, isotopes, C=N/N=N/cumulene stereo, 3D coordinates, multi-component stereo, ambiguous wedge patterns |
| 3 | normalization, BNS, tautomers, stereo, canonicalization, layers | not started | |
| 4 | extended features | not started | |
| 5 | C-ABI / API | not started | |

Not yet covered in Phase 1: the xtra1/xtra2 hash-extension hex outputs and the `/p` protonation flag are ported but only the key itself is differentially tested.


Oracle build: `scripts/build_c_oracle.sh build-test <out>` links `c-oracle/dump_mol.c` against the objects of an existing inchi-1 CMake build. Not yet ported in phase 2: polymer Sgroups (`treat_polymers != 0`), the `treat_NPZz`/MolecularInorganics star-atom paths of V3000, atom-number range checks (done later in `mol2atom.c`). The C oracle covers `ReadMolfile` only; the conversion to the internal atom array (`mol2atom.c`) is the next sub-step.

## Tautomer/BNS port plan (started 2026-12-03)

Findings from reading `ichitaut.c` / `ichiqueu.c`:
- Ring handlers (`nGet15TautIn6MembAltRing`, `nGet14TautIn7/5MembAltRing`, `nGet12TautIn5MembAltRing`,
  `nGet15TautInAltPath`) live inside `MarkTautomerGroups` after the 1,3 pass and run **only if the 1,3 pass
  made no change** (`if (!tot_changes)`), via a DFS limited to centerpoints (`bIsCenterPointStrict`).
- `Check6MembTautRing` = 4-pyridinol rule: ring N (valence 2) and the opposite ring atom (valence 3) with an
  exocyclic OH/=O/NH2/=NH; all ring bonds alternating (`are_alt_bonds`) plus `bExistsAnyAltPath` (BNS) unless both
  already share an endpoint group.
- The PT_22/16/06/39/13/18 rules in `mode.h` are enabled in the C build and not yet ported.
- Current guard 7 (`taut.rs`) is an empirical stand-in; most refused d=3/4 N-N / N-O cases are fused heterocycles
  (purine-like, melamine-like, triazolopyrimidines) where C merges groups via these ring handlers.
Plan: (1) gate ring handlers on "1,3 pass made no change"; (2) port Check6/5/7 faithfully, replace
`pyridinol_pair`/`azole_exo`; (3) replace `alt_path` with a proper alternating-path (BNS-lite) search; each step
validated by `diff_inchi.py` with 0 mismatches before commit.
- Gating the ring handlers on "no 1,3 group exists" was tried and is wrong (aminopyridine amides lose the ring-N endpoint); reverted.
- Key obstacle for a faithful `Check6MembTautRing`: C tests `are_alt_bonds` on bond types after BNS alternation marking
  (BOND_ALTERN/TAUTOM per ring system), not on the input Kekule orders. A faithful port needs that alt-bond marking
  of ring systems first (aromatic resonance via BNS), which is the real next building block.
- Experiment (not committed): skipping the d==4 refusal (treat unmerged) gave 0 mismatches on pubchem (+25/1500) but 4-15 per
  2000 on mcule; treating a fully alternating 6-ring as BOND_ALTERN in `pyridinol_pair` fixed NH2-pyridines (4-aminopyridine).
  Remaining wrong cases: fused ring systems (pyrrolo/pyrazolo-pyrimidines, purine-like), N-oxide/S(IV) rings, 4-ring lactam
  with exocyclic NH, 6-aminouracil dimers. Those need the real ring-system alt-bond marking, not more guards.
- 2026-12-03 progress: alt-bond marking (`alt_bond_set`, matching test incl. mobile-H endpoints) + `are_alt_bonds` port drive the
  4-pyridinol ring rule; isolated d=4 pairs are left unmerged instead of refused; carbamic acid N-H excluded; unmarked sulfoxide
  centres give '?'. Latest slices: mcule_20000 1580/1641/1580/1630 per 2000, pubchem 1922/1977, inchi.sdf 352; only known mismatch #16547
  (benzotriazole N-oxide, mcule_20000 record 16547).
- Tried (reverted): merging all endpoints of a "donor+acceptor 6-ring" into one t-group (refusal reason 10): +3..4 matches but 6-10 mismatches
  per 2000; C merges only endpoints joined by specific alternating paths (e.g. enamine NH2 and sp3-ring NH stay separate).
- Remaining tautomer refusals per 20000 mcule: reason 7 (~800: fused azoles, N-rich rings), 3 (~290 charged), 10 (~160 donor/acceptor rings),
  9 (35 carbon-free rings), 5 (26 hypervalent N). All need the real FindAccessibleEndPoints/BNS alternating-path machinery.
- Known mismatch: mcule_20000 record 18181 (carbamate pair on a quinone-imine drawn ring): constitution is symmetric, C picks the
  numbering that keeps the N=C stereo bond on N13, Rust picks the mirror numbering — tie-breaking between equivalent numberings
  by the stereo layers is not reproduced.
- 2026-12-04: refusal 9 (carbon-free) now only applies when a ring atom is in a mobile-H group; plain oxo-acids (H3PO4, H2SO4, pyrophosphate,
  sulfamic/selenous acid, acid salts of organics) go through the 1,3 pass. +7/+8 per 2000 mcule, +4 inchi.sdf; mcule_20000 records 6000-20000
  have 3 mismatches, identical with and without this change: #8262 (`t4-,5?,7?` vs Rust `t4?,5-`: stereo parity/`?` assignment on a
  cyclopentane with CN/CONH2 quaternary centre), #14801 (quaternary ammonium + amide: C gives `/p+1` with `(H-,6,8)`, Rust `/q+1`), #18181 (known).
- 2026-12-04 (2): quaternary ammonium + primary amide C(=O)NH2 (no acid OH) or + several acid-type OH groups now refuses (`Charge`):
  C emits `(H-,..)/p+1` with a merged group (e.g. mcule_20000 #14801, pubchem-subset #115), Rust printed `/q+1`. Explicit-H atoms are counted.
  Full mcule_20000: 16279 match / 3719 unsupported / 2 mismatch (#8262 stereo `?` parity, #18181 numbering tie-break); pubchem 1950/2000, inchi.sdf 362.
  Next building block for those cases: C's rule that a quat N+ takes the proton from the amide/acid group set and merges it into one `(H-,..)` group.
- 2026-12-04 (3): an unresolved (`?`) centre in the same symmetry orbit as a defined centre now refuses (`Stereo`): C numbers the defined one first
  (mcule_20000 #8262: C `t4-,5?,7?`, Rust `t4?,5-`); the mirror numbering needs the parities recomputed under the automorphism. Costs 1 match
  per 20000. Full mcule_20000: 16278 match / 3721 unsupported / 1 mismatch (#18181); pubchem 1950, inchi.sdf 362 unchanged.
  Proper fix: after canonical numbering, pick among automorphic numberings the one minimising the stereo layer (defined `-` before `?`).
- 2026-12-04 (4): nitrate esters R-O-N(=O)=O (bridging O without H, single bond) are treated like nitro groups (neutral, no endpoints): they hit
  refusal 5 before. Nitric acid / O-H third oxygen stays out (C gives `(H,2,3,4)`). mcule_20000 16291 match (+12), 1 mismatch (#18181);
  pubchem 1950/2000 (+ slice 2000-8000: 5905/6000, 0 mismatches), inchi.sdf 362.
- 2026-12-04 (5): refusal 11 (S(IV)=N, e.g. benzisothiazoles) is deferred: only refused when a mobile-H group forms or any H donor exists
  (C then merges donor and S=N acceptor across the S, e.g. mcule_20000 #5724 `(H,12,13)`); without donors C prints no group and Rust now
  prints the plain structure. +3 matches per 20000 mcule (16294), 1 mismatch (#18181); pubchem 7855/8000, inchi.sdf 362, 0 mismatches.
  Remaining reason 12 (S-H hypervalent sulfur, 8/20000): C keeps the H on S, e.g. `23H` and `(H,13,15,16)` groups, not understood.
- 2026-12-04 (6): refusal 3 (charged atoms, mostly N-alkyl azolium / aromatic N+ cations) is skipped when the structure has no negative charge and no
  H-donor endpoint: no mobile-H group can form then (C prints none, e.g. mcule_20000 #129, #344, #1381 partly). +91 matches per 20000 mcule (16385),
  +2 inchi.sdf (364), pubchem 7855/8000 and 9811/10000 (8000-18000), alex_clark/organometallic corpora 0 mismatches; only mismatch #18181.
  Remaining refusal 3: charged structures with an H donor (cation + NH/OH) or an anion; they need C's charge/proton normalisation.
- 2026-12-04 (7): lone S+ / O+ cation without H (thiazolium-type S+, oxonium) and no other charge keeps its charge (`/q+1`) instead of refusing.
  +18 per 20000 mcule (16403), 1 mismatch (#18181); pubchem 7855/8000 and 9811/10000, inchi.sdf 364, 0 mismatches.
  Remaining Charge refusals (423 -> ~405 per 20000 mcule): N+/O- pairs that are no nitro/N-oxide (diazonium enolates, nitrones: 69), B- (56),
  lone O- (30), O+ with N donors (22), salts with metals (Na+/K+ with O-: 27), N- (16), N-/N+ pairs (14).
- 2026-12-04 (8): lone B- / C- anion without H (borates, carbanions) and no other charge keeps its charge (`/q-1`). +25 per 20000 mcule
  (16428 match, 1 mismatch #18181); pubchem 17666/18000, inchi.sdf 364, alex_clark 88: 0 mismatches.
- 2026-12-04 (9): C=C/C=N stereo with an N-H on the sp2 carbon: the blanket refusal is narrowed. Primary-amine substituents (NH2, num_h>1) still refuse
  (inchi.sdf #1666: C `b5-4-`, Rust `b5-4+`; lifting them gives only +47 per 20000 mcule); a mobile-H endpoint substituent now refuses only when some
  endpoint has symmetry mates (mcule_20000 #19178: C picks the other equivalent numbering, same tie-break problem as #18181). +201 per 20000 mcule
  (16629, 1 mismatch #18181), pubchem 17668/18000, inchi.sdf 365, 0 mismatches.
  Stereo refusal sites now (per 20000 mcule, before): 777 `=NH` imines 335, 863 `?`-uncertain 329, 791 symmetric/no-symm 169, 814 N-end lone pairs 107, 771 C=N lone-pair 102.
- 2026-12-04 (10): `=NH` imines (no substituent on N) no longer refuse stereo: with implicit H and no other stereo in the molecule C prints no layer for the bond;
  with other stereo C appends `b..?` for it (mcule #949, #970, #3403 ...), so that case refuses. Explicit H on the imine N (C derives a defined parity, e.g. pubchem
  isoindolin-imines `b18-17+`) and charged/proton-transferred structures also refuse. +277 per 20000 mcule (16905), inchi.sdf 369, pubchem 17668/18000, 0 new mismatches
  (#18181 only). Next: emit `?` bond entries for undefined imines when other stereo exists, and derive the parity from explicit H.
- 2026-12-04 (11): undefined `=NH` imine bonds are now emitted as `b..?` entries when other stereo exists (C lists them: mcule #949, #970, #3403, ...) instead of
  refusing. Only for a constitutionally stereogenic C end (two substituents in different symmetry classes), not for mobile-H endpoints (amidine NH2 in a `(H2,..)` group
  gets no entry), and not for N=NH (non-carbon other end, lone-pair rules: refused; #13904). Refused when combined with other `?` entries. mcule_20000 16944 (+39), 1 mismatch (#18181);
  pubchem 17668/18000, inchi.sdf 369, alex_clark 89, mcule 1614/2000: 0 mismatches.
- 2026-12-04 (12): tautomer guard for d=3 N-N pairs (1,4 across ring systems; largest reason-7 bucket, ~150 per 20000 mcule) now leaves the pair unmerged
  instead of refusing, but only if neither end finishes in a mobile-H group (otherwise C merges the groups or pulls the other end in; 8 mismatches with the weaker
  "different groups" test: #979/#10929/#12162/#15672 ...). Labelling data (merge vs skip vs C, mcule_20000): skip is right in ~85% of the isolated pairs, merging
  in ~10% (the pairs that sit between two groups); no simple topology feature (fusion bond, H count, exocyclic) separates them. mcule_20000 16990 (+46),
  1 mismatch (#18181); pubchem 17668/18000, inchi.sdf 369, alex_clark 89, mcule 1617/2000: 0 mismatches.
  Tried and rejected this round: lifting the "mobile-H endpoint on the stereo bond atom" guard (147 new mismatches, 0 gains).
- 2026-12-04 (13): undefined stereocentres (`?`) no longer refuse when the only defined stereo is C=C/C=N bond stereo: C prints just the `/b` layer, no `/t..?`
  (`?` tetra entries appear only when other tetrahedral stereo exists; ~270 records per 20000 mcule hit this). mcule_20000 17307 (+317), 1 mismatch (#18181);
  pubchem 17668/18000, inchi.sdf 370: 0 mismatches. Tried and rejected: skipping the d=2 N-O (42 mismatches), d=2 O-O (27) guards; d=4 / d=3 N-O guards give no gain.
  Remaining `?` refusals: bond stereo + defined tetra stereo + undefined centre, cage bridgeheads (`undef_uncertain`), imines.
- 2026-12-04 (14): C=C stereo with an NH2 substituent on the sp2 carbon refuses only when tetrahedral stereo exists (inchi.sdf #1666 has a wedge centre; C `b5-4-`, Rust `+`);
  without tetra stereo +56 per 20000 mcule (17363). CH=NH imines (one substituent + H on the carbon end) also get a `b..?` entry when other stereo exists
  (inchi.sdf #1915: C `b5-3-,6-2-,7-1?`). pubchem 17669/18000, inchi.sdf 374, mcule 1649/2000, alex_clark 89: 0 new mismatches (#18181 only).
- 2026-12-04 (15): cumulated double bonds no longer refuse stereo in three cases where C prints no stereo for the bond: allenes C=C=C (not [3]cumulenes: a chain of three
  double bonds keeps cis/trans, inchi.sdf #232/#755 `b4-3-`), R-N=C=X (isothiocyanate/carbodiimide: the cumulated atom is the carbon; nitrones drawn N(=O)=C
  keep stereo, mcule #16399 `b19-9-`), and S(=O)=N without any N/O/S-H donor (with a donor C forms a mobile-H group across S, mcule #10081 `(H2,5,6,7)`: not modelled).
  mcule_20000 17433 (+70), pubchem 17672/18000, inchi.sdf 381, mcule 1661/2000, alex_clark 90: 0 new mismatches (#18181 only).
- 2026-12-04 (16): azo N=N bonds (each N plain =N-, one substituent) get /b stereo like C=N bonds instead of refusing (107 records per 20000 mcule hit this refusal).
  mcule_20000 17535 (+102), pubchem 17676/18000, inchi.sdf 381, mcule 1670/2000, alex_clark 90: 0 new mismatches (#18181 only).
  Remaining N-end refusals: N-H / charged N ends (a handful).
- 2026-12-04 (17): a C=C/C=N/N=N bond whose atom is a mobile-H endpoint now carries no stereo (C drops it; the old code refused: 273 per 20000 mcule, the largest stereo bucket)
  instead of computing a parity (that gave 147 mismatches). Guard: if such a bond was dropped and another `/b` bond remains in the molecule, refuse - our tautomer groups can be
  incomplete next to it (mcule #10645: C `(H,13,14,15)`, Rust `(H,13,15)` plus a kept `b14-7-`); a distance-based variant gained nothing (an endpoint is almost always nearby).
  mcule_20000 17765 (+230), pubchem 17679/18000, inchi.sdf 387, mcule 1688/2000, alex_clark 91: 0 new mismatches (#18181 only).
  Real fix for #10645: the 1,5 hydrazone-N / ring-NH grouping (fused indole-like ring with two hydrazone N).
- 2026-12-04 (18): C=C/C=N stereo in molecules whose canonical symmetry info is unavailable (`c.symm.len() != m`, i.e. tautomeric molecules) no longer refuses when one end has
  constitutionally equivalent substituents: the bond is skipped (`sym_ends`) as in the non-tautomeric path, using the bare-graph orbits. In tautomeric molecules the equivalent
  substituents joined by a ring still refuse (cyclohexylidene acetic acid: C finds the arms diastereotopic through the 4-substituent, pubchem #5169 `b10-9-`); applying that refusal
  to non-tautomeric molecules cost 71 matches, so it is limited to them. Mismatch #785 (mcule: Rust (H,7,8) amidine group across an exocyclic C=C, C keeps NH) was hidden by the
  old refusal and is not hit any more. mcule_20000 17838 (+73), pubchem 17699/18000 (+20), inchi.sdf 387, mcule 1696/2000, alex_clark 92: 0 new mismatches (#18181 only).
- 2026-12-04 (19): refusal 10 (ring with NH and =N- plus an exocyclic donor; 183 per 20000 mcule) is lifted when (a) no plain ring N outside the groups sits two bonds from a
  group endpoint (C merges it through an alternating path that Rust misses: mcule #3606 C `(H,10,12,14)`) and (b) the molecule has no exocyclic C=C on a ring carbon (ring alternation
  interrupted, C groups differ: #3940 Rust over-merges `(H2,12,13,15)`, #7047 Rust finds `(H2,20,21,23)` where C has no group). Unconditional lift: +170 but 3 new mismatches (#3606, #3940,
  #7047); with both guards +159, none. mcule_20000 17997, pubchem 17699/18000, inchi.sdf 390, mcule 1710/2000, alex_clark 92: 0 new mismatches (#18181 only).
  The real fix is Kekule-independent alternation (BNS-style) of ring systems with exocyclic double bonds.
- 2026-12-04 (20): a lone B-/C- anion (borate, carbanion) is invisible to the tautomer stage (its charge is not passed to find_groups), so B(OH)2- and carbanion molecules with
  donors no longer hit refusal 3; C prints no mobile-H group on the borate OH and the charge stays in `/q-1`. mcule_20000 18030 (+33), pubchem 17699/18000, inchi.sdf 390, mcule 1717/2000,
  alex_clark 92: 0 new mismatches (#18181 only). Refusal 3 now: N+ iminium/pyridinium with conjugated NH donors (94 per 20000: C neutralises by removing the NH proton along the
  conjugated path, `/p+1`; needs BNS-style charge normalisation), N+/O- non-nitro pairs, P+/S+ with donors.
- 2026-12-04 (21): phosphonamide/phosphoramide N-H next to P=O: a d=2 pair {N with H, O} around a P centre (N-P single, P=O double) is merged into one group (C: `(H,8,9)` even for
  N-substituted N, unlike sulfonamides: mcule #1155, #667, #317 ...). The unrestricted version (any N-P-O/N pair) gave +98 but 4 mismatches on P=N compounds (phosphazenes, N between two P:
  #5219, #5757, #10026, #17930: C merges nothing there), so N must carry H and the O must be =O on the same P. mcule_20000 18101 (+71), pubchem 17699/18000, inchi.sdf 391, mcule 1732/2000,
  alex_clark 93: 0 new mismatches (#18181 only). Tried and rejected: hiding S+/O+/P+ charges from the tautomer stage (+3..7 matches, 3-6 mismatches).
- 2026-12-04 (22): two more d=2 merges, both mirrored from the C results: N-H next to P=S (thiophosphoramides, `(H,9,11)`: mcule #782, #2110, #2494; the N-P(=O) rule now accepts an S
  acceptor) and the O-H/=O pair of a sulfinic acid/sulfinate (`(H,3,4)/p-1`: mcule #98, #756, #1201; S(IV) is no centerpoint for N but is for O pairs). mcule_20000 18152 (+51),
  pubchem 17699/18000, inchi.sdf 391, mcule 1741/2000 (+9), alex_clark 93: 0 new mismatches (#18181 only). Remaining d=2 guards: N-S sulfinamide-like (716, 26 -> few), O-O around P/B.
- 2026-12-04 (23): the "unmerged unless an end ends in a group" rule for N-N pairs now covers d=2 and d=4 as well as d=3 (24 + 59 guard hits per 20000 mcule): +15 (18167).
  pubchem 17699/18000, inchi.sdf 391, mcule 1745/2000, alex_clark 93: 0 new mismatches (#18181 only). Same experiment for other pairs: d=3 N-O gives 2 new mismatches
  (#3297, #9993), d=4 N-O and d=4 O-O give nothing (they refuse again at the final group check or in later passes).
- 2026-12-04 (24): the "mobile-H endpoint substituent with symmetry mates" refusal on C=C/C=N bonds is narrowed to molecules with an N=N bond (mcule #1862: C `(H3,3,4,9,12)`, Rust misses
  azo N9 in the group - a grouping gap the old refusal hid) and, new, to molecules where symmetric endpoints coexist with >= 2 bond-stereo entries (#19178: tie-break between equivalent
  numberings). Unconditional lift: +105 with those two mismatches. Result: mcule_20000 18216 (+49), pubchem 17700/18000, inchi.sdf 393, mcule 1755/2000, alex_clark 94: 0 new mismatches
  (#18181 only). Lifting the NH2-with-tetra-stereo clause gains 1 and re-introduces #1666: kept.
  Open grouping gap: azo-hydrazone `NH-N=N-NH` (1,3 across the azo N pair) in C vs Rust.
- 2026-12-04 (25): a stereo bond end with constitutionally equivalent substituents (not stereogenic, `sym_ends`) no longer refuses just because other C=C/C=N bond stereo exists
  (only tetrahedral stereo, wedge bonds or a second symmetric end still refuse; 111 hits per 20000 mcule). Molecules with symmetric mobile-H endpoints still refuse there
  (inchi.sdf #883: symmetric bis-guanidine azine, C numbers `b11-9+` / fixed `8H`, Rust `b10-8+` / `9H`: tie-break between halves by the fixed-H layer).
  mcule_20000 18273 (+57), pubchem 17701/18000, inchi.sdf 393, mcule 1759/2000, alex_clark 94: 0 new mismatches (#18181 only).
- 2026-12-04 (26): the "quaternary centre in a polycycle" stereo refusal (`polyquat`, 52 hits per 20000 mcule; quinuclidinium/DABCO-type salts) is removed; the ordinary parity rules give C's
  result. mcule_20000 18313 (+40), pubchem 17724/18000 (+23), inchi.sdf 394, mcule 1761/2000, alex_clark 94: 0 new mismatches (#18181 only); `cargo test` green.
  Both remaining mismatches seen this session (#18181 mcule, #883 inchi.sdf with symmetric endpoints) are the same family: among automorphic numberings C picks the one with the
  lower-numbered tautomer group / fixed H first (#18181 `(H,12,15)` + `b13-9+`, Rust `(H,13,16)` + `b12-8+`; #883 `8H` vs `9H`), so the tie-break must run over the whole
  layer vector (h, then b/t), i.e. canonical search with the groups/stereo in the comparison, not only the connection table.
- 2026-12-04 (27): C=C/C=N bond stereo with a charged member no longer refuses when every charged atom is a saturated onium centre (N+/P+ with only single bonds) and the
  structure has no N/O/S-H donor, no mobile-H group, no net `/p` shift and no betaine (delocalised iminium/amidinium cations lose the bond stereo in C; quats with mobile-H groups move a
  proton, `/p+1`). mcule_20000 18323 (+10), 1 mismatch (#18181); pubchem slice (first 60 MB of Compound_029500001) 9780/9918, inchi.sdf 394, alex_clark 204: 0 new mismatches; `cargo test` green.
- 2026-12-04 (28, BNS/ring-alternation port, loop iteration 1): `taut::alt_tests` pins the current matching-based `alt_bond_set` / `are_alt_bonds` (benzene in both Kekule forms, sp3-interrupted ring,
  exocyclic C=O locking a ring atom, bond-kind sequences) so later replacement by a real BNS-style alternation can be checked unit-wise. No behaviour change: mcule_20000 18323 match, 1 mismatch (#18181), `cargo test` green.
  Next step: model exocyclic double bonds / charged centres in the alternation (refusal 10 guards (a)/(b), STATUS item 19) instead of the two guards.
- 2026-12-04 (29, BNS/ring-alternation port, iteration 2): refusal 10's "exocyclic C=C on a ring carbon" guard is now evaluated per donor/acceptor ring (`donor_acceptor_rings`, the C=C must sit on an atom of that ring)
  instead of anywhere in the molecule, a step toward per-ring-system alternation. mcule_20000 18325 (+2), 1 mismatch (#18181); pubchem slice 9780, inchi.sdf 394, alex_clark 204 unchanged; `cargo test` green.
  Next: replace the `near_ring_n` guard (plain ring N two bonds from a group endpoint, mcule #3606) by an alternating-path test over `alt_bond_set`.
- 2026-12-04 (30, BNS/ring-alternation port, iteration 3, negative result, no code change): tried replacing the `near_ring_n` guard (refusal 10) by "an alternating u-m-v path exists through `alt_bond_set` with the
  group endpoints as flex atoms": mcule_20000 18333 (+8) but brings back #3606 (pyrimidinone with exocyclic NH: C moves the H along the longer N8-C9=C15 / N10=C11-C12=O13 conjugated path, which the endpoint-flex
  matching does not see). Not committed. Real fix needs the proton/charge path search of `FindAccessibleEndPoints` over the whole conjugated ring system (BNS with group endpoints as sources/sinks), not a ring-bond matching.
  Next: port that search (alternating path from a donor endpoint to an acceptor endpoint over all conjugated bonds, length-unbounded) as `taut::bns_path` and test it first on the `alt_path` call sites.
- 2026-12-04 (31, BNS/ring-alternation port, iteration 4, negative result, no code change): `alt_path` already is a depth-64 alternating-path search; a separate `bns_path` is not needed. mcule_20000 #3606 shows what it lacks:
  C yields `(H,11,13)(H,10,12,14)` (ring =N- N10 joins the carbamate group {12,14}, the lactam group {11,13} stays separate), Rust finds {11,13} and {12,14} but no N12->N10 path (no `ALT` debug line), because
  in C's BNS the t-group is a vertex and the flow can enter an endpoint of one group and leave through another endpoint. Experiment: letting `alt_path` hop to the other endpoints of the group of a reached endpoint
  (after a decrease step): mcule_20000 18242 (-83 matches, 0 new mismatches): the extra paths hit existing refusal guards (they only trigger "unmerged pair" refusals, the merge side does not use them). Reverted.
  Next: make the pair-merge side consume group-hop paths (merge the hop's endpoints and the target into one group) before enabling the hop, and test on #3606/#3940/#7047 first.
- 2026-12-04 (32, BNS/ring-alternation port, iteration 5): `alt_path` gets a BNS-style t-group vertex (`hop` flag): an increase step into an endpoint of a tautomeric group takes its capacity from the group
  (not from the bond orders), and the flow may leave through any other endpoint of that group (continuing with a decrease step). Used only by the new merge rule: a plain ring `=N-` (no group, valence 2)
  two bonds from a group endpoint that the ordinary path search does not reach is merged into that group when a hop path exists. mcule_20000 #3606 now gives C's `(H,11,13)(H,10,12,14)`.
  mcule_20000 18326 (+1), 1 mismatch (#18181); pubchem slice 9780, inchi.sdf 394, alex_clark 204: unchanged; `cargo test` green.
  Next: with `hop` available, retry removing the `near_ring_n` guard (refusal 10): lift it when the hop-aware path search explains the near N, and check #3940/#7047 stay unsupported or correct.
- 2026-12-04 (33, BNS/ring-alternation port, iteration 6): the `near_ring_n` guard of refusal 10 (plain ring N two bonds from a group endpoint; it was a stand-in for the missing group-hop path) is removed now that
  the t-group hop merge (iteration 5) covers mcule #3606. mcule_20000 18334 (+8), 1 mismatch (#18181); pubchem slice 9780, inchi.sdf 394, alex_clark 204 unchanged; `cargo test` green.
  Refusal 10 now only fires for a donor/acceptor 6-ring with an exocyclic C=C on one of its own atoms (#3940, #7047 family).
  Next: model that case: alternation of a ring with an exocyclic C=C (the exocyclic double bond locks its ring carbon), so refusal 10 can be replaced by an `alt_bond_set` ring test.
- 2026-12-04 (34, BNS/ring-alternation port, iteration 7): refusal 10 (donor/acceptor 6-ring with an exocyclic C=C) is removed. Its two victims were over-merges by the `sp2_mid` d=2 rule, which accepted
  any carbon middle atom with *some* double bond, including an exocyclic C=C to a third carbon (mcule #3940: N12-C10(=C9)-N13 merged, C keeps `(H,13,15)`; #7047 likewise). `sp2_mid` now ignores a middle-atom
  double bond that goes to a carbon outside the ring (neither end, not a ring bond). (The strict version, double bond must go to an end, costs 84 mismatches: aromatic Kekule forms need the loose rule.)
  The hop-merge rule also requires the plain ring N to carry no H. mcule_20000 18337 (+3), 1 mismatch (#18181); pubchem slice 9780, inchi.sdf 394, alex_clark 204 unchanged; `cargo test` green.
  Remaining tautomer refusals: reason 7 (guards on pairs 3-4 bonds apart), 9 (carbon-free rings), 11/12 (hypervalent S), 3 (charges). Next: attack reason 7 with the hop-aware `alt_path`
  (a pair that `alt_path` reaches only through a group hop is a merge, not a guard hit) and print the reason-7 buckets by (d, element pair) to pick the largest.
- 2026-12-04 (35, BNS/ring-alternation port, iteration 8, negative result): profile of refusal 7 on mcule_20000 (TAUT_DEBUG `GUARD` lines): d=3 N-N 94, d=4 N-O 82, DEFER4 49, d=4 N-N 43, d=4 O-O 21, d=3 N-O 20, d=4 O-N 11.
  Experiment: merge a skipped d=3/4 N-N pair when one end is in a group and a hop-aware `alt_path` connects it to the other end: mcule_20000 18364 (+27) but 73 mismatches (142 records hit it;
  right in ~15%: e.g. (donor N-H) + (group of 2, plain N) at d=3 is BAD 39 / OK 7). A hop path therefore exists far more often than C actually merges; C's rule needs the real BNS flow
  (maximum flow with the group vertex capacities, not any alternating path). Reverted. `inchi-simple` now prints `REC <n>` on stderr under TAUT_DEBUG so per-record debug lines can be attributed.
  Next: replace the existence test by an actual max-flow: build the BNS graph (atoms + one vertex per group, bond capacities from the bond order, endpoint-group edges) and test whether the added
  acceptor/donor pair raises the max flow; compare against the SKIPHOP labels (OK/BAD per record) before touching the guards.
- 2026-12-05 (36, BNS/ring-alternation port, iteration 9, evidence, no Rust change): instrumented C (`scripts/build_c_trace.sh`: `RegisterEndPoints` trace under TAUT_TRACE) run over the 142 mcule records
  of the SKIPHOP experiment (27 where merging was right, 115 wrong). Merge sources in C (`ichitaut.c` lines): 4527 = the 1,3 pass (always, 142/142); 5885 = `nGet15TautIn6MembAltRing`
  (OK 10 / BAD 12); 5988 = `nGet12TautIn5MembAltRing` (OK 10 / BAD 11); 6248 = `nGet14TautIn5MembAltRing` (2/2); 6203 = `nGet14TautIn7MembAltRing` (0/1); `nGet15TautInAltPath` never fires.
  So C's longer shifts are the fixed ring-size templates, not a generic flow: the earlier "needs real max-flow" note is wrong. Templates fire in 37% of the right-merge records vs ~10% of the
  wrong ones: the SKIPHOP over-merge came from not requiring a template (ring size + `bIsCenterPointStrict` centrepoints + `are_alt_bonds`). The 6-ring (1,5) and 5-ring (1,2) handlers cover ~all of it.
  Next: port `nGet15TautIn6MembAltRing` + `nGet12TautIn5MembAltRing` (read the C first, gated on "1,3 pass made no change" as the C does; `are_alt_bonds`/`alt_bond_set` exist), then merge a skipped d=3/4 pair
  only if a template reports it. Use `/tmp/.../rows.txt`-style OK/BAD labels: per-record merge lists from the trace give the exact C endpoint sets to compare with.
- 2026-12-05 (37, BNS/ring-alternation port, iteration 10, evidence, no code change): read `ichitaut.c`: the "6-member ring" template (line ~5850, `nGet15TautIn6MembAltRing`) is the 4-pyridinol rule (already ported as
  `pyridinol_pair`); the "5-member ring" template (~5920, `nGet12TautIn5MembAltRing`) is the pyrazole/azole N-N rule (Rust: `mergd`, d<=1), both gated by valence-2 ring atoms of the same ring system,
  endpoint valence 3, bond single/TAUTOM/ALT and `1 == nMobile + nMobile2` when neither atom is an endpoint yet. They explain adjacent N-N merges, not the d=3/4 pairs.
  Experiment: accept an unmerged d=2..4 N-N pair even when an end is in a group (drop the final skipped3 check): mcule_20000 18457 (+120 matches) but 18 mismatches (202 supported records hit it, 17 BAD;
  right in 92%). The BAD ones (#979 #5130 #5757 #7047 #8618 #9936 #10929 #11106 #12162 #12825 #14894 #15181 #15672 #15867 #16081 #17356 #19036) are all cases where C merges a plain =N-/N-H into a group
  or two groups ((H2,11,13,14,16), (H,11,12,15), (H2,7,8,9) ...); pair features (d, H counts, group sizes, ring membership) do not separate them from the 185 right ones.
  Not committed (rule: 0 new mismatches). Next: use `scripts/build_c_trace.sh` on the 17 BAD records to see which template registers the merged endpoints (probably `nGet15TautInAltPath` or the 1,3 pass via
  C's different bond marking), then port that template and merge only what it reports.
- 2026-12-05 (38, BNS/ring-alternation port, iteration 11): C structure confirmed from `ichi_bns.c:5583`: `MarkTautomerGroups` is called again while it reports changes; each call runs the 1,3 pass(es) and, only if
  they changed nothing, the ring templates, whose `RegisterEndPoints` + `SetTautomericBonds` feed the next call's 1,3 pass (C trace of the 17 BAD records: 1,3 registrations like `2 11` come right after a 5-ring
  template `2 3`). Rust now does the same loop: `find_groups` repeats {1,3 passes, pair stage} up to 3 rounds; after d=1 (azole) pair merges the bonds of the 5-membered rings through the pair are marked
  tautomeric, which the next round's 1,3 pass honours. mcule_20000 18343 (+6), 1 mismatch (#18181); inchi.sdf 395 (+1); pubchem slice 9780, alex_clark 204 unchanged; `cargo test` green.
  Still open (the 17 BAD records of the skipped-pair experiment, e.g. #979: pyrazole group {N2,N3} + lactim group {O10,N11} joined through C1): in round 1 the 1,3 pass sees both groups on centrepoint C1 but
  `find_accessible` does not connect N11 to N2, because its alternating path ends at N3 (same group as N2) and the target must be the very atom; trying `hop` there changed nothing. C's FindAccessibleEndPoints works on the
  BNS with group vertices and tautomeric bonds as flexible, so the next step is to give `find_accessible`/`alt_path` the `taut_bond` set (a taut bond may be single or double) and accept any endpoint of the target's group.
  Then drop the final skipped3 check (+120 matches, 18 mismatches pending this).
- 2026-12-05 (39, BNS/ring-alternation port, iteration 12): `alt_path`/`connected`/`find_accessible` now know the tautomeric bonds found so far (`taut_bond`): such a bond may be single or double
  (up and down steps both allowed), and an alternating path that reaches any endpoint of the target's group (not the target atom itself) counts, as in C's BNS where the t-group is a vertex.
  Used by the 1,3 pass's `find_accessible` only (the pair-stage guards keep the old strict search). mcule_20000 18356 (+13), 1 mismatch (#18181); inchi.sdf 396 (+1); pubchem slice 9780, alex_clark 204 unchanged;
  `cargo test` green. With the final skipped3 check dropped on top: 18470 but 10 mismatches (was 18): #5130 #5757 #7047 #9936 #10929 #11106 #12825 + 3 more; #979, #8618, #12162, #14894, #15181, #15672, #15867,
  #16081, #19036 are now right. Next: look at those residual cases with the C trace (they merge a plain =N-/N-H into a group where the 5-ring templates do not fire: probably the 6-ring/7-ring templates or
  the 1,3 pass over a ring with an exocyclic C=O), then drop the final check.
- 2026-12-05 (40, BNS/ring-alternation port, iteration 13, evidence, no code change): classification of the 10 mcule records that stay wrong when the final skipped3 check is dropped (+114 matches pending):
  (a) same groups as C but other numbering (the automorphic tie-break family of #18181/#883): #5130 `(H,21,23,24)` vs `(H,22,25,26)`, #5757, #15672: need the layer-aware canonical tie-break, not grouping;
  (b) C merges one more endpoint through the 1,4 ring template in a 5-ring (`nGet14TautIn5MembAltRing` -> `Check7MembTautRing`, `TAUT_TROPOLONE_5`, ichitaut.c ~6238; i1/i2 adjacent ring atoms in a ring system of
  >= 5 atoms, endpoints attached to them *outside* their ring system (`TAUT_RINGS_ATTACH_CHAIN`), bonds single/double/taut/alt, `nMobile` rule in both directions, then a DFS 5-cycle test): #11106 `(H,16,18,20)`
  vs Rust `(H,18,20)`, #15181 `(H,20,22,23)` vs `(H,22,23)`; the Rust stand-in is `tropolone_like` + the `exo_end` d=3 guard;
  (c) under-merges with a 3-endpoint 1,3 registration `10 14 15` (#9936), or 1,3 + 5-ring azole (#10929), or four 1,3 steps in a row (#12825 `(H,10,11,12,13)`): Rust's second/third 1,3 round misses a link;
  (d) over-merges: #14894 (Rust adds N23 to `(H,21,22)`, C registers only `15 23` once) and #7047 (C has no group, Rust `(H,20,21)`).
  Next: port `Check7MembTautRing`/`DFS_FindTautInARing` for the 5-ring 1,4 case faithfully (replaces `tropolone_like` for d=3), validate on #11106/#15181; then look at (c) with `scripts/build_c_trace.sh`.
- 2026-12-05 (41, BNS/ring-alternation port, iteration 14): the 1,4 ring template (`nGet14TautIn5/7MembAltRing` -> `Check7MembTautRing`) is ported as `taut::tropolone_template`: endpoints o1/o2 on adjacent ring atoms A, B
  (bonds o1-A, o2-B not ring bonds), a simple ring path A..B of 4 (5-ring) or 6 (7-ring) bonds the long way round, the chain o1-A..B-o2 alternating (`are_alt_bonds_j`: C's return value = type of the last bond,
  4/8 if undetermined; ring bonds in `alt_bond_set` count as alternating) and C's donor/acceptor pattern test on j (single at o2: o2 donor or endpoint, o1 acceptor or endpoint; double: reverse). A d=3 pair that
  passes now merges (before: refused, or left to the guard). mcule_20000 18364 (+8), 1 mismatch (#18181); `InChI_TestSet_ext.sdf` 415 (+19); pubchem slice 9780, alex_clark 204 unchanged; `cargo test` green.
  Acceptor is approximated as "not donor". Not yet done: the template's centrepoint test (`bIsCenterPointStrict` on the ring atoms) and the final `bExistsAnyAltPath` unless both ends share a group.
  Next: retry dropping the final skipped3 check (+114 matches, 10 mismatches before this iteration), then look at the (c) under-merge records.
- 2026-12-05 (42, BNS/ring-alternation port, iteration 15): the 1,4 ring template now runs as its own check on every d=3 donor/acceptor endpoint pair, before the alternating-path search (C's template does not use it:
  `ichitaut.c` ~6040-6250), with C's caller pre-checks: the two exocyclic bonds as marked (tautomeric bonds from the 1,3 pass count as 8; both plain single or both plain double -> skip) and the two-way
  `nMobile` test; tautomeric bonds (`taut_bond`) enter the chain's alternation test (mcule #11106 and #15181 need this: `N7=C3 .. C2=O20` is `2,1,2,1,8,8`). mcule_20000 18366 (+2), 1 mismatch (#18181); inchi.sdf 415; pubchem
  slice 9780, alex_clark 204 unchanged; `cargo test` green.
  Known gap, stand-in in place: C ends the template with `bExistsAnyAltPath` (BNS) when the two endpoints are in different groups. Records #6915 and #8494 pass every Rust test but C does not merge (C trace: no 5-ring template
  registration); Rust's `connected(.., Some(taut_bond), ..)` finds a path there too, so the stand-in rejects chains that run through two adjacent atoms of one group (azole pair N-N) instead. The faithful fix is
  the BNS flow with group vertices. Caller conditions not yet ported: ring atoms A/B `bIsCenterPointStrict`, valence 3, not yet an endpoint, bond A-B single/taut/alt, path atoms centrepoints.
  Dropping the final skipped3 check now gives 18481 with 11 mismatches (#5130 #5216 #5757 #7047 #7271 #9936 #10929 #12825 #14894 #15672 + #18181); #5130/#5757/#15672/#18181 are the numbering tie-break family.
  Next: look at #5216 and #7271 (new with this change) and the under-merge records #9936/#10929/#12825 with the C trace.
- 2026-12-05 (43, BNS/ring-alternation port, iteration 16): `tropolone_template` returns the bonds of the chain it matched (o1-A, the ring path, B-o2); they are marked tautomeric like C's `SetTautomericBonds(BondPos)`
  and trigger another round of the 1,3 pass. mcule #5216 (7-ring: `{N4,N5,O1}` then the 1,3 pass joins `N19` through C2=O1) and #7271 now follow C once the skipped-pair check is dropped.
  mcule_20000 18369 (+3), 1 mismatch (#18181); inchi.sdf 415, pubchem slice 9780, alex_clark 204 unchanged; `cargo test` green.
  With the final skipped3 check dropped: 18483 (+114) but 9 mismatches left: #5130 #5757 #15672 #18181 (numbering tie-break family), #7047 and #14894 (over-merge), #9936 #10929 #12825 (under-merge).
  Next: these 5 non-tie-break records with the C trace: #14894 (Rust adds N23, C registers `15 23` only), #7047 (C: no group), #9936 (`10 14 15` three endpoints), #10929, #12825 (four 1,3 steps).
- 2026-12-05 (44, BNS/ring-alternation port, iteration 17): the directly-bonded endpoint merge (`d <= mergd`, Rust's version of the pyrazole template `nGet12TautIn5MembAltRing`) now requires the bond to lie in a
  5-membered ring (C's DFS looks for a cycle of length 5). mcule #14894 (benzotriazepine, 7-ring N23-N24 next to an amidine group) showed the old rule merged N-N pairs in any ring size.
  No change in the current numbers (mcule_20000 18369, 1 mismatch #18181; inchi.sdf 415, pubchem slice 9780, alex_clark 204; `cargo test` green), but with the final skipped3 check dropped #14894 is right:
  18483 with 8 mismatches (#5130 #5757 #15672 #18181 tie-break family; #7047 over-merge via the 4-pyridinol rule `PAIR d=4 pyr=true`; #9936 #10929 #12825 under-merge).
  Next: #7047 (C: no group at all, Rust merges (5,22) with `pyridinol_pair`: check `Check6MembTautRing` pre-conditions against the C trace, there is none = template did not fire) and the three under-merges.
- 2026-12-05 (45, BNS/ring-alternation port, iteration 18, loop): the pyridinol guard (exocyclic C=C on the tolerated non-alternating side, 12e4239) fixed #7047. d=2 pairs merged in the pair stage (e.g. `p_mid`, N-P=S) now mark the two bonds
  through the centrepoint tautomeric and trigger another 1,3 round, and a d=2 pair through a P whose bond to an end is already tautomeric merges (`taut_mid`): C's second registration `10 14 15` in mcule #9936, and #12825.
  With the final skipped3 check kept: mcule_20000 18384 (+14), 1 mismatch (#18181); inchi.sdf-ext 415, pubchem slice 4377/4463 unchanged; `cargo test` green.
  With the skipped3 check dropped: 18486 (+102 more) but 5 mismatches: #5130 #5757 #15672 #18181 (numbering tie-break family) and #10929 (under-merge, 1,3 + 5-ring azole); InChI_TestSet_ext 418 (+3), no mismatch. Check stays until the tie-break family or #10929 is solved.
  Next: #10929 with the C trace; then the layer-aware canonical tie-break for #5130/#5757/#15672/#18181.
- 2026-12-05 (46, BNS/ring-alternation port, iteration 19, loop): the 1,3 pass collects the endpoints of a centrepoint like C (`ichitaut.c` ~4420): a bond in the alternating set (`alt_bond_set`, C's BOND_ALTERN) counts as
  tautomeric ("tautomeric or alternating bond" branch: donor if group/H-donor, acceptor if neutral valence > valence), not as single/double. mcule #10929 (pyrazolo[3,4-b]pyridine: C registers `13 14` then `11 13`, the
  pyridine N joins through the alternating C12-N11 bond) now follows C.
  With the final skipped3 check kept: mcule_20000 18391 (+7), 1 mismatch (#18181); inchi.sdf-ext 415, pubchem slice 4377/4463 unchanged; `cargo test` green.
  With the check dropped: 18493 but 5 mismatches (#5130 #5757 #15672 #18181 tie-break family, and new #14022).
  Next: #14022 with the C trace, then the tie-break family.
- 2026-12-05 (47, BNS/ring-alternation port, iteration 20, loop): the alternating-bond rule of iteration 19 is not applied to ring systems that contain a phosphorus atom (`p_ring`): mcule #14022 (1,3,5-triazaphosphinine with P=N, N=C, C=N)
  is no alternating ring in C (C registers only `8 10`, the amidine N=C-NHEt), while Rust's alternation set ran through the P ring and joined the ring N atoms.
  With the final skipped3 check kept nothing changes: mcule_20000 18391, 1 mismatch (#18181); inchi.sdf-ext 415; pubchem slice 4377/4463; `cargo test` green.
  With the check dropped: 18493 (+102) and 4 mismatches, all of the numbering tie-break family (#5130 #5757 #15672 #18181); no tautomer-grouping mismatch is left in mcule_20000, inchi.sdf-ext is 418 with no mismatch.
  Next: the layer-aware canonical tie-break for #5130/#5757/#15672/#18181 (same groups as C, other numbering: probably the tautomeric-group vertex in the canonical ranking), after that drop the skipped3 check.
- 2026-12-05 (48, canonical tie-break, iteration 21, loop, evidence only, no code change): the four tie-break records (#5130 #5757 #15672 #18181) differ from C with stereo ignored too (C `-SNon`), so the cause is `canonicalize_taut`,
  not the stereo layers. #18181 (two symmetric carbamate sides, group on one): C numbers the group side low (`(H,12,15)`), Rust high (`(H,13,16)`): `canonicalize_taut` refines the graph with the t-group vertex in it
  (`refine(&adj2, ..)`), so adjacency to the (highest ranked) t vertex splits the symmetric cell and puts the group side *last* before any search choice.
  Tried (reverted): (a) ranking t-vertex neighbours as lowest in the refinement key: fixes #18181 but 4 new mismatches (#3056 #5020 #8416 #8681 mcule, #853 ext), because in those the fixed-H layer must decide the side first
  (#5020: C puts the fixed H on the *low* atoms `h5,7,8` and the group high `(H,9,10)`); (b) refining on the bare graph only (t vertices as isolated, leaf test on the full graph) with the leaf order (t-group CT, H) : 6 mismatches and
  ext 395; the same with (H layer, t-group CT) order: mcule 18389, 2 new mismatches (#396 `(H,2,5)(H,3,4)` vs one group, #7888) and ext 396 (search size: 19 more TooSymmetric). So the faithful fix needs C's real order of levels
  (fixed-H layer before the t-group CT, with the t-group part compared on the numbering inside the atom-CT orbit) and a bare-graph refinement with orbit pruning; not a one-line tie-break rule.
  State unchanged: mcule_20000 18391 / 1 mismatch (#18181), skipped3 check kept.
  Next: read C's `GetBaseCanonRanking` tautomeric branch (`ichican2.c`, `Ct_Base`/`Ct_NoTautH` comparison order) before touching `canonicalize_taut` again; alternatively refuse (Unsupported) the records where a t-group endpoint has an automorphic
  mate whose numbering the Rust search cannot rank (turns the 4 tie-break mismatches into refusals and lets the skipped3 check be dropped: +102 matches, 0 mismatches expected).
- 2026-12-05 (49, tie-break refusal, iteration 22, loop): the final skipped3 check (refuse a structure with an unmerged d<=4 N-N pair whose ends are in a group) is dropped, and the tie-break family is refused instead of guessed:
  a t-group endpoint that has a symmetric mate (same `st_symm` orbit, i.e. same bare orbit and fixed H) outside every group returns `Unsupported::Tautomer` (C puts the group on the side its t-group CT tie-break picks, the Rust search does not;
  with the fixed-H layer different, as in #5020, C lets the H layer decide and the search matches, so those stay supported).
  mcule_20000 18493 (+102), 0 mismatches (#18181 and #5130 #5757 #15672 are refused now); inchi.sdf-ext 418 (+3), 0 mismatches; pubchem slice 4377/4463 unchanged; `cargo test` green.
  Next: the refused tie-break records need `ichican2.c`'s level order (fixed-H layer before the t-group CT); other mcule slices and the 2000-record pubchem slices as a wider regression check for the dropped check.
- 2026-12-05 (50, wider regression, iteration 23, loop): full Compound_029500001_030000000 (62,409 records, 7 slices of 10,000) with the skipped3 check dropped: 3 mismatches, all present before the drop too: #52086 (tautomer), #58905 (P(III) stereo `32?`
  expected by C), #59685 (3 stereocentres, parities `t16-,18+,20+` vs Rust `16-,18-,20-`). #52086 (4-aminopyridine with a carboxylic acid: group `(H2,9,11)(H,12,13)`) was an `alt_bond_set` bug: edges to terminal atoms were dropped even when
  the terminal atom is a group endpoint (the COOH `=O`/`-OH`), so the carboxyl carbon was unmatched and no ring bond came out alternating once the COOH group existed; edges to terminal flex atoms are kept now.
  mcule_20000 18498 (+5), 0 mismatches; inchi.sdf-ext 418; pubchem 4463-slice 4377; full pubchem per-slice matches 9864/9829/9909/9898/9892/9518/2214 (+7 over the previous binary), 2 mismatches left (#58905, #59685: stereo, not tautomer); `cargo test` green.
  Next: the two stereo mismatches (P(III) `?` parity of #58905; #59685 parity of a bridged tricyclic), then the refused tie-break records (needs `ichican2.c` level order).
- 2026-12-05 (51, stereo of pseudo-asymmetric P, iteration 24, loop): pubchem #58905 (P(III) with N(iPr)2 and two equivalent O-CH(CH3)Ar arms whose stereocentres have opposite parities): C lists the P as `32?` next to `17-,18+` (meso-like, no `/m /s`).
  A pyramidal P/As/S centre without wedge whose neighbours contain exactly one equivalent pair is remembered (`p_pseudo`, with the orbits of the atoms behind the pair); when the stereocentres of that orbit are balanced (meso) the centre is listed `?`,
  and the meso output path accepts a `?` that comes only from such centres (`pseudo_p`). mcule_20000 18498, inchi.sdf-ext 418 unchanged; full pubchem: +1 match over the 7 slices, 1 mismatch left (#59685, stereo parities of a bridged tricyclic); `cargo test` green.
  Next: #59685 (`t16-,18+,20+` vs Rust `16-,18-,20-`), then the refused tie-break records.
- 2026-12-05 (52, stereo parity geometry, iteration 25, loop): pubchem #59685 (bridged tricyclic, three wedged centres): C scales every neighbour vector to unit length before the parity (`STEREO_CENTER_BONDS_NORM`, `ichister.c` ~4010, wedge z = xy bond length first);
  Rust used the raw vectors. With the centre outside the hull of the neighbours (three in-plane neighbours in a half plane, wedge opposite) the unnormalised volume can have the other sign (explicit H drawn shorter than the C-C bonds).
  The neighbour vectors are normalised now (also the implicit-H direction as the negated sum). Per-centre check: single-wedge variants of #59685 agree with C for all three centres.
  mcule_20000 18498, inchi.sdf-ext 418, pubchem 4463-slice unchanged; full pubchem (62,409): 0 mismatches in all 7 slices (+1 match); `cargo test` green.
  State: no mismatch left on any corpus here (mcule_20000, ext, full pubchem). Remaining work is coverage: the refused records (mcule_20000 1502, ext 1771: charges, metals, isotopes, odd stereo, tautomers needing full BNS, the t-group tie-break family).
  Next: biggest refusal classes by count (`unsupported reasons` in `diff_inchi.py`), starting with Tautomer (471 before the latest steps).
- 2026-12-05 (53, coverage survey, iteration 26, loop, no code change): mcule_20000 refusals (1502): Stereo 622, Tautomer 340, Charge 312, OddBond 118, Metal 108, TooSymmetric 2. `NeedsBns` codes of the Tautomer refusals (`TAUT_DEBUG=1`):
  7 = 183 (pair-stage guard / defer: d=4 N-O 78, DEFER4 44, d=4 O-O 21, d=4 N-S 8, d=3 N-O 13, rest <5 each), 3 = 129 (charges outside the supported classes), 12 = 8 (S-H hypervalent), 5 = 5 (N(=O)=O), 11 = 5 (S(IV)=N), 9 = 1.
  Samples of the d=4 N-O refusals (#215, #928, #1443, #1775, #2108, #2235) are fused/poly-heterocyclic (pyrazolo-pyrimidinones, 2-aminopyrimidinones, thiazolo-pyrimidines, triazinones) where C chains several ring templates:
  trace lines `5887` (the 4-pyridinol/`Check6MembTautRing` rule, repeated per ring after each re-run of `MarkTautomerGroups`), `5990` (azole 1,2 template) and the 1,3 pass `4529` (e.g. #215: `2 3 11`, `3 5`, `5 11`, `8 9`, `9 11`).
  So the next step is not another guard: it needs the faithful `Check6MembTautRing` (BNS alternation on the ring system incl. already tautomeric bonds, `bExistsAnyAltPath` with group vertices) applied once per re-run of the 1,3 pass, as the 5-ring template already is.
  Next: port the per-ring 6-membered handler loop of `MarkTautomerGroups` (ichitaut.c ~5800-5900) so `pyridinol_pair` runs after every group change with tautomeric bonds marked; validate on #1775 (2-amino-pyrimidin-4-one: `5 10` after `1 3`/`3 5`) first, the smallest.
- 2026-12-05 (54, 1,3 pass entry on alternating bonds, iteration 27, loop): the centrepoint entry test of the 1,3 pass now accepts an alternating bond to the centrepoint (`alt_bond_set`, not in a ring system with P), as C does
  (`ichitaut.c` ~4388: bond type DOUBLE, ALTERN, ALT12NS or TAUTOM); iteration 19 had applied that only to the endpoint scan. mcule #1775 (2-amino-pyrimidin-4-one: C registers `1 3`, `1 3 10`, `3 5`, then the ring rule `5 10`):
  once O1/N3/N10 form a group, the ring bonds alternate and N3-C4-N5 becomes a 1,3 step through C4.
  mcule_20000 18556 (+58), 0 mismatches; inchi.sdf-ext 421 (+3), 0 mismatches; full pubchem (62,409) 59,979 matches (+63), 0 mismatches; `cargo test` green.
  Next: re-survey the NeedsBns(7) refusals (d=4 N-O, DEFER4) with the new numbers; the 4-pyridinol per-ring loop only if refusals of that kind remain.
- 2026-12-05 (55, d=4 pairs between existing groups, iteration 28, loop): a d=4 pair whose ends already sit in two different groups is left unmerged (`skipped4`) instead of refused when no member of one group is directly bonded to a member of the other
  (mcule #2108: lactam group `(H,13,14)` and the aminopyrimidine group `(H2,10,11,12)` joined by an enaminone path O=C-C=C-N: C does not merge them, no template fires).
  The directly-bonded exception keeps #15401 refused: there C merges the groups of N7 and N8 (azole N-N in a 5-ring, trace `5990`) but the Rust alternating-path test fails for the pair (strict and with tautomeric bonds) because the
  path has to pass through the group vertex of the C=O/N-H lactam (N8~O10 via C9); that needs the BNS flow with group vertices.
  mcule_20000 18571 (+15), 0 mismatches; inchi.sdf-ext 421; full pubchem 59,983 matches (+4), 0 mismatches; `cargo test` green.
  Next: re-survey NeedsBns(7) (DEFER4 and d=4 N-O remain); #15401's N-N-through-lactam merge needs the group-vertex alternating path.
- 2026-12-05 (56, DEFER4 dropped, pyridinol path marking, iteration 29, loop): (a) the refusal "a skipped d=4 pair whose end takes part in another merge" (`DEFER4`) is gone; (b) a pair merged by the 4-pyridinol rule marks every bond on the length-4 paths
  between its ends tautomeric (C's `SetTautomericBonds`, trace line 5887) and the 1,3 pass runs again (mcule #10156: C `1 5` by the ring rule, then `5 7` through the now alternating C6); (c) P(V) ring systems are not alternating in C:
  `sp2_mid` is off when either end lies in a ring system with a P atom (`p_ring`, hoisted out of the pass loop), and `pyridinol_core` refuses P as the ring N or on the ring path (P as the oxo-bearing atom is fine: mcule #10815,
  phenophosphazine `P(=O)H`, C merges `O,N` by the ring rule; #14022 is the P-on-the-path case).
  mcule_20000 18595 (+24), 0 mismatches; inchi.sdf-ext 421; full pubchem 59,990 matches (+7), 0 mismatches; `cargo test` green.
  Next: re-survey NeedsBns(7) (d=4 N-O, d=3 N-O left) and the charge classes (NeedsBns(3): 129 records).
- 2026-12-05 (57, azole N-N through a lactam group, iteration 30, loop): a directly bonded pair in a 5-ring (`bond_in_5ring`) with one end in a group and the other free is also tested with the group-aware alternating path (`hop`, tautomeric bonds):
  mcule #673/#3104 (pyrazol-3-ones: C registers the amide `4 6`, then the azole N-N `3 4`) pass; and pairs already joined by merges found earlier in the same pair stage are skipped (groups are only applied after the loop), so the
  following d=3 N-O pair (N-N-C=O) no longer hits the guard. The 5-ring condition matters: without it hydrazine N-N (InChI_TestSet_ext #1545) was merged.
  mcule_20000 18604 (+9), 0 mismatches; inchi.sdf-ext 421; full pubchem 59,991 matches (+1), 0 mismatches; `cargo test` green.
  Still open: #15401 (both N-N ends already in groups: the group-aware search failed for it), d=4 N-O (42), d=4 O-O (9), charges (NeedsBns(3): 129).
- 2026-12-05 (58, 4-pyridinol rule without the alternating-path search, iteration 31, loop): (a) the 4-pyridinol test runs on its own for every d=4 donor/acceptor pair (`pyr_standalone`), like the 1,4 template, instead of only inside the alt_path branch;
  (b) its final donor test accepts a group member as the ring N / oxygen (`flex[n]`, `flex[o]`: the mobile H of the lactam group counts), mcule #14021 (ring N8 in a group, C `5887 15 8`);
  (c) a d=4 pair with exactly one end in a group is left unmerged unless the free end is a 1,3 neighbour of a group member (then the ring rule may merge first and the 1,3 pass takes the free end: #17550 `5887 23 3` then `3 21`).
  mcule #3493/#10758/#10064/#11056/#17454 etc. (4-hydroxy-2-pyridones, 1,2,5-oxadiazinones, ...) follow C.
  mcule_20000 18645 (+41), 0 mismatches; inchi.sdf-ext 421; full pubchem 61,209 (+18), 0 mismatches; `cargo test` green.
  CORRECTION: the full-pubchem totals quoted in entries 50-57 were mis-summed; the per-slice numbers are right (61,191 before this entry), the "59,9xx" totals are wrong.
  Still open: #15401 (both N-N ends in groups), #17550 (the ring rule for `O23,N3` in the pterin does not fire in Rust although the trace shows it), remaining d=4 N-O (~15), d=4 O-O, charges (NeedsBns(3): 129).
- 2026-12-05 (59, neutralised iminium cations, iteration 32, loop): a lone N+ (valence 4, one double bond, no H, no other charge, no explicit-H atoms) in a molecule with exactly one N-H/O-H/S-H donor atom is neutralised like C does:
  an alternating path N+=a-b=c-...-D(H) over C/N atoms (O/S only as the end donor; B/P on the path: C keeps `/q+1`, ext #663) is flipped, the donor loses its H and the proton count `/p+1` goes up
  (mcule #266 `C/[N+](=C/C1C=CNC=1)/C` -> `/p+1`, #520). Bonds that became double by the shift were single in the input and are no stereo bonds in C (`imin_bonds`; without that the neutral C=C gave a spurious `/b`).
  mcule_20000 18668 (+23), 0 mismatches; inchi.sdf-ext 430 (+9), 0 mismatches; full pubchem 61,209 unchanged, 0 mismatches; `cargo test` green.
  Tried: dropping the single-donor condition (+8 mcule, +0 ext) gives 5 ext mismatches (#595 #831 #2000 #2001 #2015: with several donors C merges the tetrazole/amide groups into one `(H2,...)` group across the cation): needs the t-group stage on the charged structure.
  Next: the other charge classes (N+(C1,C2,N1) 16, S+ 7, quaternary P+ 3, N+ with O-: nitrones/N-oxides 8 on mcule) and the multi-donor iminium case.
- 2026-12-05 (60, cations that keep their charge, iteration 33, loop): (a) the iminium neutralisation also runs when the other donor atoms are isolated (all their neighbours, apart from the cation, carry only single bonds, `others_isolated`): mcule #520
  (`[N+]1(C)NC(NC=1SC)(C)C`: one NH reachable, the other NH sits between N+ and a CMe2); (b) the tautomer stage accepts an N+ onium (valence >= 3 heavy neighbours, no H, no negative charge anywhere) as long as every donor in the molecule is isolated
  and none is a thiol (`onium_n` in `find_groups`): such cations keep `/q+1` in C (#596 `[N+]1(CCO)C=CSC=1`, #1381 N-NH2, #1022 DABCO-type). With any acidic or mobile-H donor (COOH, amide/carbamate N-H, SH, a t-group) C neutralises
  the cation and prints `/p+1` after removing a proton from that group (mcule #668 #1983 #3668 #4235 #4416 ...): these stay refused.
  mcule_20000 18689 (+21), 0 mismatches; inchi.sdf-ext 431 (+1), 0 mismatches; full pubchem 61,209 unchanged, 0 mismatches; `cargo test` green.
  Next: the `/p+1` neutralisation by an acidic donor or a t-group member (about 40 mcule records: which H leaves, how the group is reported afterwards: `(H,9,12)` vanishes in #4235, `(H,12,14)` stays in #4416), then S+/P+ cations.
- 2026-12-05 (61, onium cations with a carboxylic-type acid, iteration 34, loop): the existing zwitterion rule (quaternary ammonium + one acid O-H: the proton moves, `/p+1`) now takes any N+ onium without H whose neighbours are C or N
  (aromatic iminium/azolium cations too, `quat_any`); the taut stage accepts such an onium with >= 3 heavy neighbours next to the created anion. The iminium neutralisation (alternating path to a donor) runs first and the acid rule is skipped
  when it applied (ext #1160: enol OH conjugated with the cation: C removes that H, not an acid's). Input zwitterions with an iminium/aromatic cation stay refused (mcule #6819: C moves the iminium's OH proton onto the sulfonate), and
  Si/B/P neighbours keep the old refusal (ext #2061 silanol: C keeps `/q+1`).
  mcule_20000 18691 (+2), 0 mismatches (thiazolium-propanoic acid #668 and similar); inchi.sdf-ext 431; full pubchem 61,209; `cargo test` green.
  Still refused (charges, 1,309 mcule records): cations with amide/carbamate N-H or t-group donors (C removes an H from the group: #4235 `(H,9,12)` vanishes, #4416 `(H,12,14)` stays), pyridinium + hydrazine NH-NH (#3668: one NH reachable, the other in a group),
  S+ (7), P+ (3), nitrone/N-oxide zwitterions N+ O- (8).
  Next: decide which H leaves a cation's t-group (needs the BNS charge-moving logic: `ichi_bns.c` `RemoveRadEndpoints`/`bMoveProton`?), or move to another refusal class (OddBond 118, Metal 108, Stereo 654: biggest).
- 2026-12-05 (62, N-oxide centrepoints, iteration 35, loop): a pentavalent N (N-oxide drawn `N(=O)` in a ring, nitro `N(=O)=O`, or a cation with valence 4) is no centrepoint of the 1,3 pass any more (it was `NeedsBns(5)`): C works on the charge-separated form N+ O- where
  the N does not take part (mcule #11069 `O=N1=C(N)N=CC=C1N`: only the amidine `4 5` is registered; #11866, #13980). The acid rule for onium cations is skipped when the iminium search found a donor on an alternating path but did not apply
  (`imin_reach`): mcule #12428 (aminopyridazinium + COOH: C removes the amino H, keeps `(H,19,20)`).
  mcule_20000 18695 (+4), 0 mismatches; inchi.sdf-ext 434 (+3), 0 mismatches; full pubchem 61,209 unchanged, 0 mismatches; `cargo test` green.
  Tautomer refusals left on mcule: NeedsBns(3) 67 (charges), (7) 34 (d=4 N-O 18, d=3 N-O 6, ...), (12) 8 S-H hypervalent sulfur, (11) 5 S(IV)=N, (9) 1.
  Next: NeedsBns(12) (S(=O)(=O)... with H on S?) and (11), 8+5 records, then the d=4 N-O remainder.
- 2026-12-05 (63, sulfur with an H as centrepoint, iteration 36, loop): a sulfur centrepoint that carries an implicit H (`HS(=O)(=O)NR`, `num_h > 0`) is no longer refused (`NeedsBns(12)`): C registers the N, both O as one group (`2 16 17` in mcule #11305) and the H on S stays fixed (`/h...17H`);
  for such an S the rule "N-substituted sulfonamide N is no endpoint" is off (1,3 pass, endpoint scan and the pair stage's `skipped_s`). S with an odd bond-valence sum but `num_h == 0` stays refused (tried: letting them through gives 9 mcule and 3 ext mismatches).
  mcule_20000 18700 (+5), 0 mismatches; inchi.sdf-ext 434; full pubchem 61,209 unchanged, 0 mismatches; `cargo test` green.
  Left: mcule #18602 and #19843 look like the same pattern (C `(H,12,13)`, `(H2,16,17,18)`) but with `num_h == 0` in Rust's atom although C has the S-H: the atom's H count for an odd-valence S is not what `mol2atom` gives C there (check `dump_atoms` for #19843) — next.
  Next: compare `num_h` of those S atoms with the C oracle (`c-oracle/dump_atoms`), then NeedsBns(11) S(IV)=N (5 records), then d=4 N-O (18).
- 2026-12-05 (64, S-H centrepoint in the 1,3 pass, iteration 37, loop): the Rust atom data of #18602/#19843 agree with the C oracle (`c-oracle/dump_atoms`: S has h=1, cbv=5): the missing piece was the "S(IV) is no centrepoint" skip of the 1,3 pass (bond sum - valence < 2), which is
  not applied to a sulfur carrying an H (`HS(=O)(OH)NR`, `HS(=O)(=O)NR`): C registers `2 3 4` there (mcule #19843: `(H2,16,17,18)` with the S-H fixed). mcule_20000 18702 (+2), 0 mismatches; inchi.sdf-ext 434; full pubchem 61,209 unchanged, 0 mismatches; `cargo test` green.
  Next: NeedsBns(11) S(IV)=N (5 records: #1693, #3457, #5724, #9069, #17713), then d=4 N-O (18).
- 2026-12-05 (65, S(IV)=N centrepoints, iteration 38, loop): an S(IV) with an =N neighbour (ring sulfilimide, e.g. mcule #5724 benzo-isothiazole `S1(C)N(H)..N=S1`) is a centrepoint of the 1,3 pass in C (trace `10 17`); the "S(IV) is no centrepoint" skip and the three "substituted sulfonamide N is no endpoint" skips (1,3 pass, endpoint loop, pair stage `skipped_s`) are off for it. The `s4n` refusal (NeedsBns(11)) is gone (the variable stays false).
  mcule_20000 18704 (+2), 0 mismatches; inchi.sdf-ext 434; full pubchem 61,209 unchanged, 0 mismatches; `cargo test` green.
  Left: #1693, #3457, #9069, #17713 (S(=N)... with acyl/aryl N substituents: check they now give a result or another refusal).
  Next: remaining code-11 records, then d=4 N-O (18).
- 2026-12-05 (66, survey, iteration 39, loop; no code change): code-11 leftovers: #1693 now gives a (matching) result; #3457, #9069, #17713 are refused by the Stereo stage, not the tautomer one. The d=4 N-O refusals (18 mcule) are hydroxy-pyrazoles/thiadiazole-ols (#2760 `N1N=C(C)C(R)=C1O`, C: `(H2,8,9,12)`; #2235) where the C trace (`build_c_trace.sh`) prints no `RegisterEndPoints` line for the final group at all: they come from the BNS-based path (`ichi_bns.c`), not the 1,3/ring templates, so they need that stage ported rather than another rule.
  Next: either port the BNS-based group search for these, or switch to the Stereo refusals (654 on mcule, the largest class).
- 2026-12-05 (67, stereo refusals survey, iteration 40; no code change): Stereo is the largest mcule refusal class (654); by source line: undefined-centre/uncertain 54, ep-skip+bond 51, C=N/N=N lone-pair 49, equivalent-neighbour 49, delocalised cations 39, allene/cumulene 33, ring-size 31.
  Tried the `undef_uncertain` cage rule (bridgehead `?`): skipping it when a neighbour with a unique symmetry class carries a wedge gives mcule +9 (+8 after refining), but 4 full-pubchem mismatches remain (#57540, #58012, #58026, #61015: bicyclo[2.2.2]/[3.3.1] cages with a C bridgehead opposite, C prints `?`; the mcule gains are quinuclidines (N opposite) and spiro-piperidines where C prints nothing). Reverted; discriminator (opposite bridgehead non-stereogenic, i.e. N) not yet implemented.
  Next: cage rule with the "opposite bridgehead is N" test, then the C=N lone-pair class (49).
- 2026-12-05 (68, cage rule with N-bridgehead test, iteration 41; no code change): skipping the `undef_uncertain` cage rule when the ring system has a bridgehead N (>= 3 ring bonds) and a neighbour with a unique symmetry class carries a wedge: mcule +4 (18708), ext unchanged, 0 mismatches there, but the same 4 pubchem mismatches (#57540, #58012, #58026, #61015) remain: those cages (diazaadamantane-like, bicyclo[2.2.2] with an OH bridgehead) also contain N, so "any bridgehead N" is no discriminator. Reverted. A real fix needs C's rule for when an equivalence-class-symmetric bridgehead keeps a parity (`ichister.c`, pseudo-asymmetric `?` logic), not a shape heuristic.
  Next: C=N / N=N lone-pair class (49 mcule records), reading `ichister.c` for the N lone-pair parity rules.
- 2026-12-05 (69, symmetric iminium C=N+R2, iteration 42, loop): the largest group of the "C=N / N=N lone-pair" stereo refusals (24 of 49 mcule records: `LP 6,2 : 7+,2`) is an iminium/amidinium/uronium C=N+R2 where the two N substituents are equivalent (NMe2+): C prints no bond stereo for it, so the bond is skipped (`sym_iminium`) instead of refused. Unsymmetric N+ stays refused.
  mcule_20000 18724 (+20), 0 mismatches; inchi.sdf-ext 436 (+2); full pubchem 61,210 (+1, slice 50000: 9563), 0 mismatches; `cargo test` green.
  Remaining LP refusals: S=N (16,2:7,1 x15), N+,C with unsymmetric R (5), C=N with 3 subs (6,2:7,1 x3), others.
  Next: S(IV)=N bond stereo (`LP 16,2:7,1`, 15 records).
- 2026-12-05 (70, S(IV)=N bond stereo, iteration 43, loop): a neutral S=N double bond (sulfilimine, `S(=NR)` outside small rings; ring bonds < 8 were skipped already) carries no stereo bond in C: it is skipped instead of refused (`LP 16,2:7,1`: mcule #3210, #2487, #6108 ...), but only for molecules without any t-group or proton layer. With t-groups the skip exposed tautomer differences at acyclic S(=N) (ext #921-#953: C groups `N-S(=N)-O` / S(=N)(N)(N) triamides, but not S(=NAc)(NHAc)(vinyl); Rust over/under-merges), so those stay refused by Stereo. The S(IV)=N centrepoint rule of entry 65 is therefore only validated for ring sulfilimides.
  mcule_20000 18736 (+12), 0 mismatches; inchi.sdf-ext 436; full pubchem 61,210 unchanged, 0 mismatches; `cargo test` green.
  Next: acyclic S(=N) centrepoints (ext #921-#953) to unlock the rest of that class; then N+ with unsymmetric R, C=N with 3 subs.
- 2026-12-05 (71, acyclic S(=N) centrepoints, iteration 44; no code change): traced ext #921-#953 with `build_c_trace.sh`. C's 1,3 pass registers across an acyclic S(=N) only when a donor (N-H/O-H) sits on the S itself and none of its N neighbours is acylated (#932 `N,O` `2 5`; #936 `2 4`; #921 S(=NAc)(NHAc)R registers only the amides; #922 S(=NMe)(Me)(N=C(OH)Me): only `5 7`, the N=C(OH) is no donor when the S is visited, since C visits the centrepoints in atom order and does not re-run the S afterwards). A `s4n_ok` predicate with the acyl and donor tests fixes #921/#922/#932, but S(N)(N)(N) triamides (#936-#939, #953) still over-merge: Rust's 3 rounds of the 1,3 pass revisit the S after the neighbouring C=N(OH) group exists (C does not). No gain on mcule (18736) or pubchem, so reverted.
  Next: make the 1,3 pass visit each centrepoint once in atom order the way C does (the `'outer: for round in 0..3` loop re-runs all), checking all corpora; that is the common cause of the remaining acyclic S(=N) and probably some S+/P+ cases.
- 2026-12-05 (72, acyclic S(=N) centrepoints, iteration 45, loop): the C source (`ichitaut.c` 4388-4540) iterates over endpoints in atom order, like Rust's pass, so the over-merge of S(N)(N)(N) triamides was not a visiting-order matter but `FindAccessibleEndPoints`: an N that already belongs to a group without carrying an H (`N=C(OH)`) is not reached through the S. Rules now in `taut.rs` (`s4n_ok`): an S(IV) with an =N neighbour is a centrepoint when a donor (N-H/O-H) sits on the S and at most one of its N neighbours is acylated (ext #921: two acylated N: only the amides register; #937: one is fine); endpoints with `group != 0 && num_h == 0` are skipped for such an S. The `S=N` stereo skip no longer needs "no t-groups".
  mcule_20000 18737 (+1), 0 mismatches; inchi.sdf-ext 444 (+8), 0 mismatches; full pubchem 61,210 unchanged, 0 mismatches; `cargo test` green.
  Next: S+/P+ cations (10), nitrone/N-oxide zwitterions (8), N+ with unsymmetric R in C=N+ (5).
- 2026-12-05 (73, enolate/vinylogous O- anions, iteration 46, loop): Charge refusals (326 on mcule, now the second class) by source line: 191 are a lone/paired charged atom the neutraliser does not accept (O- 53, N- 25, Na+/K+ 28 (metal-like cations without bonds), S- 16, C+ 8, B- 8, I+, S+ ...). An O- on an sp2 carbon (C=C: enolate, phenolate-like in kekule form, vinylogous acid) is protonated by C and printed as `/p-1` after the tautomer analysis (mcule #121, #698, #1268, #1408), whereas an alkoxide on a saturated carbon or CF3O- keeps `/q-1` (#59, #1645). The neutraliser's accepted anion set (acid O-/S- on a C=O/C=S, halides) now includes O-(single bond) on a C with a C=C double bond.
  mcule_20000 18776 (+39), 0 mismatches; inchi.sdf-ext 452 (+8); full pubchem 61,249 (+39: 9876 / 9839 / 9916 / 9921 / 9901 / 9572 / 2224), 0 mismatches; `cargo test` green.
  Next: remaining anions: N- (25), S- (16), O- on C=N / aromatic-N carbons, Na+/K+ salts (28, C prints them as `.Na` components or `/q`?), B- (8).
- 2026-12-05 (74, thiolate anions, iteration 47, loop): a lone S- on a carbon (thiolate, thioenolate, dithio-anions `C(=C[S-])`, CF3S-) is always protonated by C and printed `/p-1` (`/p-2` for two): mcule #115, #1794, #1946, #28, #278. Added S-(single bond) on C to the neutraliser's accepted anion set (O- on a C=C went in with entry 73).
  Left in the Charge class (mcule 1,211 refused in all): N- (25: C protonates amide-like/thioamide anions `/p-1`, #45 #1681, but keeps `/q-1` for sulfonamide N- #2952 and imidazolides #1633/#139: depends on whether a mobile-H group forms), O- on alkoxides with N/O neighbours (#2485, #7537 `(H3-,...)` negative t-group), `Na+`/`K+` salts (23: C prints `InChI=1BB/...;/q;+1/p-1`, the metal-disconnected "1BB" form: a format question, not a normalisation one), B- (8), C+ trityl-like cations (8: C keeps `/q+1`, check why refused).
  mcule_20000 18789 (+13), 0 mismatches; inchi.sdf-ext 454 (+2); full pubchem 61,256 (+7: 9917 / 9905 / 2226 in slices 3, 5, 7), 0 mismatches; `cargo test` green.
  Next: C+ trityl cations (8, line 293 `lone_cation` set), B- (8).
- 2026-12-05 (75, lone carbocations, iteration 48, loop): a lone C+ without H (trityl, thienyl/diaryl carbenium: mcule #7143, #9645, #10059) keeps its charge in C (`/q+1`, no proton layer): added to the `lone_cation` set (S+/O+ and B-/C- were already there).
  mcule_20000 18795 (+6), 0 mismatches; inchi.sdf-ext 454; full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Next: B- with a second charge (8, `nch=2`: borate/ammonium pairs), then the paired N-/O- cases.
- 2026-12-05 (76, borohydride-type B-, iteration 49, loop): a lone B- carrying H (`[BH3-]`, `[BH-](Im)3`: mcule #2, #95) keeps `/q-1` like the H-free B- (the lone-cation test required `num_h == 0`; boron is exempt now). B- with a second charge (#424 `/q-1/p+1`, #610 with a C+ ring) is still refused.
  mcule_20000 18798 (+3), 0 mismatches; inchi.sdf-ext 454; full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Next: paired charges (B-/N+ #424: C neutralises the ammonium to `/p+1`), then N- (25) with the mobile-H-group question.
- 2026-12-05 (77, amide N- anions, iteration 50; no code change): tried protonating an N- whose neighbour carbon has C=O/C=S (acylated anion, `/p-1`): mcule +9 but 5 mismatches (#251, #1681, #7144, #7345, #14835) and 1 in ext (#833), all in the mobile-H groups: C's group contains one more endpoint than Rust's (`(H,9,10,11,12)` vs `(H,9,10,12)`, `(H2,20,23,24,25)` vs `(H,20,24)`, `(H4,...)` vs four separate groups): the anion's charge takes part in the t-group search (C adds the proton after / through the negative endpoint, the "(H-,...)" mechanism), so adding the H up front gives a different group structure than the O- acid case, where it happens to agree. Reverted.
  Next: the charged-endpoint handling of C's tautomer stage (a negative endpoint joins the group: `t_group.num[1]`), without which N- anions cannot be matched; otherwise move to OddBond (118) or Metal (107).
- 2026-12-05 (78, azides, iteration 51, loop): OddBond refusals (118 on mcule) by cause: 67 pentavalent central N of an azide drawn `R-N=N#N` (valence-abnormal N, hv=5, v=2), 19+3 O+ (oxonium/pyrylium forms), 15 hypervalent iodine, 6 chlorine/halogen hypervalent. C reads the azide as R-N=N+=N-: the connection table and H count are those of the plain chain, so the abnormal-valence check now accepts a central N with neighbours N,N and bond orders {2,3} and no H (`azide_mid`).
  mcule_20000 18863 (+65), 0 mismatches; inchi.sdf-ext 454; full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Next: O+ with hv=3 (22: pyrylium/oxonium, probably `/q+1` lone cation path), hypervalent iodine (15).
- 2026-12-05 (79, oxonium O+, iteration 52, loop): O+ with three bond valences (trialkyl oxonium `[O+](C)(C)C`, pyrylium in Kekule form, O-alkyl imidates `C=[O+]R`) tripped the valence-abnormal check (max 2 for O); it is 3 for O+. The lone S+/O+ path then gives `/q+1` as in C (#827, #1120, #158).
  mcule_20000 18875 (+12), 0 mismatches; inchi.sdf-ext 454; full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Still refused: O+ with another charge or an N neighbour that C neutralises with `/p+1` (#461 `C(=[O+]Ar)(NMe2)2`), `[O+]#N` (#238), hypervalent I (15), Cl (6).
  Next: hypervalent iodine (I(III)/I(V) with 3-5 valences: iodosyl/iodoxy/Koser/ PIDA types).
- 2026-12-05 (80, hypervalent iodine, iteration 53, loop): iodine with 3, 5 or 7 bonds (iodanes `Ar-I(OH)OMs`, iodosyl, periodic acids `I(=O)(O)(O)(O)(O)O` with `(H5,...)` groups; mcule #9, #49, #110, #201, #1113, #2058) is accepted: C treats I with the normal valence rules (1/3/5/7), the OddBond refusal for halogens with more than one neighbour is now limited to F, Cl, Br.
  mcule_20000 18892 (+17), 0 mismatches; inchi.sdf-ext 455 (+1); full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Next: chlorine/bromine hypervalent (6: `OB el=17 v=2/4`), then N with v=5 (3), `[O+]#N`; then Metal (107).
- 2026-12-05 (81, hypervalent Cl/Br, iteration 54, loop): chlorine and bromine with more than one neighbour (perchlorate `OCl(=O)(=O)=O`, chloranes, `C(ClC1)` ring Cl with extra H) get the same treatment as iodine (max valence 7, no OddBond for v > 1); only fluorine keeps the monovalent rule. mcule #744, #859, #3944, #7692 ...
  mcule_20000 18898 (+6), 0 mismatches; inchi.sdf-ext 455; full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Still OddBond (about 25): N with hv 5-6 (`N(=O)(=O)=O` #25, N-oxide `N(=O)(=C)`), O+ with N neighbours (#461), `[O+]#N` (#238).
  Next: Metal (107 on mcule): see which elements and what C prints.
- 2026-12-05 (82, covalent main-group metals, iteration 55, loop): Metal refusals (107 on mcule: Sn 50, Fe 18, Zn 4, Hg 4, Ru 3, Ba 3, ...). This `inchi-1` build (2026.1) has Molecular Inorganics enabled (`ip->bMolecularInorganics`): an input with any "MI element" gets the version prefix `InChI=1BB/` (Beta + Molecular Inorganics, `ichiprt1.c:3140-3180`) instead of `1S`. For organotins and other covalently bonded main-group metals the layers are those of an ordinary atom (the metal stays in the main layer), so Al, Ga, In, Sn, Sb, Tl, Pb, Bi are accepted as plain atoms and the prefix becomes `1BB` when one is present (mcule #143 `C[Sn](C)(C)Py`, #672, #961 with /p-2 ...). Transition/alkali/alkaline-earth metals stay refused (C disconnects them / reconnection rules: the Na+ salts print `;/q;+1/p-1`).
  mcule_20000 18952 (+54), 0 mismatches; inchi.sdf-ext 471 (+16); full pubchem 61,256 unchanged, 0 mismatches (no such metals); `cargo test` green.
  Note: any later comparison with a standard `1S` reference must account for this prefix (the harness compares against this build, so it matches).
  Next: Fe (18), Zn/Hg (8): check whether they are also covalently connected (ferrocene `[Fe]` with Cp rings is disconnected in C?), then alkali/alkaline-earth salts (`;` components with `/q`).
- 2026-12-05 (83, covalent Mg/Ca/Fe/Zn/Sr/Ba/Hg, iteration 56, loop): the remaining Metal refusals are also drawn covalently (ferrocenes `C1...[Fe]C1...`, `[Zn](C)C`, `[Hg]Ar2`, `[Ba](C#N)C#N`, Grignard-type `[Mg]`): C keeps them as ordinary connected atoms with the `1BB` prefix. Accepted when the metal has at least one bond, no charge, and the molecule has no charged atom, for Mg Ca Fe Zn Sr Ba Hg. Not accepted: alkali metals (C disconnects them: `C(=O)(C([K])C#N)...` prints `...;/q-1;+1`, mcule #1102, #4333, #17714: the bond to K is treated as ionic), Li (ext #739), and heavier transition metals (Rh/Ag: ext #976, #1293 mismatch: connection order of the metal differs, multi-component Ag halides).
  mcule_20000 18984 (+32), 0 mismatches; inchi.sdf-ext 478 (+7); full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Next: alkali metals as disconnected components (`;` + `/q-1;+1`), then transition-metal canonical order (ext #1293).
- 2026-12-05 (84, free alkali cations, iteration 57, loop): a Li/Na/K/Rb/Cs ion without bonds and with charge +1 is a separate component for C: `InChI=1BB/C3H6O3.Na/c4-2-1-3(5)6;/h4H,1-2H2,(H,5,6);/q;+1/p-1` for sodium 3-hydroxypropanoate. The neutraliser already produced the `/p-1` of the anion and the multi-component `/q` layer logic gave `;+1`, so it was enough to (a) accept these ions instead of the Metal refusal, (b) leave them out of the charged-atom lists that drive the neutralisation (`charged`, `charged_all`) and out of the charge refusal, (c) use the `1BB` prefix.
  mcule_20000 19019 (+35), 0 mismatches; inchi.sdf-ext 483 (+5); full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Alkali metals drawn with a covalent bond (`C([K])(C#N)...`, mcule #1102, #4333, #17714) are still refused: C splits the bond (`...;/q-1;+1`).
  Next: split a covalently drawn alkali metal into anion + cation (charge -1 on the neighbour, +1 on the metal), then Li (ext #739), then multi-valent ions (Ca2+, Mg2+, Zn2+, Ba2+ free: `/q;+2`).
- 2026-12-05 (85, covalently drawn alkali metals, iteration 58, loop): C cuts the bond of K/Rb/Cs always and of Li/Na when the neighbour is not carbon (NaCl `ClH.Na/h1H;/q;+1/p-1`, Li-O): the neighbour becomes an anion (-1, bond removed) and the metal a free +1 ion, then the normal path runs (`inchi_with` re-enters on the split structure). Na/Li bonded to carbon stay covalent atoms of the `1BB` structure (mcule #52 `[Na]C(C#N)3` prints `C4N3Na/c5-1-4(8,2-6)3-7`) and are accepted like Mg/Zn. A lone carbanion with hydrogens keeps its charge (`/q-1`: the lone-ion test allowed only `num_h == 0`), and the free alkali ions are no longer counted as charged atoms in the lone-cation test.
  mcule_20000 19029 (+10), 0 mismatches; inchi.sdf-ext 485 (+2); full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Next: multi-valent free ions (Ca2+, Mg2+, Zn2+, Ba2+: `/q;+2`), Fe in other components (ext #1623 passes now), then the transition metals (Rh/Ag: connection order).
- 2026-12-05 (86, organometallic transition metals, iteration 59, loop): any uncharged metal whose neighbours are all carbon (Pd/Ru/Pt/Ir/Zr/Ce/Mn/Cu/Au-C: cyclopentadienyls, allyls, aryls) is a plain connected atom of the `1BB` structure, like Fe/Zn/Hg before. Metals bonded to P/Cl/N/O stay refused: in the wider trial ext #1293 (Rh with 4 P and a metal hydride, C keeps the H as atom 78 of the connection table) and #976 (Ag-Cl/F mixtures, ionic split) mismatched.
  mcule_20000 19045 (+16), 0 mismatches; inchi.sdf-ext 487 (+2); full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Metal refusals left on mcule: 0 of the organometallic kind (see `UNSUPPORTED Metal` count). Remaining classes on mcule: Stereo ~600, Charge ~220, Tautomer ~123, OddBond 6.
  Next: Charge (223): N- (25), paired charges, then the largest Stereo groups (cage `?`, undefined centres).
- 2026-12-05 (87, charge survey + onium halide salts, iteration 60; no code change): Charge refusals (223 on mcule) by source: 88 anions the neutraliser does not take (N- 22, O- 13 + 5, I+/Br+ hypervalent cations 10, ...), 86 `n_onium != charged.len()` = an onium cation together with another charged species (mostly free counter-ions: `[Cl-]`, `[I-]`, `ClO4-`), 29 mixed charges, 13 zwitterion with an iminium cation.
  The halide-salt group is the biggest unexplored one: C prints a quaternary/iminium cation with a free halide as `...;1H` (halide as HX, NO `/q` and NO `/p`: mcule #3118 `[Cl-].O=C(NCCC[N+](C)(C)C)C=C` -> `/c1-5-9(12)10-7-6-8-11(2,3)4;/h5H,1,6-8H2,2-4H3;1H`; #14710 pyridinium iodide the same, ammonium chloride likewise), whereas a perchlorate counter-ion gives `/q+1;/p-1` with the H on the oxoanion group (#1168). Experiment (halide -> num_h 1/charge 0, q layer suppressed when the net charge is 0 and all charges are halides or N+/P+): 84 mcule mismatches, e.g. a spurious `/p+1`, so the cation side (what C does with the N+ charge when the net charge cancels) is not understood. Reverted.
  Next: read how C cancels the cation charge against a free halide (`ichiprt`/`ichimake`: total charge 0 handling for components, `bTautFlags`, `/q` suppression), or use the C oracle on `[NH4+].[Cl-]` / `C[N+](C)(C)C.[Cl-]` to see the exact normalisation before changing Rust.
- 2026-12-05 (87b, onium + free halide, iteration 61, loop): C oracle on tiny molecules (`t_*.sdf` built by hand in the scratchpad): `[NH4+].[Cl-]` -> `ClH.H3N/h1H;1H3` (neutral, no layers); `C[N+](C)(C)C.[Cl-]` -> `C4H12N.ClH/c1-5(2,3)4;/h1-4H3;1H/q+1;/p-1`; with ClO4- the H goes on the oxoanion group (`;(H,2,3,4,5)/q+1;/p-1`); a donor-free quaternary cation + halide thus prints the halide as HX with `/q+1;/p-1`, as in the existing /p arithmetic. #3118's missing `/q`/`/p` is because C moves the proton of a plain acyclic amide N-H onto the halide (zwitterion, `h` has no amide H, no layers): that case stays refused.
  Implemented: a free halide (F/Cl/Br/I, no bonds) next to onium cations only (`n_onium + halides == charged`) takes an H and `p_total -= 1`, unless the molecule has an amide-type N-H whose other substituents are saturated carbons (the #3118 pattern). Other donors do not matter (checked: all other mcule halide salts in the group match).
  mcule_20000 19048 (+3), 0 mismatches; inchi.sdf-ext 487; full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Next: the amide-N-H proton transfer to a free halide (#3118: zwitterion, no layers), ClO4-/oxoanion counter-ions with onium cations (`/q+1;/p-1`, group `(H,2,3,4,5)`), then the 22 N- anions.
- 2026-12-05 (88, enolate zwitterions, iteration 62, loop): of the 86 "onium + another charged species" refusals, 45 are an O- (single bond, v=1) in the same molecule: intramolecular zwitterions whose net charge is 0 (diazonium/ammonium enolates `O(CC)C(=C(C(C)=O)[N+]#N)[O-]`, betaine uracils `N(C)C(=O)...C([N+](C)(C)C)=C1[O-]`, pyridinium enolates): C prints them as neutral molecules without `/q` or `/p`. The existing zwitterion path (onium + acid anion) now also takes an O- on a carbon with a C=C/C=N double bond (enolate), but only where the cation has no double bonds (the iminium/aromatic cation refusal stays).
  mcule_20000 19050 (+2), 0 mismatches; inchi.sdf-ext 487; full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Most of the 45 have an aromatic/iminium N+ (#2433, #10718, #13463, #17533: pyridinium or amidinium enolates): C neutralises those through a bond shift (the charges disappear and the double bonds move) and the tautomer groups then change (`(H2,11,12,14,15,16)`); that needs the iminium-neutralisation path of entry 55 to also consume an enolate.
  Next: extend the iminium neutralisation DFS to end at an O- (enolate) instead of a donor N/O-H, so the zwitterions with aromatic/iminium cations become neutral structures.
- 2026-12-05 (89, iminium/aromatic cation + enolate, iteration 63, loop): the iminium neutralisation search (entry 55) can end at an O- (single bond to a carbon, no H) as well as at an N/O/S-H donor: for a zwitterion with one iminium/aromatic N+ and one enolate O- the alternating path shifts the double bonds and both charges disappear (no proton moves, no `/p`, no `/q`; neutral structure). Only used when the molecule has no other N/O/S-H donor (mcule #733: pyrazole NH + mesoionic oxadiazolone: C instead removes the NH proton, `/q-1/p+1`). The old refusal for zwitterions with an iminium cation is now evaluated after the search.
  mcule_20000 19050 (unchanged), 0 mismatches; inchi.sdf-ext 490 (+3); full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  The mcule zwitterions of the group (#2433, #10718, #13463, #17533) still refuse: they have further donors/acceptors or several equal paths (`found.len() > 1`), where C merges tautomer groups.
  Next: N- anions (22) or the remaining 86-group members with two different alternating paths; or turn to Stereo (601) with the lone-pair / equivalent-neighbour classes.
- 2026-12-05 (90, stereo bond on a mobile-H endpoint, iteration 64, loop): the "ring-equiv" refusal (a C=N/C=C bond with two equivalent ring substituents on one end and a mobile-H group in the molecule: 89 mcule records, the largest Stereo source) was too cautious when the bond itself ends on a t-group endpoint: C prints no `/b` for it (exocyclic amidine/hydrazone/guanidine C=N: `N(=O)(=O)/N=C1/NCN(CN/1)...` -> `(H2,13,14,15)`, no `/b`; mcule #789, #4138, #7387, #10037, #14175). The bond is skipped when one of its atoms is an endpoint of a group; the refusal stays otherwise.
  mcule_20000 19072 (+22), 0 mismatches; inchi.sdf-ext 490; full pubchem 61,256 unchanged, 0 mismatches; `cargo test` green.
  Next: `sym-ep+bonds` (67): symmetric endpoints with bond stereo elsewhere; `ep-skip+bond` (42).
- 2026-12-05 (91, symmetric endpoints with several bond stereos, iteration 65, loop): the `sym-ep+bonds` refusal (67 mcule records: symmetric mobile-H endpoints and two or more `/b` entries; C's tie-break between the equivalent numberings is not reproduced) only matters when two bond-stereo entries have the same (or swapped) end classes but different parities, i.e. when the two symmetric halves differ and the numbering decides which half gets which `/b`. With equal parities (the symmetric halves have the same configuration: bis-hydrazones, bis-imines) the result does not depend on the tie-break, so it is no longer refused (mcule #1544, #5962, #8147, #9899, #12269, #14436).
  mcule_20000 19125 (+53), 0 mismatches; inchi.sdf-ext 490; full pubchem 61,271 (+15: 9922 / 9584 / 2228 in slices 4, 6, 7), 0 mismatches; `cargo test` green.
  Next: `ep-skip+bond` (42), the unexplained 1142/1111 (54/52: undefined centres, equivalent neighbours), then the delocalised cations (33).
- 2026-12-05 (92, several symmetric double bonds, iteration 66, loop): of the 59 `sym_ends` refusals 48 had only "more than one symmetric double bond" as reason (bis-hydrazones, guanidines `C(N)(N)=N`, bis-oximes: no `/b` at all in C, e.g. mcule #318, #8527, #12990). The refusal now only applies when one of the symmetric bonds has equivalent substituents joined by a ring (quinone diimines and similar `N=C1C=CC(C=C1)=N`, where C does print `/b...-,...-`: #745, #4117, #6950, #9743 mismatched when everything was allowed).
  mcule_20000 19155 (+30), 0 mismatches; inchi.sdf-ext 492 (+2); full pubchem 61,271 unchanged, 0 mismatches; `cargo test` green.
  Next: 1153 (undefined centres + bond stereo, 58), `ep-skip+bond` (46), the equivalent-neighbour syms check (49), then the delocalised cations (33).
- 2026-12-05 (93, bond-stereo-only molecules with cage bridgeheads, iteration 67, loop): the `undef_uncertain` cases (cage bridgeheads, pseudo-asymmetric centres, wedge ends) only decide whether C prints `?` for undefined tetrahedral centres; without any defined tetrahedral stereo C lists no `?` at all (the rule that was already in `bond_only` for plain undefined centres). So with only bond stereo present the uncertainty is irrelevant: 1-substituted adamantanes/bicyclo cages with an E/Z bond elsewhere (mcule #4041, #5457, #8260, #10908, #14517, #19156) print just `/b`.
  mcule_20000 19178 (+23), 0 mismatches; inchi.sdf-ext 492; full pubchem 61,292 (+21: 9882 / 9840 / 9924 / 9923 / 9907 / 9586 / 2230), 0 mismatches; `cargo test` green.
  Next: the remaining `UNDEF` refusals with tetrahedral stereo (unc=true, ns>=1: 18) need the real rule for when a cage/pseudo-asymmetric bridgehead is `?` (`ichister.c`); then `ep-skip+bond` (46), equivalent neighbours (49).
- 2026-12-05 (94, endpoint bonds next to other bond stereo, iteration 68, loop): the `ep-skip+bond` refusal (a double bond with a mobile-H endpoint loses its stereo, and another double bond of the molecule keeps `/b`: "our groups may be incomplete", mcule #10645) is gone: with all the group rules of the last iterations the combination agrees with C everywhere (hydrazones/oximes with an amide or amidine tautomer next to an E/Z C=C or C=N: mcule #431, #5169, #7238, #12181, #14905, #17206).
  mcule_20000 19224 (+46), 0 mismatches; inchi.sdf-ext 492; full pubchem 61,292 unchanged, 0 mismatches; `cargo test` green.
  Next: 779 (equivalent neighbours of a stereocentre, 49), 1058 (43), 1155 (34: undefined centres with defined ones), delocalised cations 972 (33), allenes 930 (31).
- 2026-12-05 (95, ring-equivalent substituents with t-groups, iteration 69, loop): the `ring-equiv` refusal (equivalent ring neighbours on one end of a double bond, mobile-H group in the molecule) is now limited to rings that have a substituted carbon opposite the bond atom (a carbon with >= 3 neighbours equidistant, inside the ring, from both equivalent neighbours: 4-substituted cyclohexylidenes, where C finds the two sides diastereotopic and keeps `/b`: pubchem #5169, #51209, #51210). Unsubstituted/N-substituted symmetric rings (cyclohexylidene hydrazones/thiosemicarbazones `NN=C1CCCCC1`, 4-N-methylpiperidin-4-ylidene #17782) have no stereo bond in C.
  mcule_20000 19246 (+22), 0 mismatches; inchi.sdf-ext 492; full pubchem 61,295 (+3: slice 50000 9589), 0 mismatches; `cargo test` green.
  Without the test (everything allowed) mcule gives +46 but 3 pubchem mismatches; the remaining 24 mcule records of the class involve substituted rings where C also drops the bond (likely when the t-group endpoint is the ring N/exocyclic atom): needs the actual diastereotopic-tie rule.
  Next: 778 (equivalent neighbours of a stereocentre, 49), 1057 (43), 1149 (34), delocalised cations (33), allenes (31).
- 2026-12-05 (96, delocalised cations experiment, iteration 70, loop, reverted): tried skipping the bond stereo of a C=C/C=N that lies on an alternating path from an N+ (env-gated `DCAT`). Everything allowed: mcule +13 but 17 mismatches; restricted to N+ without adjacent O-: 4 mismatches (#9331, #13403, #15084, #16316: chain C=C beyond the iminium, C keeps `/b`); restricted additionally to ring bonds: 0 mismatches but also 0 gain. So C's rule is neither "in the network" nor "ring"; the gaining cases (ring/aromatic-like N+ with the C=C inside the ring system) are not separated from the chain ones by anything tried. No code change committed.
  Next: 778 (equivalent neighbours of a stereocentre, 49), 1142 (35), 1173 (34), allenes (31); delocalised cations need the C-side rule (look at `ichister.c` for how charged N+ alternating bonds are tested).
- 2026-12-05 (97, sym_ends refusal with defined tetrahedral stereo, iteration 71, loop, no change): dropped the `!stereo.is_empty()` clause of the sym_ends refusal (env-gated): mcule 19246 / ext 492 unchanged, i.e. those records are refused by a later check or the clause isn't the discriminator (samples #6687 guanidine + stereocentre, #7759 cyclohexylidene oxime carbamate, #9804, #14272). No code change.
  Next: find which later check refuses the 1142 group (ST_DEBUG line numbers shift; use the label strings), then 778, 1173, allenes.
- 2026-12-05 (98, survey of the 778 refusal, iteration 72, loop, no code change): the 49 records are meso/pseudo-asymmetric ring centres (`[C@H]1(N)C[C@@H](N)...` cyclohexanes, 1,3-cyclobutanes #14523, 3,3-disubstituted cyclopentanes #7593, bicyclic #11719). C prints `/t` with relative signs for them (e.g. #14523 `/t5-,7+`, #1137 `/t2-,3+,4+,5-,6-`), i.e. the equivalent neighbours are ordered through the other centres' parities (ichister.c stereo-ordering of symmetric neighbours), which needs an implementation of that tie-breaking, not a one-line relaxation. Not started.
  Next: implement the equivalent-neighbour ordering for ring centres (large), or take the smaller 1173 (34) / allene (31) groups first.
- 2026-12-05 (99, uncertain undefined centres with defined stereo, iteration 73, loop, reverted): allowing `undef_uncertain` without ordinary undefined centres (env `UU`): mcule +19 but 2 mismatches (#9788, #15177), ext 3 (#203, #1411, #2032): in all of them C prints a `?` (`/t10-,...,14?`) for a centre we treated as certain (pinane-type bridged bicycles, wedge-end centres, `[C@H]1(F)O...` fully substituted rings), so the uncertain class mixes `?` and no-`?` cases; separating them needs the ichister.c rule for when an undefined centre is stereogenic by constitution. No code change.
  Next: that rule (shared with 778 and the cage logic), or allenes (31).
- 2026-12-05 (100, ring double bonds in rings of size >= 8, iteration 74, loop, reverted): allowing the stereo of ring double bonds with ring >= 8 (env `BIGR`) gives mcule +21 but 6 mismatches (#1823, #4617, #7772, #11136, #13416, #18893) and ext 4: the mismatching records are porphyrin/macrocyclic or fused aromatic systems where C lists extra `/b` entries on alternate Kekulé bonds (e.g. #7772 `/b12-11-,15-13-,16-11+,16-14+,21-12-,21-17-`) or none; the double-bond placement of a non-Kekulé-unique ring system matters. No code change.
  Next: either the ichister.c rules (778 / uncertain `?` / delocalised cations) or restricting BIGR to rings without aromatic-like alternation.
- 2026-12-06 (101, large-ring double bonds, iteration 75, loop): ring double bonds in rings of size >= 8 keep their stereo (were refused) when the molecule has no mobile-H groups, no S/P with >= 3 neighbours (the cyclic S(IV)=N tetramer in ext #1809 prints all four C=N), and neither bond atom lies in a fused/polycyclic position (porphyrins, fused aromatics print extra `/b` on alternate Kekulé bonds: see entry 100).
  mcule_20000 19252 (+6), 0 mismatches; inchi.sdf-ext 494 (+2); full pubchem 61,299 (+4, slice 50000 9590), 0 mismatches; `cargo test` green.
  Next: ichister.c rules (778 / uncertain `?` / delocalised cations) or allenes (31).
- 2026-12-06 (102, sulfoximines with donors, iteration 76, loop): the S(=O)=N (sulfoximine / sulfonimidamide) stereo skip no longer needs "no N/O/S-H donor anywhere": it is skipped unless an N or O neighbour of the S is itself a mobile-H endpoint (then C's group across S changes the picture: #10081, #2014 still refuse). Plain `N=S(R)(R)=O` next to unrelated NH/OH groups (#5171, #7134, #15648, #16699) print no `/b`.
  mcule_20000 19276 (+24), 0 mismatches; inchi.sdf-ext 494; full pubchem 61,299 unchanged, 0 mismatches; `cargo test` green.
  Next: ichister.c rules (778 / uncertain `?` / delocalised cations); remaining cumulene refusals (ketenimines/P ylide `C=P`, #16960).
