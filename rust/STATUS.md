# Rust rewrite status (branch `rewrite`)

Oracle: C `inchi-1` (build-test/bin/inchi-1, Release). Differential scripts in `scripts/`.

| Phase | Component | State | Evidence |
|---|---|---|---|
| 0 | Workspace, rustup toolchain (cargo 1.100.1) | done | `cargo test` green |
| 1 | `inchi-key` (SHA-256, base-26, InChIKey) | done | `scripts/diff_key.py`: 0 mismatches / 4629 keys (ci/inchi 2188, ci/mcule 2000, CCDC 441) |
| 2a | `inchi-mol` V2000 molfile/SDF reader + `inchi-data` element table | done | `scripts/diff_mol.sh` vs C oracle (`c-oracle/dump_mol.c`): byte-identical on 31,266 clean records (6 SDF corpora); `scripts/fuzz_mol.py`: 0 mismatches in 7,500 mutated inputs (error codes, `M  CHG/RAD/ISO`, aliases, CR/NUL/long lines) |
| 2b | V3000 reader (atoms, bonds, haptic ENDPTS, star atoms, collections STEABS/STEREL/STERAC, SGROUP/OBJ3D/LINKNODE skipping, `-` continuations) | done | byte-identical to C on `test_io.sdf` and 700 generated V3000 records (`scripts/gen_v3000.py`); 3,000 V3000 fuzz cases, 0 mismatches |
| 2c | `inchi-mol::atoms`: molfile -> internal atom array (`mol2atom.c`: element/alias resolution, bond list with MAXVAL/duplicate/aromatic handling, haptic bonds, implicit-H and valence rules from `util.c`) | done | `c-oracle/dump_atoms.c` vs `dump_atoms`: byte-identical on all 31k V2000 records, `test_io.sdf`, 700 V3000 records (except 3 haptic records whose endpoints index a dropped star atom: C writes `at[-2]`, undefined behaviour; Rust skips them); 7,500 fuzz cases, 0 mismatches |
| 3a | `inchi-core`: formula, canonical numbering, `/c`, `/h`, multiple components, mobile-H groups (1,3 shifts; `FindAccessibleEndPoints` ported with an own alternating-path test, directly bonded endpoint pairs (azoles) and pairs separated by one sp2 carbon (1,5 in 6-rings) and 4-pyridinol/pyridone ring pairs are merged, other ring-borne pairs up to 4 bonds apart that the 1,3 rule leaves unmerged are refused (acyclic 1,4/1,5 paths such as enaminones are not tautomeric in C)), `/q` for saturated onium centres, nitro groups and N-oxides (neutral result), sulfonamides (N-substituted sulfonamide N is no mobile-H site), `/p` for a single acid-type anion (O-/S- on a C=O/S=O centre, halide) or N+-H cation (proton transfer), tetrahedral stereo `/t /m /s1` (incl. `?` for unresolved centres with four distinct substituents and cis/trans ring pairs) (also in tautomeric structures, using bare-graph orbits), C=C and C=N `/b` (also in tautomeric structures; terminal =O/=S ends and possible meso compounds handled by skip/refusal) | in progress | `scripts/diff_inchi.py` vs C `inchi-1` (PubChem slices of Compound_029500001: 76-97% identical, 0 differing;  inchi.sdf 243 identical, 0 differing; mcule (first 1500) 764; mcule_20000 records 5000-7000 989, records 9000-11000 1052; all 0 differing. Phosphorus centres use the same rules as sulfur (substituted N skipped; the alternating-path guard refuses what remains unclear). Refused (reported `UNSUPPORTED`, never guessed): other charges, tautomers needing the full BNS/special ring handlers, metals, isotopes, C=N/N=N/cumulene stereo, 3D coordinates, multi-component stereo, ambiguous wedge patterns |
| 3 | normalization, BNS, tautomers, stereo, canonicalization, layers | not started | |
| 4 | extended features | not started | |
| 5 | C-ABI / API | not started | |

Not yet covered in Phase 1: the xtra1/xtra2 hash-extension hex outputs and the `/p` protonation flag are ported but only the key itself is differentially tested.


Oracle build: `scripts/build_c_oracle.sh build-test <out>` links `c-oracle/dump_mol.c` against the objects of an existing inchi-1 CMake build. Not yet ported in phase 2: polymer Sgroups (`treat_polymers != 0`), the `treat_NPZz`/MolecularInorganics star-atom paths of V3000, atom-number range checks (done later in `mol2atom.c`). The C oracle covers `ReadMolfile` only; the conversion to the internal atom array (`mol2atom.c`) is the next sub-step.
