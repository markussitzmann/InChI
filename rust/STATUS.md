# Rust rewrite status (branch `rewrite`)

Oracle: C `inchi-1` (build-test/bin/inchi-1, Release). Differential scripts in `scripts/`.

| Phase | Component | State | Evidence |
|---|---|---|---|
| 0 | Workspace, rustup toolchain (cargo 1.100.1) | done | `cargo test` green |
| 1 | `inchi-key` (SHA-256, base-26, InChIKey) | done | `scripts/diff_key.py`: 0 mismatches / 4629 keys (ci/inchi 2188, ci/mcule 2000, CCDC 441) |
| 2a | `inchi-mol` V2000 molfile/SDF reader + `inchi-data` element table | done | `scripts/diff_mol.sh` vs C oracle (`c-oracle/dump_mol.c`): byte-identical on 31,266 clean records (6 SDF corpora); `scripts/fuzz_mol.py`: 0 mismatches in 7,500 mutated inputs (error codes, `M  CHG/RAD/ISO`, aliases, CR/NUL/long lines) |
| 2b | V3000 reader (atoms, bonds, haptic ENDPTS, star atoms, collections STEABS/STEREL/STERAC, SGROUP/OBJ3D/LINKNODE skipping, `-` continuations) | done | byte-identical to C on `test_io.sdf` and 700 generated V3000 records (`scripts/gen_v3000.py`); 3,000 V3000 fuzz cases, 0 mismatches |
| 2c | `inchi-mol::atoms`: molfile -> internal atom array (`mol2atom.c`: element/alias resolution, bond list with MAXVAL/duplicate/aromatic handling, haptic bonds, implicit-H and valence rules from `util.c`) | done | `c-oracle/dump_atoms.c` vs `dump_atoms`: byte-identical on all 31k V2000 records, `test_io.sdf`, 700 V3000 records (except 3 haptic records whose endpoints index a dropped star atom: C writes `at[-2]`, undefined behaviour; Rust skips them); 7,500 fuzz cases, 0 mismatches |
| 3a | `inchi-core`: formula, canonical numbering (refinement + level-ordered CT search with automorphism pruning + orbit-refined recanonicalisation + H-layer pass), `/c` and `/h` strings, multiple components (C component order, `n*` multipliers, `;`), charged/radical atoms and aromatic bond type (no `/q` `/p` layers yet) | in progress | `scripts/diff_inchi.py` vs C `inchi-1` on inchi.sdf: 417 identical in strict mode, 480 with `IGNORE_STEREO=1` (wedges ignored; matches only where C has no stereo layers); 6 differing in scope (salt proton transfer / H migration: need normalization); mcule (first 1500): all in-scope identical. Out of scope: mobile-H groups (~25% of records), stereo, `/q` `/p`, isotopes, metals, coordinative bonds; 27 highly symmetric structures exceed the search limit |
| 3 | normalization, BNS, tautomers, stereo, canonicalization, layers | not started | |
| 4 | extended features | not started | |
| 5 | C-ABI / API | not started | |

Not yet covered in Phase 1: the xtra1/xtra2 hash-extension hex outputs and the `/p` protonation flag are ported but only the key itself is differentially tested.


Oracle build: `scripts/build_c_oracle.sh build-test <out>` links `c-oracle/dump_mol.c` against the objects of an existing inchi-1 CMake build. Not yet ported in phase 2: polymer Sgroups (`treat_polymers != 0`), the `treat_NPZz`/MolecularInorganics star-atom paths of V3000, atom-number range checks (done later in `mol2atom.c`). The C oracle covers `ReadMolfile` only; the conversion to the internal atom array (`mol2atom.c`) is the next sub-step.
