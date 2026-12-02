# Rust rewrite status (branch `rewrite`)

Oracle: C `inchi-1` (build-test/bin/inchi-1, Release). Differential scripts in `scripts/`.

| Phase | Component | State | Evidence |
|---|---|---|---|
| 0 | Workspace, rustup toolchain (cargo 1.100.1) | done | `cargo test` green |
| 1 | `inchi-key` (SHA-256, base-26, InChIKey) | done | `scripts/diff_key.py`: 0 mismatches / 4629 keys (ci/inchi 2188, ci/mcule 2000, CCDC 441) |
| 2a | `inchi-mol` V2000 molfile/SDF reader + `inchi-data` element table | done | `scripts/diff_mol.sh` vs C oracle (`c-oracle/dump_mol.c`): byte-identical on 31,266 clean records (6 SDF corpora); `scripts/fuzz_mol.py`: 0 mismatches in 7,500 mutated inputs (error codes, `M  CHG/RAD/ISO`, aliases, CR/NUL/long lines) |
| 2b | V3000 reader | not started | `test_io.sdf` (3 V3000 records) not yet matched |
| 3 | normalization, BNS, tautomers, stereo, canonicalization, layers | not started | |
| 4 | extended features | not started | |
| 5 | C-ABI / API | not started | |

Not yet covered in Phase 1: the xtra1/xtra2 hash-extension hex outputs and the `/p` protonation flag are ported but only the key itself is differentially tested.


Oracle build: `scripts/build_c_oracle.sh build-test <out>` links `c-oracle/dump_mol.c` against the objects of an existing inchi-1 CMake build. Not yet ported in 2a: polymer Sgroups (`treat_polymers`), atom-number range checks (done later in `mol2atom.c`).
