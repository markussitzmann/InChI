# Rust rewrite status (branch `rewrite`)

Oracle: C `inchi-1` (build-test/bin/inchi-1, Release). Differential scripts in `scripts/`.

| Phase | Component | State | Evidence |
|---|---|---|---|
| 0 | Workspace, rustup toolchain (cargo 1.100.1) | done | `cargo test` green |
| 1 | `inchi-key` (SHA-256, base-26, InChIKey) | done | `scripts/diff_key.py`: 0 mismatches / 4629 keys (ci/inchi 2188, ci/mcule 2000, CCDC 441) |
| 2 | molfile/SDF parsing, atom array | not started | |
| 3 | normalization, BNS, tautomers, stereo, canonicalization, layers | not started | |
| 4 | extended features | not started | |
| 5 | C-ABI / API | not started | |

Not yet covered in Phase 1: the xtra1/xtra2 hash-extension hex outputs and the `/p` protonation flag are ported but only the key itself is differentially tested.
