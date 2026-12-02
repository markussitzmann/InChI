#!/usr/bin/env python3
"""Mutation-based differential fuzzing of the molfile reader: C oracle vs Rust dump_mol.
Usage: fuzz_mol.py <c_dump_mol> <rust_dump_mol> <seed_corpus.sdf> [iterations] [seed]"""
import os, random, subprocess, sys, tempfile

c_exe, r_exe, corpus = sys.argv[1:4]
iters = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
rnd = random.Random(seed)
import re
raw = open(corpus, "rb").read()
recs = [m.group(0) for m in re.finditer(rb"(?s).*?\$\$\$\$\r?\n", raw) if len(m.group(0)) < 200000]
JUNK = [b"", b"M  CHG  1   1   2", b"M  CHG  2   1  -1   2   1", b"M  CHG  9   1   1", b"M  RAD  1   1   2",
        b"M  RAD  1   1   9", b"M  ISO  1   1  13", b"M  ISO  2   1  13   2  18", b"M  ISO  1   1   2", b"M  ISO  1   9 999",
        b"A    1", b"Cl-", b"C++", b"N^", b"D", b"T", b"Fe.", b"CHCl3", b"V    1 text", b"G   1", b"S  SKP  2",
        b"M  STY  1   1 SRU", b"M  REG 1234", b"M  END", b"$$$$", b">  <NAME>", b"garbage", b"\t", b" " * 90, b"X" * 250]
def mutate(rec):
    lines = rec.split(b"\n")
    for _ in range(rnd.randint(1, 4)):
        k = rnd.randrange(8)
        i = rnd.randrange(len(lines))
        if k == 0 and len(lines) > 4: del lines[i]
        elif k == 1: lines.insert(i, rnd.choice(JUNK))
        elif k == 2:  # mutate a char
            l = bytearray(lines[i])
            if l: l[rnd.randrange(len(l))] = rnd.choice(b" 0123456789-+.abcXYZ\r\x00\x80")
            lines[i] = bytes(l)
        elif k == 3: lines[i] = lines[i][: rnd.randrange(len(lines[i]) + 1)]
        elif k == 4 and len(lines) > 3:  # damage counts line
            l = bytearray(lines[3]); 
            if l: l[rnd.randrange(min(len(l), 12))] = rnd.choice(b" 0123456789-")
            lines[3] = bytes(l)
        elif k == 5: lines[i] = lines[i] + b"\r"
        elif k == 6: lines = lines[: rnd.randrange(1, len(lines) + 1)]
        elif k == 7: lines[i] = lines[i] + b" " * rnd.randint(1, 150) + b"1"
    return b"\n".join(lines)
bad = 0
with tempfile.TemporaryDirectory() as d:
    f = os.path.join(d, "fz.sdf")
    for it in range(iters):
        parts = [rnd.choice(recs) for _ in range(rnd.randint(1, 3))]
        data = b"".join(mutate(p) if rnd.random() < 0.8 else p for p in parts)
        if rnd.random() < 0.15: data = data.rstrip(b"\n")
        open(f, "wb").write(data)
        c = subprocess.run([c_exe, f], capture_output=True, timeout=20).stdout
        r = subprocess.run([r_exe, f], capture_output=True, timeout=20).stdout
        if c != r:
            bad += 1
            if bad <= 5:
                keep = f"/tmp/fuzz_fail_{seed}_{it}.sdf"; open(keep, "wb").write(data)
                print("MISMATCH", keep)
                cl, rl = c.split(b"\n"), r.split(b"\n")
                for a, b in zip(cl, rl):
                    if a != b: print("  C   :", a[:150]); print("  Rust:", b[:150]); break
                else: print("  length differs", len(cl), len(rl))
print(f"{iters} fuzz cases, {bad} mismatches")
sys.exit(1 if bad else 0)
