#!/usr/bin/env python3
"""Differential test for inchi-key: run C `inchi-1 -key` over an SDF(.gz), feed the
resulting InChI strings to the Rust `inchikey` tool and compare keys.
Usage: diff_key.py <c_inchi1> <rust_inchikey> <corpus.sdf[.gz]> [workdir]"""
import gzip, os, subprocess, sys, tempfile

c_exe, rs_exe, corpus = sys.argv[1:4]
work = sys.argv[4] if len(sys.argv) > 4 else tempfile.mkdtemp()
sdf = os.path.join(work, "in.sdf")
with (gzip.open(corpus, "rb") if corpus.endswith(".gz") else open(corpus, "rb")) as f, open(sdf, "wb") as o:
    o.write(f.read())
out = os.path.join(work, "c.out")
subprocess.run([c_exe, sdf, out, os.path.join(work, "c.log"), "-key", "-AuxNone", "-NoLabels"],
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
pairs, cur = [], None
for line in open(out, encoding="utf-8", errors="replace"):
    line = line.rstrip("\n")
    if line.startswith("InChI="):
        cur = line
    elif line.startswith("InChIKey=") and cur:
        pairs.append((cur, line[9:])); cur = None
inp = "".join(i + "\n" for i, _ in pairs)
res = subprocess.run([rs_exe], input=inp, capture_output=True, text=True).stdout.splitlines()
bad = 0
for (i, k), r in zip(pairs, res):
    rk = r.split("\t")[-1]
    if rk != k:
        bad += 1
        if bad <= 10:
            print("MISMATCH", i, k, rk)
print(f"{corpus}: {len(pairs)} keys compared, {bad} mismatches, rust lines={len(res)}")
sys.exit(1 if bad or len(res) != len(pairs) else 0)
