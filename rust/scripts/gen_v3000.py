#!/usr/bin/env python3
"""Generate V3000 SDF seeds from a V2000 SDF, with randomly added V3000 features
(star atoms, CHG/RAD/MASS/CFG/VAL keys, haptic bonds, enhanced-stereo collections, SGROUP/OBJ3D/LINKNODE
blocks, '-' continuation lines). Usage: gen_v3000.py in.sdf out.sdf [count] [seed]"""
import random, re, sys
src, dst = sys.argv[1:3]
count = int(sys.argv[3]) if len(sys.argv) > 3 else 300
rnd = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 7)
raw = open(src, "rb").read().decode("latin-1")
recs = re.findall(r"(?s).*?\$\$\$\$\r?\n", raw)
out = []
def wrap(line):  # random '-' continuation
    body = line[len("M  V30 "):]
    if len(body) > 20 and rnd.random() < 0.3:
        k = rnd.randrange(8, len(body) - 4)
        return "M  V30 " + body[:k] + "-\nM  V30 " + body[k:]
    return line
for rec in recs:
    if len(out) >= count: break
    ls = rec.replace("\r", "").split("\n")
    try:
        na, nb = int(ls[3][0:3]), int(ls[3][3:6])
    except ValueError:
        continue
    if na < 2 or na > 120 or "V2000" not in ls[3]: continue
    atoms = ls[4:4 + na]; bonds = ls[4 + na:4 + na + nb]
    props = [l for l in ls[4 + na + nb:] if l.startswith("M  ")]
    chg = {}
    for l in props:
        if l.startswith("M  CHG"):
            f = l.split()[3:]
            for i in range(0, len(f) - 1, 2): chg[int(f[i])] = int(f[i + 1])
    L = [ls[0], ls[1], ls[2], "  0  0  0     0  0            999 V3000", "M  V30 BEGIN CTAB"]
    stars = set(rnd.sample(range(1, na + 1), 1)) if rnd.random() < 0.15 else set()
    idx = list(range(1, na + 1)); 
    if rnd.random() < 0.3: idx = [i * 3 + 5 for i in idx]  # non-consecutive indices
    L.append("M  V30 COUNTS %d %d 0 0 %d" % (na, nb, rnd.choice([0, 1])))
    L.append("M  V30 BEGIN ATOM")
    for i, a in enumerate(atoms, 1):
        sym = "*" if i in stars else a[31:34].strip()
        s = "M  V30 %d %s %s %s %s 0" % (idx[i - 1], sym, a[0:10].strip(), a[10:20].strip(), a[20:30].strip())
        if i in chg: s += " CHG=%d" % chg[i]
        if rnd.random() < 0.05: s += " MASS=%d" % rnd.choice([2, 13, 14, 18, 35, 99999])
        if rnd.random() < 0.03: s += " RAD=%d" % rnd.choice([1, 2, 3])
        if rnd.random() < 0.03: s += " CFG=%d" % rnd.choice([1, 2, 3])
        if rnd.random() < 0.03: s += " VAL=%d" % rnd.choice([-1, 3, 4])
        if rnd.random() < 0.03: s += " " + rnd.choice(["HCOUNT=1", "STBOX=0", "CLASS=XYZ", "RGROUPS=(1 2)", "SEQID=4"])
        L.append(wrap(s))
    L.append("M  V30 END ATOM")
    nb_out = nb
    hap = []
    if rnd.random() < 0.15 and na > 5:
        hap = rnd.sample(range(1, na + 1), 4)
        nb_out += 1
    if nb_out != 0 or rnd.random() < 0.5:
        L[5] = "M  V30 COUNTS %d %d 0 0 %d" % (na, nb_out, rnd.choice([0, 1]))
    if nb_out:
        L.append("M  V30 BEGIN BOND")
        for i, b in enumerate(bonds, 1):
            a1, a2, t, st = int(b[0:3]), int(b[3:6]), int(b[6:9]), int(b[9:12] or 0)
            s = "M  V30 %d %d %d %d" % (i, t, idx[a1 - 1], idx[a2 - 1])
            if st in (1, 4, 6): s += " CFG=%d" % {1: 1, 4: 2, 6: 3}[st]
            L.append(wrap(s))
        if hap:
            L.append("M  V30 %d 1 %d %d ENDPTS=(3 %d %d %d)%s" % (nb + 1, idx[hap[0] - 1], idx[hap[1] - 1], idx[hap[1] - 1], idx[hap[2] - 1], idx[hap[3] - 1], rnd.choice(["", " ATTACH=ALL"])))
        L.append("M  V30 END BOND")
    elif rnd.random() < 0.5:
        L += ["M  V30 BEGIN BOND", "M  V30 END BOND"]
    if rnd.random() < 0.3:
        L += ["M  V30 BEGIN SGROUP", "M  V30 DEFAULT CLASS=SUP", "M  V30 1 SUP 1 ATOMS=(2 1 2) LABEL=Ab", "M  V30 END SGROUP"]
    if rnd.random() < 0.1: L += ["M  V30 BEGIN OBJ3D", "M  V30 END OBJ3D"]
    if rnd.random() < 0.1: L += ["M  V30 LINKNODE 1 4 2 1 2 1 3"]
    if rnd.random() < 0.4:
        m = rnd.sample(range(1, na + 1), min(na, rnd.randint(1, 4)))
        L.append("M  V30 BEGIN COLLECTION")
        kind = rnd.choice(["STEABS", "STEREL1", "STERAC2", "HILITE"])
        L.append("M  V30 MDLV30/%s ATOMS=(%d %s)" % (kind, len(m), " ".join(str(idx[x - 1]) for x in m)))
        L.append("M  V30 END COLLECTION")
    L.append("M  V30 END CTAB")
    L += ["M  END", "$$$$"]
    out.append("\n".join(L) + "\n")
open(dst, "w", encoding="latin-1").write("".join(out))
print(len(out), "V3000 records written")
