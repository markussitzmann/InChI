#!/usr/bin/env python3
"""Parse an InChI /c string into the linear CT (canonical number r followed by its lower neighbours)."""
import re, sys
def parse(c):
    toks = re.findall(r'\d+|[-(),]', c)
    edges = set(); stack = []; prev = None; i = 0
    while i < len(toks):
        t = toks[i]
        if t.isdigit():
            a = int(t)
            if prev is not None: edges.add((min(prev, a), max(prev, a)))
            prev = a
        elif t == '(': stack.append(prev)
        elif t == ')': prev = stack.pop()
        elif t == ',': prev = stack[-1]
        i += 1
    return edges
def ct(edges):
    n = max(max(e) for e in edges)
    out = []
    for r in range(1, n + 1):
        out.append(r); out += sorted(a for a, b in edges if b == r) + sorted(b for a, b in edges if a == r and False)
    return out
if __name__ == '__main__':
    for s in sys.argv[1:]:
        c = [x for x in s.split('/') if x.startswith('c')][0][1:]
        print(ct(parse(c)))
