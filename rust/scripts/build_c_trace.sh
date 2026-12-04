#!/bin/sh
# Build an instrumented C inchi-1 that prints every RegisterEndPoints call (tautomer group registration) to stderr
# when TAUT_TRACE is set: "RE line=<L> n=<count>: <1-based input atom numbers>", L = line in ichitaut.c + 2.
# Usage: build_c_trace.sh <cmake build dir with an inchi-1 build (e.g. build-test)> <out-dir>
# Result: <out-dir>/inchi-1. NOTE: the relinked binary crashes (segfault) after the tautomer stage (cause not found:
# the original objects relinked with this gcc 13 crash too, the CMake-built gcc 15 binary does not); the trace lines are
# printed before the crash, so use it for the trace only and the original inchi-1 for the InChI.
set -e
B=$(cd "$1" && pwd); OUT=$2; mkdir -p "$OUT"
SRC=$(cd "$(dirname "$0")/../.." && pwd)/INCHI-1-SRC/INCHI_BASE/src
python3 - "$SRC/ichitaut.c" "$OUT/ichitaut_trace.c" <<'PY'
import sys
lines = open(sys.argv[1]).read().split('\n'); out = []
for n, l in enumerate(lines, 1):
    if n > 1000 and 'RegisterEndPoints(' in l:
        l = l.replace('RegisterEndPoints(', '(g_tr_line=__LINE__, RegisterEndPoints)(')
    if l.startswith('    T_GROUP  *t_group = t_group_info->t_group;') and n < 1100:
        l += ' if(getenv("TAUT_TRACE")){int q;fprintf(stderr,"RE line=%d n=%d:",g_tr_line,nNumEndPoints);for(q=0;q<nNumEndPoints;q++)fprintf(stderr," %d",(int)EndPoint[q].nAtomNumber+1);fprintf(stderr,"\\n");}'
    out.append(l)
for i, l in enumerate(out):
    if l.startswith('#include <stdlib.h>'):
        out[i] = l + '\n#include <stdio.h>\nint g_tr_line=0;'
        break
open(sys.argv[2], 'w').write('\n'.join(out))
PY
cd "$B"
cc -DADD_AMI_MODE -DCOMPILE_ANSI_ONLY -DTARGET_EXE_STANDALONE -I"$SRC" -I"$SRC/../../INCHI_EXE/inchi-1/src" -I. -O3 -DNDEBUG -g -O1 -c -fno-strict-aliasing -Wno-all "$OUT/ichitaut_trace.c" -o "$OUT/ichitaut_trace.o"
TAUTOBJ=CMakeFiles/inchi-1.dir$SRC/ichitaut.c.o
sed -e "s#$TAUTOBJ#$OUT/ichitaut_trace.o#" -e "s#-o bin/inchi-1#-o $OUT/inchi-1#" -e 's#-Wl,--dependency-file=CMakeFiles/inchi-1.dir/link.d##' CMakeFiles/inchi-1.dir/link.txt | sh
