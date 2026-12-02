#!/bin/sh
# Build rust/c-oracle/dump_mol against the object files of an existing inchi-1 CMake build.
# Usage: [ORACLE=dump_atoms] build_c_oracle.sh <build-dir (e.g. build-test)> <out-binary>
set -e
B=$(cd "$1" && pwd); OUT=$2
SRC=$(cd "$(dirname "$0")/../.." && pwd)/INCHI-1-SRC
OBJS=$(find "$B/CMakeFiles/inchi-1.dir" -name '*.o' ! -name 'inchi_main_cli.c.o')
cc -O1 -g -fno-strict-aliasing -w -DADD_AMI_MODE -DCOMPILE_ANSI_ONLY -DTARGET_EXE_STANDALONE \
   -I"$SRC/INCHI_BASE/src" -I"$SRC/INCHI_EXE/inchi-1/src" \
   "$(dirname "$0")/../c-oracle/${ORACLE:-dump_mol}.c" $OBJS -lm -o "$OUT"
