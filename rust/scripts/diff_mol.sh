#!/bin/sh
# Compare the C oracle (c-oracle/dump_mol) with the Rust dump_mol on SDF files.
# Usage: diff_mol.sh <c_dump_mol> <rust_dump_mol> file.sdf [...]
C=$1; R=$2; shift 2
rc=0
for f in "$@"; do
  $C "$f" > /tmp/diff_mol_c.txt 2>&1
  $R "$f" > /tmp/diff_mol_r.txt 2>&1
  if cmp -s /tmp/diff_mol_c.txt /tmp/diff_mol_r.txt; then
    echo "OK   $f ($(grep -c '^REC' /tmp/diff_mol_c.txt) records)"
  else
    echo "DIFF $f"; diff /tmp/diff_mol_c.txt /tmp/diff_mol_r.txt | head -10; rc=1
  fi
done
exit $rc
