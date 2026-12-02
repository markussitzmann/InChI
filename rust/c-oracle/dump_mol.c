/* Oracle for the Rust molfile parser: parses an SDF/MOL with the C implementation
 * (ReadMolfile) and dumps the result in a line-based text format.
 * Build with ../scripts/build_c_oracle.sh (links against the built inchi-1 objects). */
#include <stdio.h>
#include <string.h>
#include "mode.h"
#include "ichi_io.h"
#include "mol_fmt.h"
#include "ichierr.h"

extern MOL_FMT_DATA* ReadMolfile(INCHI_IOSTREAM*, MOL_FMT_HEADER_BLOCK*, MOL_FMT_CTAB*, int, int, int,
                                 char*, int, unsigned long*, const char*, char*, int*, char*, int);
extern MOL_FMT_DATA* FreeMolfileData(MOL_FMT_DATA*);

int main(int argc, char** argv)
{
    FILE* f;
    INCHI_IOSTREAM ios;
    int n = 0;
    if (argc < 2) { fprintf(stderr, "usage: dump_mol file.sdf\n"); return 2; }
    f = fopen(argv[1], "rb");
    if (!f) { perror("open"); return 2; }
    inchi_ios_init(&ios, INCHI_IOS_TYPE_FILE, f);
    for (;;)
    {
        char strerr[1024] = "";
        int err = 0, i;
        MOL_FMT_DATA* m = ReadMolfile(&ios, NULL, NULL, 0, 0, 0, NULL, 0, NULL, NULL, NULL, &err, strerr, 1);
        n++;
        if (!m)
        {
            printf("REC %d ERR %d\n", n, err);
            if (err == 11 || feof(f)) break;
            continue;
        }
        printf("REC %d OK err=%d name=[%s]\n", n, err, m->hdr.molname);
        printf("COUNTS %d %d chiral=%d ver=[%s]\n", m->ctab.n_atoms, m->ctab.n_bonds, (int)m->ctab.chiral_flag, m->ctab.version_string);
        for (i = 0; i < m->ctab.n_atoms; i++)
        {
            MOL_FMT_ATOM* a = &m->ctab.atoms[i];
            printf("A %d %.5f %.5f %.5f %s %d %d %d %d %d\n", i + 1, a->fx, a->fy, a->fz, a->symbol,
                   (int)a->mass_difference, (int)a->charge, (int)a->radical, (int)a->stereo_parity, (int)a->valence);
        }
        for (i = 0; i < m->ctab.n_bonds; i++)
        {
            MOL_FMT_BOND* b = &m->ctab.bonds[i];
            printf("B %d %d %d %d %d\n", i + 1, (int)b->atnum1, (int)b->atnum2, (int)b->bond_type, (int)b->bond_stereo);
        }
        FreeMolfileData(m);
        if (feof(f)) break;
    }
    return 0;
}
