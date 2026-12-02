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
        if (m->ctab.v3000)
        {
            MOL_FMT_v3000* v = m->ctab.v3000;
            int k, j, nn;
            printf("V3000 star=%d nonstar=%d sgroups=%d n3d=%d haptic=%d steabs=%d sterel=%d sterac=%d coll=%d nonhaptic=%d\n",
                   v->n_star_atoms, v->n_non_star_atoms, v->n_sgroups, v->n_3d_constraints, v->n_haptic_bonds,
                   v->n_steabs, v->n_sterel, v->n_sterac, v->n_collections, v->n_non_haptic_bonds);
            nn = v->n_star_atoms + v->n_non_star_atoms;
            for (k = 0; k < nn && v->atom_index_orig; k++)
                printf("AI %d %d %d\n", k + 1, v->atom_index_orig[k], v->atom_index_fin[k]);
            for (k = 0; k < v->n_haptic_bonds; k++)
            {
                int* l = v->haptic_bonds->lists[k];
                printf("HB");
                for (j = 0; j < l[2] + 3; j++) printf(" %d", l[j]);
                printf("\n");
            }
            for (k = 0; k < v->n_steabs; k++) { int* l = v->steabs->lists[k]; printf("SA"); for (j = 0; j < l[1] + 2; j++) printf(" %d", l[j]); printf("\n"); }
            for (k = 0; k < v->n_sterel; k++) { int* l = v->sterel->lists[k]; printf("SR"); for (j = 0; j < l[1] + 2; j++) printf(" %d", l[j]); printf("\n"); }
            for (k = 0; k < v->n_sterac; k++) { int* l = v->sterac->lists[k]; printf("SC"); for (j = 0; j < l[1] + 2; j++) printf(" %d", l[j]); printf("\n"); }
        }
        FreeMolfileData(m);
        if (feof(f)) break;
    }
    return 0;
}
