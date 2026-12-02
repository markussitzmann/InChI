/* Oracle for the Rust atom-array conversion: runs ReadMolfileToInpAtoms (mol2atom.c) on every
 * record of an SDF/MOL and dumps the resulting inp_ATOM array. */
#include <stdio.h>
#include <string.h>
#include "mode.h"
#include "ichi_io.h"
#include "mol_fmt.h"
#include "ichierr.h"
#include "inpdef.h"

extern int ReadMolfileToInpAtoms(INCHI_IOSTREAM*, int, inp_ATOM**, MOL_COORD**, void**, void**, int, int, int,
                                 int*, int*, const char*, char*, unsigned long*, long*, INCHI_MODE*, int*, char*, int);

int main(int argc, char** argv)
{
    FILE* f;
    INCHI_IOSTREAM ios;
    int n = 0, maxat = 32766, noh = 0;
    if (argc < 2) { fprintf(stderr, "usage: dump_atoms file.sdf [max_atoms [do_not_add_h]]\n"); return 2; }
    if (argc > 2) maxat = atoi(argv[2]);
    if (argc > 3) noh = atoi(argv[3]);
    f = fopen(argv[1], "rb");
    if (!f) { perror("open"); return 2; }
    inchi_ios_init(&ios, INCHI_IOS_TYPE_FILE, f);
    for (;;)
    {
        char strerr[1024] = "";
        int err = 0, i, j, ndim = 0, nbonds = 0, ret;
        inp_ATOM* at = NULL;
        void *poly = NULL, *v3k = NULL;
        INCHI_MODE flags = 0;
        ret = ReadMolfileToInpAtoms(&ios, noh, &at, NULL, &poly, &v3k, 0, 0, maxat, &ndim, &nbonds,
                                    NULL, NULL, NULL, NULL, &flags, &err, strerr, 1);
        n++;
        printf("REC %d ret=%d err=%d dim=%d nb=%d\n", n, ret, err, ndim, nbonds);
        if (ret > 0 && at)
        {
            for (i = 0; i < ret; i++)
            {
                inp_ATOM* a = &at[i];
                printf("IA %d [%s] el=%d nb=", i + 1, a->elname, (int)a->el_number);
                for (j = 0; j < a->valence; j++) printf("%s%d", j ? "," : "", (int)a->neighbor[j]);
                printf(" bt=");
                for (j = 0; j < a->valence; j++) printf("%s%d", j ? "," : "", (int)a->bond_type[j]);
                printf(" bs=");
                for (j = 0; j < a->valence; j++) printf("%s%d", j ? "," : "", (int)a->bond_stereo[j]);
                printf(" val=%d cbv=%d h=%d iso=%d,%d,%d atw=%d chg=%d rad=%d xyz=%.5f,%.5f,%.5f\n",
                       (int)a->valence, (int)a->chem_bonds_valence, (int)a->num_H,
                       (int)a->num_iso_H[0], (int)a->num_iso_H[1], (int)a->num_iso_H[2],
                       (int)a->iso_atw_diff, (int)a->charge, (int)a->radical, a->x, a->y, a->z);
            }
        }
        if (err == 11 || feof(f)) break;
    }
    return 0;
}
