/* Column-ordered Gaussian elimination modulo a prime p < 2^31 (p < 2^16 with -DELT=uint16_t).
 *
 *   modrank matrix.bin pivots.bin
 *
 * matrix.bin: int64 nrows, ncols, p, then nrows*ncols entries of type ELT (row-major).
 * pivots.bin: ncols bytes, 1 if the column carries a pivot when the columns are processed in
 * the given order (so the number of pivots among the first k columns is the rank of the first
 * k columns).  Rows are updated in parallel with Grand Central Dispatch (macOS).
 */
#include <dispatch/dispatch.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef ELT
#define ELT uint32_t
#endif

static uint64_t powmod(uint64_t a, uint64_t e, uint64_t p) {
    uint64_t r = 1;
    a %= p;
    while (e) {
        if (e & 1) r = r * a % p;
        a = a * a % p;
        e >>= 1;
    }
    return r;
}

int main(int argc, char **argv) {
    if (argc < 3) return 1;
    FILE *f = fopen(argv[1], "rb");
    int64_t hdr[3];
    if (!f || fread(hdr, 8, 3, f) != 3) return 2;
    const int64_t nr = hdr[0], nc = hdr[1];
    const uint64_t p = (uint64_t)hdr[2];
    ELT *M = malloc((size_t)nr * nc * sizeof(ELT));
    if (!M || fread(M, sizeof(ELT), (size_t)nr * nc, f) != (size_t)nr * nc) return 3;
    fclose(f);
    ELT **row = malloc(nr * sizeof(*row));
    for (int64_t i = 0; i < nr; i++) row[i] = M + i * nc;
    unsigned char *piv = calloc(nc, 1);
    int32_t *nzj = malloc(nc * sizeof(int32_t));
    ELT *nzv = malloc(nc * sizeof(ELT));
    int64_t rank = 0;
    dispatch_queue_t q = dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0);
    for (int64_t c = 0; c < nc && rank < nr; c++) {
        int64_t r = -1;
        for (int64_t i = rank; i < nr; i++)
            if (row[i][c]) {
                r = i;
                break;
            }
        if (r < 0) continue;
        ELT *t = row[r];
        row[r] = row[rank];
        row[rank] = t;
        const ELT *pr = row[rank];
        const uint64_t inv = powmod(pr[c], p - 2, p);
        int64_t nnz = 0;
        for (int64_t j = c; j < nc; j++)
            if (pr[j]) {
                nzj[nnz] = (int32_t)j;
                nzv[nnz] = pr[j];
                nnz++;
            }
        const int64_t base = rank + 1, cc = c, n_nz = nnz;
        ELT **rw = row;
        const int32_t *zj = nzj;
        const ELT *zv = nzv;
        dispatch_apply((size_t)(nr - base), q, ^(size_t k) {
          ELT *ri = rw[base + (int64_t)k];
          if (!ri[cc]) return;
          const uint64_t fac = p - (uint64_t)ri[cc] * inv % p;
          for (int64_t s = 0; s < n_nz; s++) {
              const int32_t j = zj[s];
              ri[j] = (ELT)((ri[j] + fac * zv[s]) % p);
          }
        });
        piv[c] = 1;
        rank++;
    }
    f = fopen(argv[2], "wb");
    fwrite(piv, 1, nc, f);
    fclose(f);
    printf("rank %lld of %lld x %lld\n", (long long)rank, (long long)nr, (long long)nc);
    return 0;
}
