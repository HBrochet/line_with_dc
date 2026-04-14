#include <stdlib.h>
#include "mpc.h"
#include "cpoly.h"
#include "cpoly_karatsuba.h"
#include "global_vars.h"


const int KARATSUBA_THRESHOLD = 32;


int poly_min_int(int a, int b) {
    return (a < b) ? a : b;
}


int poly_max_int(int a, int b) {
    return (a > b) ? a : b;
}


void init_poly_vec_local(mpc_t *pol, int len) {
    for (int i = 0; i < len; i++) {
        mpc_init3(pol[i], wp2, wp2);
    }
}


void clear_poly_vec_local(mpc_t *pol, int len) {
    for (int i = 0; i < len; i++) {
        mpc_clear(pol[i]);
    }
}


void zero_poly_vec_local(mpc_t *pol, int len) {
    for (int i = 0; i < len; i++) {
        mpc_set_d(pol[i], 0, MPFR_RNDN);
    }
}


static void mul_poly_full_naive_raw(mpc_t *out_pol, mpc_t *pol1, int len1, mpc_t *pol2, int len2) {
    mpc_t tmp;
    mpc_init3(tmp, wp2, wp2);
    zero_poly_vec_local(out_pol, len1 + len2 - 1);
    for (int i = 0; i < len1; i++) {
        for (int j = 0; j < len2; j++) {
            mpc_mul(tmp, pol1[i], pol2[j], MPFR_RNDN);
            mpc_add(out_pol[i + j], out_pol[i + j], tmp, MPFR_RNDN);
        }
    }
    mpc_clear(tmp);
}


static void mul_poly_full_karatsuba_raw(mpc_t *out_pol, mpc_t *pol1, int len1, mpc_t *pol2, int len2) {
    const int out_len = len1 + len2 - 1;
    zero_poly_vec_local(out_pol, out_len);

    if (len1 <= 0 || len2 <= 0) {
        return;
    }

    if (poly_min_int(len1, len2) < KARATSUBA_THRESHOLD || len1 < 2 || len2 < 2) {
        mul_poly_full_naive_raw(out_pol, pol1, len1, pol2, len2);
        return;
    }

    const int split = poly_min_int(len1, len2) / 2;
    const int a0_len = poly_min_int(len1, split);
    const int b0_len = poly_min_int(len2, split);
    const int a1_len = len1 - a0_len;
    const int b1_len = len2 - b0_len;

    if (a0_len == 0 || b0_len == 0 || a1_len == 0 || b1_len == 0) {
        mul_poly_full_naive_raw(out_pol, pol1, len1, pol2, len2);
        return;
    }

    const int z0_len = a0_len + b0_len - 1;
    const int z2_len = a1_len + b1_len - 1;
    const int sa_len = poly_max_int(a0_len, a1_len);
    const int sb_len = poly_max_int(b0_len, b1_len);
    const int z1_len = sa_len + sb_len - 1;

    mpc_t *z0 = (mpc_t *) malloc(z0_len * sizeof(mpc_t));
    mpc_t *z1 = (mpc_t *) malloc(z1_len * sizeof(mpc_t));
    mpc_t *z2 = (mpc_t *) malloc(z2_len * sizeof(mpc_t));
    mpc_t *sa = (mpc_t *) malloc(sa_len * sizeof(mpc_t));
    mpc_t *sb = (mpc_t *) malloc(sb_len * sizeof(mpc_t));

    init_poly_vec_local(z0, z0_len);
    init_poly_vec_local(z1, z1_len);
    init_poly_vec_local(z2, z2_len);
    init_poly_vec_local(sa, sa_len);
    init_poly_vec_local(sb, sb_len);

    for (int i = 0; i < sa_len; i++) {
        if (i < a0_len && i < a1_len) {
            mpc_add(sa[i], pol1[i], pol1[a0_len + i], MPFR_RNDN);
        } else if (i < a0_len) {
            mpc_set(sa[i], pol1[i], MPFR_RNDN);
        } else {
            mpc_set(sa[i], pol1[a0_len + i], MPFR_RNDN);
        }
    }

    for (int i = 0; i < sb_len; i++) {
        if (i < b0_len && i < b1_len) {
            mpc_add(sb[i], pol2[i], pol2[b0_len + i], MPFR_RNDN);
        } else if (i < b0_len) {
            mpc_set(sb[i], pol2[i], MPFR_RNDN);
        } else {
            mpc_set(sb[i], pol2[b0_len + i], MPFR_RNDN);
        }
    }

    mul_poly_full_karatsuba_raw(z0, pol1, a0_len, pol2, b0_len);
    mul_poly_full_karatsuba_raw(z2, pol1 + a0_len, a1_len, pol2 + b0_len, b1_len);
    mul_poly_full_karatsuba_raw(z1, sa, sa_len, sb, sb_len);

    for (int i = 0; i < z0_len; i++) {
        mpc_add(out_pol[i], out_pol[i], z0[i], MPFR_RNDN);
        mpc_sub(z1[i], z1[i], z0[i], MPFR_RNDN);
    }

    for (int i = 0; i < z2_len; i++) {
        mpc_sub(z1[i], z1[i], z2[i], MPFR_RNDN);
    }

    for (int i = 0; i < z1_len; i++) {
        mpc_add(out_pol[split + i], out_pol[split + i], z1[i], MPFR_RNDN);
    }

    for (int i = 0; i < z2_len; i++) {
        mpc_add(out_pol[2 * split + i], out_pol[2 * split + i], z2[i], MPFR_RNDN);
    }

    clear_poly_vec_local(z0, z0_len);
    clear_poly_vec_local(z1, z1_len);
    clear_poly_vec_local(z2, z2_len);
    clear_poly_vec_local(sa, sa_len);
    clear_poly_vec_local(sb, sb_len);
    free(z0);
    free(z1);
    free(z2);
    free(sa);
    free(sb);
}


void mul_poly_full(mpc_t *out_pol, mpc_t *pol1, mpc_t *pol2, int deg1, int deg2) {
    if (deg1 < 0 || deg2 < 0) {
        return;
    }

    mul_poly_full_karatsuba_raw(out_pol, pol1, deg1 + 1, pol2, deg2 + 1);
}
