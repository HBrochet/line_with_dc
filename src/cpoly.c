#include <stdio.h>
#include <stdlib.h>
// #include <string.h>
// #include <errno.h>
#include "mpc.h"
// #include "rel_err_mpc.h"
#include "cpoly.h"
#include "global_vars.h"


static const int KARATSUBA_THRESHOLD = 32;


static int poly_min_int(int a, int b) {
    return (a < b) ? a : b;
}


static int poly_max_int(int a, int b) {
    return (a > b) ? a : b;
}


static void init_poly_vec_local(mpc_t *pol, int len) {
    for (int i = 0; i < len; i++) {
        mpc_init3(pol[i], wp2, wp2);
    }
}


static void clear_poly_vec_local(mpc_t *pol, int len) {
    for (int i = 0; i < len; i++) {
        mpc_clear(pol[i]);
    }
}


static void zero_poly_vec_local(mpc_t *pol, int len) {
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


void print_poly(mpc_t *pol, int deg) {
    int i;
    for (i=0; i<=deg; i++) {
        printf("pow = %d:  ", i);
        mpc_out_str(stdout, 10, 0, pol[i], MPFR_RNDN);
        printf("\n");
    }
}


int ipow(int x, int power) {
    int p;
    if (x == 1)
        return 1;
    else if (x == -1) {
        if (power % 2 == 0)
            return 1;
        else if (power % 2 == 1)
            return -1;
    }
    else { 
        for (p = 0; p<power-1; p++)
            x *= x;
    }
    return x;
}


void copy_poly(mpc_t *out, mpc_t *in, int deg) {
    for (int k=0; k<=deg; k++){
        mpc_set(out[k], in[k], MPFR_RNDN);
    }
}


void init_poly(mpc_t *pol, int deg) {
    for (int k=0; k<=deg; k++){
        mpc_init3(pol[k], wp2, wp2);
    }
}


void set_null_poly(mpc_t *pol, int deg) {
    for (int k=0; k<=deg; k++){
        // mpc_init3(pol[k], wp2, wp2);
        mpc_set_d(pol[k], 0, MPFR_RNDN);
    }
}


void add_poly(mpc_t *out_pol, mpc_t *pol1, mpc_t *pol2, int deg1, int deg2) {
    int k=0;
    int k1, k2;
    int pol1_longest = 1;
    if (deg1 <= deg2) {
        k1 = deg1;
        k2 = deg2;
        pol1_longest = 0;
    } else {
        k1 = deg2;
        k2 = deg1;
    }
    for (k=0; k<=k1; k++) {
        // mpc_init3(out_pol[k], wp2, wp2);
        mpc_add(out_pol[k], pol1[k], pol2[k], MPFR_RNDN);
    }
    if (pol1_longest) {
        for (k=k1+1; k<=k2; k++) {
            // mpc_init3(out_pol[k], wp2, wp2);
            mpc_set(out_pol[k], pol1[k], MPFR_RNDN);
        }
    } else {
        for (k=k1+1; k<=k2; k++) {
            // mpc_init3(out_pol[k], wp2, wp2);
            mpc_set(out_pol[k], pol2[k], MPFR_RNDN);
        }
    }
}


void mul_poly(mpc_t *out_pol, mpc_t *pol1, mpc_t *pol2, int deg1, int deg2) {
    /*
    Perform multiplication of two polynomials:

        pol1 = \sum_{i=0}^{deg1} a_i * x^i
        pol2 = \sum_{j=0}^{deg2} b_j * x^j

        pol1*pol2 = \sum_{k=0}^{deg1+deg2} \sum_{i=\max{0, k-deg2}}^{k} a_i * b_{k-i}

        Note that deg1 has to be greater than deg2.
    */
    if (deg1 < 0 || deg2 < 0) {
        return;
    }

    if (poly_min_int(deg1 + 1, deg2 + 1) >= KARATSUBA_THRESHOLD) {
        const int full_deg = deg1 + deg2;
        mpc_t *full_pol = (mpc_t *) malloc((full_deg + 1) * sizeof(mpc_t));
        init_poly_vec_local(full_pol, full_deg + 1);
        mul_poly_full(full_pol, pol1, pol2, deg1, deg2);
        for (int k = 0; k <= deg1; k++) {
            mpc_set(out_pol[k], full_pol[k], MPFR_RNDN);
        }
        clear_poly_vec_local(full_pol, full_deg + 1);
        free(full_pol);
        return;
    }

    int i, k, i_min = 0;
    mpc_t tmp;
    mpc_init3(tmp, wp2, wp2);
    for (k = 0; k <= deg1; k++) {
        mpc_set_d(out_pol[k], 0, MPFR_RNDN);
        if (k > deg2) {
            i_min = k - deg2;
        }
        for (i = i_min; i <= k; i++) {
            mpc_mul(tmp, pol1[i], pol2[k - i], MPFR_RNDN);
            mpc_add(out_pol[k], out_pol[k], tmp, MPFR_RNDN);
        }
    }
    mpc_clear(tmp);
}


void mul_poly_full(mpc_t *out_pol, mpc_t *pol1, mpc_t *pol2, int deg1, int deg2) {
    if (deg1 < 0 || deg2 < 0) {
        return;
    }

    mul_poly_full_karatsuba_raw(out_pol, pol1, deg1 + 1, pol2, deg2 + 1);
}


void mul_poly_segment(
    mpc_t *out_pol,
    mpc_t *pol1,
    mpc_t *pol2,
    int deg1,
    int deg2,
    int out_lo,
    int out_hi
) {
    if (out_hi < out_lo) {
        return;
    }

    const int out_len = out_hi - out_lo + 1;
    zero_poly_vec_local(out_pol, out_len);

    if (deg1 < 0 || deg2 < 0) {
        return;
    }

    const int full_deg = deg1 + deg2;
    if (out_hi < 0 || out_lo > full_deg) {
        return;
    }

    if (poly_min_int(deg1 + 1, deg2 + 1) >= KARATSUBA_THRESHOLD &&
        out_len >= KARATSUBA_THRESHOLD) {
        mpc_t *full_pol = (mpc_t *) malloc((full_deg + 1) * sizeof(mpc_t));
        init_poly_vec_local(full_pol, full_deg + 1);
        mul_poly_full(full_pol, pol1, pol2, deg1, deg2);

        const int copy_lo = (out_lo < 0) ? 0 : out_lo;
        const int copy_hi = (out_hi > full_deg) ? full_deg : out_hi;
        for (int k = copy_lo; k <= copy_hi; k++) {
            mpc_set(out_pol[k - out_lo], full_pol[k], MPFR_RNDN);
        }

        clear_poly_vec_local(full_pol, full_deg + 1);
        free(full_pol);
        return;
    }

    mpc_t tmp;
    mpc_init3(tmp, wp2, wp2);

    const int start = (out_lo < 0) ? 0 : out_lo;
    const int stop = (out_hi > full_deg) ? full_deg : out_hi;
    for (int k = start; k <= stop; k++) {
        const int i_min = (k > deg2) ? (k - deg2) : 0;
        const int i_max = (k < deg1) ? k : deg1;
        for (int i = i_min; i <= i_max; i++) {
            mpc_mul(tmp, pol1[i], pol2[k - i], MPFR_RNDN);
            mpc_add(out_pol[k - out_lo], out_pol[k - out_lo], tmp, MPFR_RNDN);
        }
    }

    mpc_clear(tmp);
}


void mul_poly_mpq(mpq_t *out_pol, mpq_t *pol1, mpq_t *pol2, int deg1, int deg2) {
    /*
    Perform multiplication of two polynomials:

        pol1 = \sum_{i=0}^{deg1} a_i * x^i
        pol2 = \sum_{j=0}^{deg2} b_j * x^j

        pol1*pol2 = \sum_{k=0}^{deg1+deg2} \sum_{i=\max{0, k-deg2}}^{k} a_i * b_{k-i}

        Note that deg1 has to be greater than deg2.
    */

    // printf("pol1:\n");
    // for (int k=0; k<=deg1; k++) {
    //     mpq_out_str(stdout, 10, pol1[k]); printf("\n");
    // }

    int i, k, i_min=0;
    mpq_t tmp;
    mpq_init(tmp);
    for (k=0; k<=deg1; k++) {
        // mpc_init3(out_pol[k], wp2, wp2);
        mpq_set_ui(out_pol[k], 0, 1);
        if (k > deg2)
            i_min = k - deg2;
        for (i=i_min; i<=k; i++) {
            // printf("i = %d\n", i);
            // mpq_out_str(stdout, 10, pol1[i]); printf("\n");
            // mpq_out_str(stdout, 10, pol2[k-i]); printf("\n");
            mpq_mul(tmp, pol1[i], pol2[k-i]);
            // mpq_out_str(stdout, 10, tmp); printf("\n");
            // mpq_out_str(stdout, 10, out_pol[k]); printf("\n");
            mpq_add(out_pol[k], out_pol[k], tmp);
            // mpq_out_str(stdout, 10, out_pol[k]); printf("\n");
        }
    }
    mpq_clear(tmp);
}


void mul_poly_mpq_tot(mpq_t *out_pol, mpq_t *pol1, mpq_t *pol2, int deg1, int deg2) {    
    int i, k, i_min = 0, i_max = deg1;
    mpq_t tmp;
    mpq_init(tmp);
    for (k=0; k<=deg1; k++) {
        // mpc_init3(out_pol[k], wp2, wp2);
        mpq_set_ui(out_pol[k], 0, 1);
        if (k > deg2)
            i_min = k - deg2;
        for (i=i_min; i<=k; i++) {
            // printf("i = %d\n", i);
            // mpq_out_str(stdout, 10, pol1[i]); printf("\n");
            // mpq_out_str(stdout, 10, pol2[k-i]); printf("\n");
            mpq_mul(tmp, pol1[i], pol2[k-i]);
            // mpq_out_str(stdout, 10, tmp); printf("\n");
            // mpq_out_str(stdout, 10, out_pol[k]); printf("\n");
            mpq_add(out_pol[k], out_pol[k], tmp);
            // mpq_out_str(stdout, 10, out_pol[k]); printf("\n");
        }
    }
    for (k=deg1+1; k<=deg1+deg2; k++) {
        mpq_set_ui(out_pol[k], 0, 1);
        i_min = k - deg2;
        for (i=i_min; i<=deg1; i++) {
            mpq_mul(tmp, pol1[i], pol2[k-i]);
            mpq_add(out_pol[k], out_pol[k], tmp);
        }
    }
    mpq_clear(tmp);
}


void mul_poly_mpq_wrp(mpq_t *out_pol, mpq_t *pol1, mpq_t *pol2, int deg1, int deg2) {
    if (deg1 < deg2) {
        // printf("scambio argomenti\n");
        mul_poly_mpq(out_pol, pol2, pol1, deg2, deg1);
    } else {
        mul_poly_mpq(out_pol, pol1, pol2, deg1, deg2);
    }
}


void mul_poly_mpq_tot_wrp(mpq_t *out_pol, mpq_t *pol1, mpq_t *pol2, int deg1, int deg2) {
    if (deg1 < deg2) {
        // printf("scambio argomenti\n");
        mul_poly_mpq_tot(out_pol, pol2, pol1, deg2, deg1);
    } else {
        mul_poly_mpq_tot(out_pol, pol1, pol2, deg1, deg2);
    }
}


void div_poly(mpc_t *out_pol, mpc_t *pol1, mpc_t *pol2, int deg1, int deg2) {
    /*
    Perform division of two polynomials:

        pol1 = \sum_{i=0}^{deg1} a_i * x^i
        pol2 = \sum_{j=0}^{deg2} b_j * x^j

        Note that pol2[0] has to be non zero and deg1 has to be lower than out_deg.
    */
    mpc_t tmp;
    mpc_init3(tmp, wp2, wp2);
    int k;
    // if deg2 = 0, the division is trivial and exact
    if (deg2 == 0) {
        for (k=0; k<=deg1; k++) {
            mpc_div(tmp, pol1[k], pol2[0], MPFR_RNDN);
            mpc_set(out_pol[k], tmp, MPFR_RNDD);
        }
        mpc_clear(tmp);
        return;        
    }

    int i, i_min=0;
    // mpc_init3(out_pol[0], wp2, wp2);
    // printf("start division\n");
    mpc_div(out_pol[0], pol1[0], pol2[0], MPFR_RNDN);
    // printf("done k=0\n");
    for (k=1; k<=deg1; k++) {
        // printf("k = %d\n", k);
        // mpc_init3(out_pol[k], wp2, wp2);
        mpc_set(out_pol[k], pol1[k], MPFR_RNDN);
        if (k > deg2)
            i_min = k - deg2;
        for (i=i_min; i<k; i++) {
            mpc_mul(tmp, out_pol[i], pol2[k-i], MPFR_RNDN);
            mpc_sub(out_pol[k], out_pol[k], tmp, MPFR_RNDN);
        }
	    mpc_div(out_pol[k], out_pol[k], pol2[0], MPFR_RNDN);
    }
    mpc_clear(tmp);
}


int div_poly_mpq(mpq_t *out_pol, mpq_t *pol1, mpq_t *pol2, int deg1, int deg2) {
    /*
    Perform division of two polynomials:

        pol1 = \sum_{i=0}^{deg1} a_i * x^i
        pol2 = \sum_{j=0}^{deg2} b_j * x^j

        Note that pol2[0] has to be non zero and deg1 has to be lower than out_det.
    */
    mpq_t tmp;
    mpq_init(tmp);
    int k;
    // if deg2 = 0, the division is trivial and exact
    if (deg2 == 0) {
        for (k=0; k<=deg1; k++) {
            mpq_div(out_pol[k], pol1[k], pol2[0]);
        }
        mpq_clear(tmp);
        return 0;
    }

    int i, i_min=0;
    mpq_div(out_pol[0], pol1[0], pol2[0]);
    for (k=1; k<=deg1; k++) {
        mpq_set(out_pol[k], pol1[k]);
        if (k > deg2)
            i_min = k - deg2;
        for (i=i_min; i<k; i++) {
            mpq_mul(tmp, out_pol[i], pol2[k-i]);
            mpq_sub(out_pol[k], out_pol[k], tmp);
        }
	    mpq_div(out_pol[k], out_pol[k], pol2[0]);
    }

    mpq_clear(tmp);
    return mpq_cmp_ui(out_pol[deg1-deg2+1], 0, 1);
}


void mp_pcshft(mpc_t a, mpc_t b, mpc_t *d, int n)
{
	int k,j;
	mpc_t fac;
    mpc_init3(fac, wp2, wp2);
    mpc_t cnst;
    mpc_init3(cnst, wp2, wp2);

	mpc_t tmp;
    mpc_init3(tmp, wp2, wp2);

    mpc_set_d(cnst, 2, MPFR_RNDN);
    mpc_sub(tmp, b, a, MPFR_RNDN);
    mpc_div(cnst, cnst, tmp, MPFR_RNDN);
    mpc_set(fac, cnst, MPFR_RNDN);

	for (j=1; j<n; j++) {
		mpc_mul(d[j], d[j], fac, MPFR_RNDN);
		mpc_mul(fac, fac, cnst, MPFR_RNDN);
	}
    mpc_add(cnst, b, a, MPFR_RNDN);
    mpc_div_ui(cnst, cnst, 2, MPFR_RNDN);
	for (j=0; j<=n-2; j++) {
		for (k=n-2; k>=j; k--) {
            mpc_neg(d[k], d[k], MPFR_RNDN);
            mpc_fma(d[k], cnst, d[k+1], d[k], MPFR_RNDN);
            mpc_neg(d[k], d[k], MPFR_RNDN);
        }
    }
}


void poly_shift(mpc_t cnst, mpc_t *d, int n)
{
	int k,j;
	for (j=0; j<n; j++) {
		for (k=n-1; k>=j; k--) {
            mpc_fma(d[k], cnst, d[k+1], d[k], MPFR_RNDN);
        }
    }
}


void poly_mul_root(mpc_t *coeffs, int deg, mpc_t root) {
    /*
    Perform the product between a polynomial

        \sum_{i=0}^{deg} a_i * x^i

    (whose coefficients are given as input) and the polynomial

        x - root

    */
    mpc_set(coeffs[deg+1], coeffs[deg], MPFR_RNDN);
    for (int k=deg; k>0; k--) {
        mpc_neg(coeffs[k], coeffs[k], MPFR_RNDN);
        mpc_fma(coeffs[k], coeffs[k], root, coeffs[k-1], MPFR_RNDN);
    }
    mpc_mul(coeffs[0], coeffs[0], root, MPFR_RNDN);
    mpc_neg(coeffs[0], coeffs[0], MPFR_RNDN);
}


void poly_mul_root_cp(mpc_t *out, mpc_t *coeffs, int deg, mpc_t root) {
    /*
    Perform the product between a polynomial

        \sum_{i=0}^{deg} a_i * x^i

    (whose coefficients are given as input) and the polynomial

        x - root

    */

    mpc_set(out[deg+1], coeffs[deg], MPFR_RNDN);
    for (int k=deg; k>0; k--) {
        // ERROR: coeff should not change sign
        // mpc_neg(out[k], coeffs[k], MPFR_RNDN);
        // mpc_fma(out[k], out[k], root, coeffs[k-1], MPFR_RNDN);
        mpc_neg(coeffs[k], coeffs[k], MPFR_RNDN);
        mpc_fma(out[k], coeffs[k], root, coeffs[k-1], MPFR_RNDN);
    }
    mpc_mul(out[0], coeffs[0], root, MPFR_RNDN);
    mpc_neg(out[0], out[0], MPFR_RNDN);
}
