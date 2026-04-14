#include <cstdlib>
#include <time.h>

#include "mpc.h"

#include "global_vars.h"
#include "malloc_defs.h"
#include "tensor_utils.h"
#include "utils.h"
extern "C" {
  #include "algebra.h"
  #include "cpoly.h"
}
#include "eq_solver.h"


/*
 * Regular-singular block solver written in the "analytic part" variables.
 *
 * The current singular solver stores coefficients of
 *
 *   eta^lambda * sum_l sum_k c[l][k] eta^k log(eta)^l .
 *
 * For regular singular points the logarithmic tower can be seen as the
 * nilpotent part of eta^R. The helper below keeps the same external storage as
 * zero_solve_block(), but reorganizes the higher-order eta recurrence as an
 * augmented triangular solve on the active log levels.
 *
 * Concretely, for a fixed eigenvalue lambda and eta order k, the unknowns are
 * the coefficients c_l[k] for l = 0, ..., L-1 where L = sol_log_len-1.
 * They satisfy a block upper-triangular system
 *
 *   (B0 - lcm0 * (lambda + k) I) c_l[k] - lcm0 * c_{l+1}[k] = rhs_l[k]
 *
 * with the top-log same-k coefficient absent from the active system. This is
 * the regular-singular analogue of the analytic H(eta) formulation discussed in
 * the Bostan et al. direction. The implementation below flattens
 *
 *   C[k] = (c_0[k], ..., c_{L-1}[k])
 *
 * into an augmented vector of size b_len * L and propagates the recurrence in
 * divide-and-conquer fashion on the eta orders k. Each leaf still solves the
 * same block upper-triangular system, but the contributions from already known
 * eta orders are accumulated interval by interval.
 */

static const int RS_DC_THRESHOLD = 7;
static const int RS_DC_POLYMUL_THRESHOLD = 32;

typedef struct {
  double rhs_cache_init;
  double rhs_accumulation;
  double leaf_solve;
} rs_pass_timers;

typedef struct {
  int poly_cap;
  int prod_cap;
  int lcm_len;
  int block_stride;
  int b_len;
  mpc_t *src_poly;
  mpc_t *weighted_poly;
  mpc_t *prod0;
  mpc_t *prod1;
  mpc_t *lcm_kernel;
  mpc_t *block_kernels;
  mpc_t tmp;
} rs_polmul_workspace;

struct rs_dc_stats {
  int active_passes;
  int dc_passes;
  int seq_fallback_passes;
};


static void rs_init_polmul_workspace(
  rs_polmul_workspace *workspace,
  mpc_t *lcm,
  int span,
  int lcm_deg,
  int block_max_deg,
  int b_len
) {
  workspace->poly_cap = (span > 0) ? span : 1;
  workspace->prod_cap = workspace->poly_cap;
  workspace->lcm_len = (lcm_deg >= 0) ? (lcm_deg + 1) : 1;
  workspace->block_stride = (block_max_deg >= 0) ? (block_max_deg + 1) : 1;
  workspace->b_len = b_len;

  workspace->src_poly = new mpc_t[workspace->poly_cap];
  init_rk1_mpc(workspace->src_poly, workspace->poly_cap);

  workspace->weighted_poly = new mpc_t[workspace->poly_cap];
  init_rk1_mpc(workspace->weighted_poly, workspace->poly_cap);

  workspace->prod0 = new mpc_t[workspace->prod_cap];
  init_rk1_mpc(workspace->prod0, workspace->prod_cap);

  workspace->prod1 = new mpc_t[workspace->prod_cap];
  init_rk1_mpc(workspace->prod1, workspace->prod_cap);

  workspace->lcm_kernel = new mpc_t[workspace->lcm_len];
  init_rk1_mpc(workspace->lcm_kernel, workspace->lcm_len);
  mpc_set_d(workspace->lcm_kernel[0], 0, MPFR_RNDN);
  for (int shift = 1; shift <= lcm_deg; shift++) {
    mpc_set(workspace->lcm_kernel[shift], lcm[shift], MPFR_RNDN);
  }

  workspace->block_kernels = new mpc_t[b_len * workspace->block_stride];
  init_rk1_mpc(workspace->block_kernels, b_len * workspace->block_stride);

  mpc_init3(workspace->tmp, wp2, wp2);
}


static void rs_clear_polmul_workspace(rs_polmul_workspace *workspace) {
  mpc_clear(workspace->tmp);
  mpc_rk1_clear(workspace->src_poly, workspace->poly_cap);
  delete[] workspace->src_poly;
  mpc_rk1_clear(workspace->weighted_poly, workspace->poly_cap);
  delete[] workspace->weighted_poly;
  mpc_rk1_clear(workspace->prod0, workspace->prod_cap);
  delete[] workspace->prod0;
  mpc_rk1_clear(workspace->prod1, workspace->prod_cap);
  delete[] workspace->prod1;
  mpc_rk1_clear(workspace->lcm_kernel, workspace->lcm_len);
  delete[] workspace->lcm_kernel;
  mpc_rk1_clear(workspace->block_kernels, workspace->b_len * workspace->block_stride);
  delete[] workspace->block_kernels;
}


static int rs_block_has_non_zero(mpc_t ***block, int b_len, int block_max_deg) {
  for (int i = 0; i < b_len; i++) {
    for (int j = 0; j < b_len; j++) {
      for (int k = 0; k <= block_max_deg; k++) {
        if (!mpc_lessthan_tol(block[i][j][k])) {
          return 1;
        }
      }
    }
  }
  return 0;
}


static void rs_set_initial_constraints(
  mpc_t *****solutions,
  int b_len, int dim2,
  int *cum_eig, int num_cum_eig,
  int *block_log_len, int *sol_log_len,
  bool particular
) {
  for (int lam, n = 0; n < num_cum_eig; n++) {
    lam = cum_eig[n];
    if (!particular) {
      if (block_log_len[lam] == 0) {
        continue;
      }
      for (int i = 0; i < b_len; i++) {
        for (int j = 0; j < dim2; j++) {
          if (i == j) {
            mpc_set_d(solutions[n][0][i][j][0], 1, MPFR_RNDN);
          } else {
            mpc_set_d(solutions[n][0][i][j][0], 0, MPFR_RNDN);
          }
        }
      }
    } else {
      if (sol_log_len[lam] == 0) {
        continue;
      }
      for (int i = 0; i < b_len; i++) {
        for (int j = 0; j < dim2; j++) {
          mpc_set_d(solutions[n][0][i][j][0], 0, MPFR_RNDN);
        }
      }
    }
  }
}


static void rs_zero_block_homogeneous_return(
  mpc_t *****solutions,
  int b_len, int dim2, int eta_ord,
  int *cum_eig, int num_cum_eig,
  int *block_log_len, int *sol_log_len,
  bool particular
) {
  if (particular) {
    return;
  }

  for (int lam, n = 0; n < num_cum_eig; n++) {
    lam = cum_eig[n];
    if (block_log_len[lam] == 0) {
      continue;
    }

    const int top_log = sol_log_len[lam] - 1;
    for (int i = 0; i < b_len; i++) {
      for (int j = 0; j < dim2; j++) {
        mpc_set_d(solutions[n][top_log][i][j][0], 0, MPFR_RNDN);
      }
    }

    for (int l = sol_log_len[lam] - 2; l >= 1; l--) {
      for (int k = 0; k <= eta_ord; k++) {
        for (int i = 0; i < b_len; i++) {
          for (int j = 0; j < dim2; j++) {
            mpc_set_d(solutions[n][l][i][j][k], 0, MPFR_RNDN);
          }
        }
      }
    }

    for (int k = 1; k <= eta_ord; k++) {
      for (int i = 0; i < b_len; i++) {
        for (int j = 0; j < dim2; j++) {
          mpc_set_d(solutions[n][0][i][j][k], 0, MPFR_RNDN);
        }
      }
    }
  }
}


static void rs_seed_zero_order_logs(
  mpc_t *****solutions,
  mpc_t *lcm, mpc_t ***block,
  int b_len, int dim2, int sb_len,
  mpc_t *eig_list, int *cum_eig, int num_cum_eig,
  int *block_log_len, int *sol_log_len,
  bool particular, mpc_t ****const_term, int *rhs_log_len
) {
  mpc_t tmp;
  mpc_init3(tmp, wp2, wp2);

  for (int lam, n = 0; n < num_cum_eig; n++) {
    lam = cum_eig[n];
    if (sol_log_len[lam] == 0) {
      continue;
    }

    if (block_log_len[lam] > 0) {
      for (int l = 0; l < sol_log_len[lam] - 1; l++) {
        for (int i = 0; i < b_len; i++) {
          for (int j = 0; j < dim2; j++) {
            mpc_set_d(solutions[n][l + 1][i][j][0], 0, MPFR_RNDN);

            mpc_neg(tmp, lcm[0], MPFR_RNDN);
            mpc_fma(tmp, tmp, eig_list[lam], block[i][i][0], MPFR_RNDN);
            mpc_fma(
              solutions[n][l + 1][i][j][0],
              tmp,
              solutions[n][l][i][j][0],
              solutions[n][l + 1][i][j][0],
              MPFR_RNDN
            );

            for (int a = i + 1; a < b_len; a++) {
              mpc_fma(
                solutions[n][l + 1][i][j][0],
                block[i][a][0],
                solutions[n][l][a][j][0],
                solutions[n][l + 1][i][j][0],
                MPFR_RNDN
              );
            }
          }

          if (particular && sb_len > 0 && rhs_log_len[lam] > l) {
            mpc_add(
              solutions[n][l + 1][i][0][0],
              solutions[n][l + 1][i][0][0],
              const_term[n][l][i][0],
              MPFR_RNDN
            );
          }
        }

        for (int i = 0; i < b_len; i++) {
          for (int j = 0; j < dim2; j++) {
            mpc_div(
              solutions[n][l + 1][i][j][0],
              solutions[n][l + 1][i][j][0],
              lcm[0],
              MPFR_RNDN
            );
          }
        }
      }
    } else {
      for (int l = 1; l < sol_log_len[lam]; l++) {
        for (int i = 0; i < b_len; i++) {
          for (int j = 0; j < dim2; j++) {
            mpc_set_d(solutions[n][l][i][j][0], 0, MPFR_RNDN);
          }
        }
      }
    }
  }

  mpc_clear(tmp);
}


static void rs_precompute_inverse_cache(
  mpc_t ***inv_cache,
  mpc_t *lcm,
  mpc_t ***block,
  mpc_t eig,
  int b_len,
  int k_start,
  int eta_ord
) {
  mpc_t **leading;
  malloc_rk2_tens(leading, b_len, b_len);
  init_rk2_mpc(leading, b_len, b_len);

  mpc_t tmp;
  mpc_init3(tmp, wp2, wp2);

  for (int k = k_start; k <= eta_ord; k++) {
    for (int i = 0; i < b_len; i++) {
      for (int j = 0; j < b_len; j++) {
        if (i == j) {
          mpc_add_ui(tmp, eig, k, MPFR_RNDN);
          mpc_neg(tmp, tmp, MPFR_RNDN);
          mpc_fma(leading[i][i], tmp, lcm[0], block[i][i][0], MPFR_RNDN);
        } else {
          mpc_set(leading[i][j], block[i][j][0], MPFR_RNDN);
        }
      }
    }
    mp_inverse(inv_cache[k], leading, b_len);
  }

  mpc_clear(tmp);
  mpc_rk2_clear(leading, b_len, b_len);
  del_rk2_tens(leading, b_len);
}


static void rs_build_level_rhs(
  mpc_t **rhs_level,
  mpc_t *****solutions,
  mpc_t *lcm, mpc_t ***block,
  int b_len, int dim2,
  int lcm_deg, int block_max_deg,
  mpc_t eig,
  int n, int l, int k, int active_log_len,
  bool particular, mpc_t ****const_term, int rhs_log_len_lam
) {
  mpc_t tmp;
  mpc_init3(tmp, wp2, wp2);

  for (int i = 0; i < b_len; i++) {
    for (int j = 0; j < dim2; j++) {
      mpc_set_d(rhs_level[i][j], 0, MPFR_RNDN);

      const int max_lcm_pow = MIN(k, lcm_deg);
      for (int kp = 1; kp <= max_lcm_pow; kp++) {
        const int prev_ord = k - kp;
        if (l == active_log_len - 1 && prev_ord > 0) {
          continue;
        }
        mpc_fma(
          rhs_level[i][j],
          lcm[kp],
          solutions[n][l + 1][i][j][prev_ord],
          rhs_level[i][j],
          MPFR_RNDN
        );
      }

      const int max_block_pow = MIN(k, block_max_deg);
      for (int kp = 1; kp <= max_block_pow; kp++) {
        const int prev_ord = k - kp;
        for (int a = 0; a < b_len; a++) {
          if (i == a && kp <= lcm_deg) {
            mpc_add_ui(tmp, eig, prev_ord, MPFR_RNDN);
            mpc_neg(tmp, tmp, MPFR_RNDN);
            mpc_fma(tmp, tmp, lcm[kp], block[i][i][kp], MPFR_RNDN);
          } else {
            mpc_set(tmp, block[i][a][kp], MPFR_RNDN);
          }

          mpc_mul(tmp, tmp, solutions[n][l][a][j][prev_ord], MPFR_RNDN);
          mpc_sub(rhs_level[i][j], rhs_level[i][j], tmp, MPFR_RNDN);
        }
      }

      if (lcm_deg > max_block_pow) {
        const int max_lcm_only = MIN(k, lcm_deg);
        for (int kp = max_block_pow + 1; kp <= max_lcm_only; kp++) {
          const int prev_ord = k - kp;
          mpc_add_ui(tmp, eig, prev_ord, MPFR_RNDN);
          mpc_mul(tmp, tmp, lcm[kp], MPFR_RNDN);
          mpc_fma(
            rhs_level[i][j],
            tmp,
            solutions[n][l][i][j][prev_ord],
            rhs_level[i][j],
            MPFR_RNDN
          );
        }
      }
    }

    if (particular && rhs_log_len_lam > l) {
      mpc_sub(
        rhs_level[i][0],
        rhs_level[i][0],
        const_term[n][l][i][k],
        MPFR_RNDN
      );
    }
  }

  mpc_clear(tmp);
}


/* tmp_rhs is pre-allocated as [b_len][dim2] by the caller to avoid
 * repeated malloc/free for each eta order k.
 * inv is the pre-computed inverse matrix for the current k (b_len x b_len). */
static void rs_solve_augmented_eta_slice(
  mpc_t *****solutions,
  mpc_t **inv,
  mpc_t *lcm,
  mpc_t ***rhs_levels,
  int n,
  int b_len, int dim2,
  int active_log_len, int k,
  mpc_t **tmp_rhs
) {
  for (int l = active_log_len - 1; l >= 0; l--) {
    for (int i = 0; i < b_len; i++) {
      for (int j = 0; j < dim2; j++) {
        mpc_set(tmp_rhs[i][j], rhs_levels[l][i][j], MPFR_RNDN);
        if (l + 1 < active_log_len) {
          mpc_fma(
            tmp_rhs[i][j],
            lcm[0],
            solutions[n][l + 1][i][j][k],
            tmp_rhs[i][j],
            MPFR_RNDN
          );
        }
      }
    }

    for (int i = 0; i < b_len; i++) {
      for (int j = 0; j < dim2; j++) {
        mpc_set_d(solutions[n][l][i][j][k], 0, MPFR_RNDN);
        for (int a = 0; a < b_len; a++) {
          mpc_fma(
            solutions[n][l][i][j][k],
            inv[i][a],
            tmp_rhs[a][j],
            solutions[n][l][i][j][k],
            MPFR_RNDN
          );
        }
      }
    }
  }
}


static int rs_aug_row(int l, int i, int b_len) {
  return l * b_len + i;
}


static void rs_zero_top_log_slice(
  mpc_t *****solutions,
  int n,
  int active_log_len,
  int b_len, int dim2,
  int k
) {
  for (int i = 0; i < b_len; i++) {
    for (int j = 0; j < dim2; j++) {
      mpc_set_d(solutions[n][active_log_len][i][j][k], 0, MPFR_RNDN);
    }
  }
}


static void rs_dc_accumulate_interval_bulk(
  mpc_t ***rhs_cache,
  mpc_t *****solutions,
  mpc_t *lcm, mpc_t ***block,
  mpc_t eig,
  int n,
  int b_len, int dim2,
  int lcm_deg, int block_max_deg,
  int active_log_len,
  int src_lo, int src_hi,
  int dst_lo, int dst_hi
) {
  if (src_lo > src_hi || dst_lo > dst_hi) {
    return;
  }

  mpc_t coeff, term;
  mpc_init3(coeff, wp2, wp2);
  mpc_init3(term, wp2, wp2);

  for (int l = 0; l < active_log_len; l++) {
    const int row_base = l * b_len;

    if (l < active_log_len - 1) {
      for (int shift = 1; shift <= lcm_deg; shift++) {
        const int prev_lo = (src_lo > dst_lo - shift) ? src_lo : (dst_lo - shift);
        const int prev_hi = MIN(src_hi, dst_hi - shift);
        if (prev_lo > prev_hi) {
          continue;
        }

        for (int prev_ord = prev_lo; prev_ord <= prev_hi; prev_ord++) {
          const int k = prev_ord + shift;
          for (int i = 0; i < b_len; i++) {
            for (int j = 0; j < dim2; j++) {
              mpc_fma(
                rhs_cache[k][row_base + i][j],
                lcm[shift],
                solutions[n][l + 1][i][j][prev_ord],
                rhs_cache[k][row_base + i][j],
                MPFR_RNDN
              );
            }
          }
        }
      }
    } else if (src_lo == 0 && src_hi >= 0) {
      const int prev_ord = 0;
      const int shift_lo = (1 > dst_lo) ? 1 : dst_lo;
      const int shift_hi = MIN(lcm_deg, dst_hi);
      for (int shift = shift_lo; shift <= shift_hi; shift++) {
        const int k = prev_ord + shift;
        for (int i = 0; i < b_len; i++) {
          for (int j = 0; j < dim2; j++) {
            mpc_fma(
              rhs_cache[k][row_base + i][j],
              lcm[shift],
              solutions[n][l + 1][i][j][prev_ord],
              rhs_cache[k][row_base + i][j],
              MPFR_RNDN
            );
          }
        }
      }
    }

    for (int shift = 1; shift <= block_max_deg; shift++) {
      const int prev_lo = (src_lo > dst_lo - shift) ? src_lo : (dst_lo - shift);
      const int prev_hi = MIN(src_hi, dst_hi - shift);
      if (prev_lo > prev_hi) {
        continue;
      }

      for (int i = 0; i < b_len; i++) {
        for (int a = 0; a < b_len; a++) {
          mpc_neg(coeff, block[i][a][shift], MPFR_RNDN);
          for (int prev_ord = prev_lo; prev_ord <= prev_hi; prev_ord++) {
            const int k = prev_ord + shift;
            for (int j = 0; j < dim2; j++) {
              mpc_mul(term, coeff, solutions[n][l][a][j][prev_ord], MPFR_RNDN);
              mpc_add(
                rhs_cache[k][row_base + i][j],
                rhs_cache[k][row_base + i][j],
                term,
                MPFR_RNDN
              );
            }
          }
        }
      }
    }

    for (int shift = 1; shift <= lcm_deg; shift++) {
      const int prev_lo = (src_lo > dst_lo - shift) ? src_lo : (dst_lo - shift);
      const int prev_hi = MIN(src_hi, dst_hi - shift);
      if (prev_lo > prev_hi) {
        continue;
      }

      for (int prev_ord = prev_lo; prev_ord <= prev_hi; prev_ord++) {
        const int k = prev_ord + shift;
        mpc_add_ui(coeff, eig, prev_ord, MPFR_RNDN);
        mpc_mul(coeff, coeff, lcm[shift], MPFR_RNDN);
        for (int i = 0; i < b_len; i++) {
          for (int j = 0; j < dim2; j++) {
            mpc_fma(
              rhs_cache[k][row_base + i][j],
              coeff,
              solutions[n][l][i][j][prev_ord],
              rhs_cache[k][row_base + i][j],
              MPFR_RNDN
            );
          }
        }
      }
    }
  }

  mpc_clear(coeff);
  mpc_clear(term);
}


static void rs_dc_accumulate_interval_polmul(
  mpc_t ***rhs_cache,
  mpc_t *****solutions,
  mpc_t *lcm, mpc_t ***block,
  mpc_t eig,
  int n,
  int b_len, int dim2,
  int lcm_deg, int block_max_deg,
  int active_log_len,
  int src_lo, int src_hi,
  int dst_lo, int dst_hi,
  rs_polmul_workspace *workspace
) {
  if (src_lo > src_hi || dst_lo > dst_hi) {
    return;
  }

  const int dst_len = dst_hi - dst_lo + 1;

  /*
   * Trim the source range to its active window: only src[active_lo_X..src_hi]
   * can contribute to any dst k in [dst_lo, dst_hi] via a kernel of degree D_X,
   * since k' >= k - D_X >= dst_lo - D_X.  The earlier src elements are zero in
   * the convolution for all requested outputs and can be skipped entirely.
   * This reduces the Karatsuba call from O(src_len x kernel_len) to
   * O(min(D,src_len) x kernel_len) -- a D x D product when D < src_len.
   */
  const int active_lo_blk = (src_lo > dst_lo - block_max_deg)
                             ? src_lo : dst_lo - block_max_deg;
  const int active_lo_lcm = (src_lo > dst_lo - lcm_deg)
                             ? src_lo : dst_lo - lcm_deg;
  const int active_len_blk = src_hi - active_lo_blk + 1;
  const int active_len_lcm = src_hi - active_lo_lcm + 1;

  /* prod_lo/prod_hi are relative to the (trimmed) active_lo; the mapping
   * active_lo + prod_lo + t  =  dst_lo + t  keeps the rhs_cache indexing
   * unchanged. */
  const int prod_lo_blk = dst_lo - active_lo_blk;
  const int prod_hi_blk = dst_hi - active_lo_blk;
  const int prod_lo_lcm = dst_lo - active_lo_lcm;
  const int prod_hi_lcm = dst_hi - active_lo_lcm;

  mpc_t *src_poly = workspace->src_poly;
  mpc_t *weighted_poly = workspace->weighted_poly;
  mpc_t *prod0 = workspace->prod0;
  mpc_t *prod1 = workspace->prod1;
  mpc_t *lcm_kernel = workspace->lcm_kernel;
  mpc_t *block_kernels = workspace->block_kernels;
  const int block_stride = workspace->block_stride;

  for (int l = 0; l < active_log_len; l++) {
    const int row_base = l * b_len;

    /* lcm l+1 contribution (off-diagonal log term).
     * For l = active_log_len-1, solutions[n][active_log_len][...][k'] is zero
     * for all k' > 0 (rs_zero_top_log_slice), so only k'=0 can contribute;
     * that special case is handled by the direct loop below. */
    if (l < active_log_len - 1 && lcm_deg > 0 && active_len_lcm > 0) {
      for (int i = 0; i < b_len; i++) {
        for (int j = 0; j < dim2; j++) {
          for (int t = 0; t < active_len_lcm; t++) {
            mpc_set(src_poly[t], solutions[n][l + 1][i][j][active_lo_lcm + t], MPFR_RNDN);
          }

          mul_poly_segment(prod0, src_poly, lcm_kernel,
                           active_len_lcm - 1, lcm_deg,
                           prod_lo_lcm, prod_hi_lcm);
          for (int t = 0; t < dst_len; t++) {
            mpc_add(
              rhs_cache[dst_lo + t][row_base + i][j],
              rhs_cache[dst_lo + t][row_base + i][j],
              prod0[t],
              MPFR_RNDN
            );
          }
        }
      }
    } else if (src_lo == 0 && active_lo_lcm == 0 && src_hi >= 0) {
      /* l = active_log_len-1, and k'=0 is the only contributing source order. */
      const int shift_lo = (1 > dst_lo) ? 1 : dst_lo;
      const int shift_hi = MIN(lcm_deg, dst_hi);
      for (int shift = shift_lo; shift <= shift_hi; shift++) {
        for (int i = 0; i < b_len; i++) {
          for (int j = 0; j < dim2; j++) {
            mpc_fma(
              rhs_cache[shift][row_base + i][j],
              lcm[shift],
              solutions[n][l + 1][i][j][0],
              rhs_cache[shift][row_base + i][j],
              MPFR_RNDN
            );
          }
        }
      }
    }

    /* Block contribution. */
    if (block_max_deg > 0 && active_len_blk > 0) {
      for (int a = 0; a < b_len; a++) {
        for (int i = 0; i < b_len; i++) {
          mpc_t *block_kernel = block_kernels + i * block_stride;
          mpc_set_d(block_kernel[0], 0, MPFR_RNDN);
          for (int shift = 1; shift <= block_max_deg; shift++) {
            mpc_neg(block_kernel[shift], block[i][a][shift], MPFR_RNDN);
          }
        }

        for (int j = 0; j < dim2; j++) {
          for (int t = 0; t < active_len_blk; t++) {
            mpc_set(src_poly[t], solutions[n][l][a][j][active_lo_blk + t], MPFR_RNDN);
          }

          for (int i = 0; i < b_len; i++) {
            mpc_t *block_kernel = block_kernels + i * block_stride;

            mul_poly_segment(prod0, src_poly, block_kernel,
                             active_len_blk - 1, block_max_deg,
                             prod_lo_blk, prod_hi_blk);
            for (int t = 0; t < dst_len; t++) {
              mpc_add(
                rhs_cache[dst_lo + t][row_base + i][j],
                rhs_cache[dst_lo + t][row_base + i][j],
                prod0[t],
                MPFR_RNDN
              );
            }
          }
        }
      }
    }

    /* lcm l contribution (diagonal, weighted by eig + k'). */
    if (lcm_deg > 0 && active_len_lcm > 0) {
      for (int i = 0; i < b_len; i++) {
        for (int j = 0; j < dim2; j++) {
          for (int t = 0; t < active_len_lcm; t++) {
            const int prev_ord = active_lo_lcm + t;
            mpc_set(src_poly[t], solutions[n][l][i][j][prev_ord], MPFR_RNDN);
            mpc_mul_ui(weighted_poly[t], src_poly[t], (unsigned long) prev_ord, MPFR_RNDN);
          }

          mul_poly_segment(prod0, src_poly, lcm_kernel,
                           active_len_lcm - 1, lcm_deg,
                           prod_lo_lcm, prod_hi_lcm);
          mul_poly_segment(prod1, weighted_poly, lcm_kernel,
                           active_len_lcm - 1, lcm_deg,
                           prod_lo_lcm, prod_hi_lcm);

          for (int t = 0; t < dst_len; t++) {
            mpc_fma(workspace->tmp, eig, prod0[t], prod1[t], MPFR_RNDN);
            mpc_add(
              rhs_cache[dst_lo + t][row_base + i][j],
              rhs_cache[dst_lo + t][row_base + i][j],
              workspace->tmp,
              MPFR_RNDN
            );
          }
        }
      }
    }
  }
}


static bool rs_use_polmul_accumulator(
  int lcm_deg,
  int block_max_deg,
  int src_lo, int src_hi,
  int dst_lo, int dst_hi
) {
  if (src_lo > src_hi || dst_lo > dst_hi) {
    return false;
  }

  const int kernel_len = ((block_max_deg > lcm_deg) ? block_max_deg : lcm_deg) + 1;
  if (kernel_len < RS_DC_POLYMUL_THRESHOLD) {
    return false;
  }

  /*
   * After source trimming, Karatsuba operates on active_len x kernel_len where
   * active_len = src_hi - active_lo + 1  and  active_lo = max(src_lo, dst_lo - D).
   * Use polmul only when active_len is also large enough for Karatsuba to win
   * over the bulk direct loop (which costs active_len^2/2 per combination).
   */
  const int D = kernel_len - 1;
  const int active_lo = (src_lo > dst_lo - D) ? src_lo : dst_lo - D;
  const int active_len = (active_lo <= src_hi) ? src_hi - active_lo + 1 : 0;

  return active_len >= RS_DC_POLYMUL_THRESHOLD;
}


static void rs_dc_accumulate_interval(
  mpc_t ***rhs_cache,
  mpc_t *****solutions,
  mpc_t *lcm, mpc_t ***block,
  mpc_t eig,
  int n,
  int b_len, int dim2,
  int lcm_deg, int block_max_deg,
  int active_log_len,
  int src_lo, int src_hi,
  int dst_lo, int dst_hi,
  rs_pass_timers *timers,
  rs_polmul_workspace *workspace
) {
  timespec start_el_local, end_el_local;
  if (timers != NULL) {
    clock_gettime(CLOCK_MONOTONIC, &start_el_local);
  }

  if (workspace != NULL && rs_use_polmul_accumulator(
        lcm_deg, block_max_deg,
        src_lo, src_hi, dst_lo, dst_hi)) {
    rs_dc_accumulate_interval_polmul(
      rhs_cache, solutions, lcm, block, eig, n,
      b_len, dim2, lcm_deg, block_max_deg, active_log_len,
      src_lo, src_hi, dst_lo, dst_hi, workspace
    );
  } else {
    rs_dc_accumulate_interval_bulk(
      rhs_cache, solutions, lcm, block, eig, n,
      b_len, dim2, lcm_deg, block_max_deg, active_log_len,
      src_lo, src_hi, dst_lo, dst_hi
    );
  }

  if (timers != NULL) {
    clock_gettime(CLOCK_MONOTONIC, &end_el_local);
    timers->rhs_accumulation += timespec_to_double(start_el_local, end_el_local);
  }
}


static void rs_seed_augmented_rhs_cache(
  mpc_t ***rhs_cache,
  mpc_t *****solutions,
  mpc_t *lcm, mpc_t ***block,
  mpc_t eig,
  int n,
  int b_len, int dim2,
  int eta_ord, int k_start,
  int lcm_deg, int block_max_deg,
  int active_log_len,
  bool particular, mpc_t ****const_term, int rhs_log_len_lam,
  rs_pass_timers *timers,
  rs_polmul_workspace *workspace
) {
  const int aug_dim = b_len * active_log_len;
  timespec start_el_local, end_el_local;
  if (timers != NULL) {
    clock_gettime(CLOCK_MONOTONIC, &start_el_local);
  }

  for (int k = k_start; k <= eta_ord; k++) {
    for (int row = 0; row < aug_dim; row++) {
      for (int j = 0; j < dim2; j++) {
        mpc_set_d(rhs_cache[k][row][j], 0, MPFR_RNDN);
      }
    }
  }

  if (particular) {
    for (int l = 0; l < MIN(active_log_len, rhs_log_len_lam); l++) {
      for (int k = k_start; k <= eta_ord; k++) {
        for (int i = 0; i < b_len; i++) {
          mpc_sub(
            rhs_cache[k][rs_aug_row(l, i, b_len)][0],
            rhs_cache[k][rs_aug_row(l, i, b_len)][0],
            const_term[n][l][i][k],
            MPFR_RNDN
          );
        }
      }
    }
  }

  if (timers != NULL) {
    clock_gettime(CLOCK_MONOTONIC, &end_el_local);
    timers->rhs_cache_init += timespec_to_double(start_el_local, end_el_local);
  }

  if (k_start > 0) {
    rs_dc_accumulate_interval(
      rhs_cache,
      solutions,
      lcm, block,
      eig,
      n,
      b_len, dim2,
      lcm_deg, block_max_deg,
      active_log_len,
      0, k_start - 1,
      k_start, eta_ord,
      timers,
      workspace
    );
  }
}


/* rs_dc_solve_leaf: solve a single eta-order k and zero the top log slice.
 * tmp_rhs is pre-allocated [b_len][dim2] by the caller.
 * inv is the pre-computed inverse matrix for k (b_len x b_len). */
static void rs_dc_solve_leaf(
  mpc_t *****solutions,
  mpc_t ***rhs_cache,
  mpc_t **inv,
  mpc_t *lcm,
  mpc_t ***rhs_views,
  int n,
  int b_len, int dim2,
  int active_log_len,
  int k,
  mpc_t **tmp_rhs,
  rs_pass_timers *timers
) {
  for (int l = 0; l < active_log_len; l++) {
    rhs_views[l] = rhs_cache[k] + l * b_len;
  }

  timespec start_el_local, end_el_local;
  if (timers != NULL) {
    clock_gettime(CLOCK_MONOTONIC, &start_el_local);
  }
  rs_solve_augmented_eta_slice(
    solutions,
    inv,
    lcm,
    rhs_views,
    n,
    b_len, dim2,
    active_log_len, k,
    tmp_rhs
  );
  if (timers != NULL) {
    clock_gettime(CLOCK_MONOTONIC, &end_el_local);
    timers->leaf_solve += timespec_to_double(start_el_local, end_el_local);
  }
  rs_zero_top_log_slice(
    solutions,
    n,
    active_log_len,
    b_len, dim2,
    k
  );
}


static void rs_dc_recurse(
  mpc_t *****solutions,
  mpc_t ***rhs_cache,
  mpc_t ***inv_cache,
  mpc_t *lcm, mpc_t ***block,
  mpc_t eig,
  int n,
  int b_len, int dim2,
  int lcm_deg, int block_max_deg,
  int active_log_len,
  int lo, int hi,
  mpc_t ***rhs_views,
  mpc_t **tmp_rhs,
  rs_pass_timers *timers,
  rs_polmul_workspace *workspace
) {
  if (lo > hi) {
    return;
  }

  if (lo == hi) {
    rs_dc_solve_leaf(
      solutions,
      rhs_cache,
      inv_cache[lo],
      lcm,
      rhs_views,
      n,
      b_len, dim2,
      active_log_len,
      lo,
      tmp_rhs,
      timers
    );
    return;
  }

  const int mid = (lo + hi) / 2;
  rs_dc_recurse(
    solutions,
    rhs_cache,
    inv_cache,
    lcm, block,
    eig,
    n,
    b_len, dim2,
    lcm_deg, block_max_deg,
    active_log_len,
    lo, mid,
    rhs_views,
    tmp_rhs,
    timers,
    workspace
  );
  rs_dc_accumulate_interval(
    rhs_cache,
    solutions,
    lcm, block,
    eig,
    n,
    b_len, dim2,
    lcm_deg, block_max_deg,
    active_log_len,
    lo, mid,
    mid + 1, hi,
    timers,
    workspace
  );
  rs_dc_recurse(
    solutions,
    rhs_cache,
    inv_cache,
    lcm, block,
    eig,
    n,
    b_len, dim2,
    lcm_deg, block_max_deg,
    active_log_len,
    mid + 1, hi,
    rhs_views,
    tmp_rhs,
    timers,
    workspace
  );
}


/* rs_seq_solve_range: sequential k-by-k solver.
 *
 * When inv_cache == NULL (SEQ mode), the inverse matrix for each k is
 * computed on-the-fly from lcm[0] and block[*][*][0], using O(b_len^2)
 * memory instead of O(eta_ord * b_len^2).  The computation is identical
 * to rs_precompute_inverse_cache but done one step at a time. */
static void rs_seq_solve_range(
  mpc_t *****solutions,
  mpc_t ***rhs_cache,
  mpc_t ***inv_cache,      /* NULL → compute inv on-the-fly */
  mpc_t *lcm, mpc_t ***block,
  mpc_t eig,
  int n,
  int b_len, int dim2,
  int lcm_deg, int block_max_deg,
  int active_log_len,
  int lo, int hi,
  mpc_t ***rhs_views,
  mpc_t **tmp_rhs,
  rs_pass_timers *timers,
  rs_polmul_workspace *workspace
) {
  if (lo > hi) {
    return;
  }

  /* For on-the-fly mode allocate a single leading / inv slot. */
  mpc_t **leading = NULL, **inv_single = NULL;
  if (inv_cache == NULL) {
    malloc_rk2_tens(leading, b_len, b_len);
    init_rk2_mpc(leading, b_len, b_len);
    malloc_rk2_tens(inv_single, b_len, b_len);
    init_rk2_mpc(inv_single, b_len, b_len);
  }

  mpc_t tmp_eig;
  mpc_init3(tmp_eig, wp2, wp2);

  for (int k = lo; k <= hi; k++) {
    mpc_t **inv_k;
    if (inv_cache == NULL) {
      /* Build the leading matrix for this k and invert. */
      for (int i = 0; i < b_len; i++) {
        for (int j = 0; j < b_len; j++) {
          if (i == j) {
            mpc_add_ui(tmp_eig, eig, k, MPFR_RNDN);
            mpc_neg(tmp_eig, tmp_eig, MPFR_RNDN);
            mpc_fma(leading[i][i], tmp_eig, lcm[0], block[i][i][0], MPFR_RNDN);
          } else {
            mpc_set(leading[i][j], block[i][j][0], MPFR_RNDN);
          }
        }
      }
      mp_inverse(inv_single, leading, b_len);
      inv_k = inv_single;
    } else {
      inv_k = inv_cache[k];
    }

    rs_dc_solve_leaf(
      solutions,
      rhs_cache,
      inv_k,
      lcm,
      rhs_views,
      n,
      b_len, dim2,
      active_log_len,
      k,
      tmp_rhs,
      timers
    );
    if (k < hi) {
      rs_dc_accumulate_interval(
        rhs_cache,
        solutions,
        lcm, block,
        eig,
        n,
        b_len, dim2,
        lcm_deg, block_max_deg,
        active_log_len,
        k, k,
        k + 1, hi,
        timers,
        workspace
      );
    }
  }

  mpc_clear(tmp_eig);
  if (inv_cache == NULL) {
    mpc_rk2_clear(leading, b_len, b_len);
    del_rk2_tens(leading, b_len);
    mpc_rk2_clear(inv_single, b_len, b_len);
    del_rk2_tens(inv_single, b_len);
  }
}


/* -----------------------------------------------------------------------
 * rs_solve_one_class: run one solve pass (homogeneous or particular) for a
 * single eigenvalue class, given a pre-computed inverse cache.
 *
 * tmp_rhs must be pre-allocated as [b_len][>=dim2] by the caller.
 * rhs_cache and rhs_views are allocated internally.
 * ----------------------------------------------------------------------- */
static void rs_solve_one_class(
  mpc_t *****solutions,
  mpc_t ***inv_cache,
  mpc_t *lcm, mpc_t ***block,
  mpc_t eig,
  int n,
  int b_len, int dim2,
  int eta_ord, int k_start,
  int lcm_deg, int block_max_deg,
  int active_log_len,
  bool particular, mpc_t ****const_term, int rhs_log_len_lam,
  mpc_t **tmp_rhs,
  bool use_dc,
  rs_dc_stats *stats,
  rs_pass_timers *timers
) {
  bool run_dc = use_dc;
  int cost_proxy = 0;
  int threshold = 0;
  if (run_dc) {
    const int span = eta_ord - k_start + 1;
    const int D = (block_max_deg > lcm_deg) ? block_max_deg : lcm_deg;
    cost_proxy = span * (D > 0 ? D : 1) * active_log_len;
    threshold = RS_DC_THRESHOLD * b_len * b_len;
    if (cost_proxy <= threshold) {
      run_dc = false;
    }
  }

  if (stats != NULL) {
    stats->active_passes++;
    if (run_dc) {
      stats->dc_passes++;
    } else {
      stats->seq_fallback_passes++;
    }
  }

  const int aug_dim = b_len * active_log_len;
  rs_polmul_workspace polmul_workspace;
  rs_init_polmul_workspace(
    &polmul_workspace,
    lcm,
    eta_ord - k_start + 1,
    lcm_deg,
    block_max_deg,
    b_len
  );
  mpc_t ***rhs_cache;
  malloc_rk3_tens(rhs_cache, eta_ord + 1, aug_dim, dim2);
  init_rk3_mpc(rhs_cache, eta_ord + 1, aug_dim, dim2);
  rs_seed_augmented_rhs_cache(
    rhs_cache, solutions, lcm, block, eig, n,
    b_len, dim2, eta_ord, k_start,
    lcm_deg, block_max_deg, active_log_len,
    particular, const_term, rhs_log_len_lam,
    timers, &polmul_workspace
  );

  mpc_t ***rhs_views = new mpc_t**[active_log_len];
  if (run_dc) {
    rs_dc_recurse(
      solutions, rhs_cache, inv_cache, lcm, block, eig, n,
      b_len, dim2, lcm_deg, block_max_deg, active_log_len,
      k_start, eta_ord, rhs_views, tmp_rhs, timers, &polmul_workspace
    );
  } else {
    rs_seq_solve_range(
      solutions, rhs_cache, inv_cache, lcm, block, eig, n,
      b_len, dim2, lcm_deg, block_max_deg, active_log_len,
      k_start, eta_ord, rhs_views, tmp_rhs, timers, &polmul_workspace
    );
  }
  delete[] rhs_views;
  mpc_rk3_clear(rhs_cache, eta_ord + 1, aug_dim, dim2);
  del_rk3_tens(rhs_cache, eta_ord + 1, aug_dim);
  rs_clear_polmul_workspace(&polmul_workspace);
}


/* -----------------------------------------------------------------------
 * Main implementation (single pass: either homogeneous or particular).
 * tmp_rhs is allocated once here and reused across all eigenvalue classes.
 * ----------------------------------------------------------------------- */
static void zero_solve_block_rs_augmented_impl(mpc_t *****solutions,
  mpc_t *lcm, mpc_t ***block,
  int *b_idx, int b_len, int sb_len,
  int eta_ord, int lcm_deg, int block_max_deg,
  mpc_t *eig_list, int *cum_eig, int num_cum_eig,
  int *block_log_len, int *sol_log_len, int num_classes,
  bool particular, mpc_t ****const_term, int *rhs_log_len,
  bool use_dc
) {
  (void) b_idx;
  (void) num_classes;

  int dim2 = b_len;
  if (particular) {
    dim2 = 1;
  }

  rs_set_initial_constraints(
    solutions,
    b_len, dim2,
    cum_eig, num_cum_eig,
    block_log_len, sol_log_len,
    particular
  );

  if (!rs_block_has_non_zero(block, b_len, block_max_deg) && !particular) {
    rs_zero_block_homogeneous_return(
      solutions,
      b_len, dim2, eta_ord,
      cum_eig, num_cum_eig,
      block_log_len, sol_log_len,
      particular
    );
    return;
  }

  rs_seed_zero_order_logs(
    solutions,
    lcm, block,
    b_len, dim2, sb_len,
    eig_list, cum_eig, num_cum_eig,
    block_log_len, sol_log_len,
    particular, const_term, rhs_log_len
  );

  // Pre-allocate tmp_rhs once; reused for every k and every eigenvalue class.
  mpc_t **tmp_rhs;
  malloc_rk2_tens(tmp_rhs, b_len, dim2);
  init_rk2_mpc(tmp_rhs, b_len, dim2);
  rs_pass_timers pass_timers = {0, 0, 0};

  for (int lam, n = 0; n < num_cum_eig; n++) {
    lam = cum_eig[n];

    if (sol_log_len[lam] == 0) {
      continue;
    }

    int k_start = 1;
    if (block_log_len[lam] == 0) {
      if (particular) {
        k_start = 0;
      } else {
        continue;
      }
    }

    const int active_log_len = sol_log_len[lam] - 1;
    if (active_log_len <= 0) {
      continue;
    }

    /* For DC mode precompute the full inv_cache (random access needed).
     * For SEQ mode pass NULL and let rs_seq_solve_range compute on-the-fly,
     * reducing peak memory from O(eta_ord * b_len^2) to O(b_len^2). */
    mpc_t ***inv_cache = NULL;
    if (use_dc) {
      malloc_rk3_tens(inv_cache, eta_ord + 1, b_len, b_len);
      init_rk3_mpc(inv_cache, eta_ord + 1, b_len, b_len);
      rs_precompute_inverse_cache(
        inv_cache,
        lcm, block,
        eig_list[lam],
        b_len,
        k_start, eta_ord
      );
    }

    const int rhs_log_len_lam = (particular && rhs_log_len != NULL) ? rhs_log_len[lam] : 0;
    rs_solve_one_class(
      solutions, inv_cache, lcm, block, eig_list[lam], n,
      b_len, dim2, eta_ord, k_start,
      lcm_deg, block_max_deg, active_log_len,
      particular, const_term, rhs_log_len_lam,
      tmp_rhs, use_dc, NULL, &pass_timers
    );

    if (use_dc) {
      mpc_rk3_clear(inv_cache, eta_ord + 1, b_len, b_len);
      del_rk3_tens(inv_cache, eta_ord + 1, b_len);
    }
  }

  mpc_rk2_clear(tmp_rhs, b_len, dim2);
  del_rk2_tens(tmp_rhs, b_len);
}


/* -----------------------------------------------------------------------
 * Fused homogeneous + particular implementation.
 *
 * Processes both hsol and psol in a single pass over eigenvalue classes,
 * sharing the inverse cache computation (O(eta_ord * b_len^3) matrix
 * inversions) between the two passes.
 * ----------------------------------------------------------------------- */
static void zero_solve_block_rs_augmented_fused_impl(
  mpc_t *****hsol, mpc_t *****psol,
  mpc_t *lcm, mpc_t ***block,
  int *b_idx, int b_len, int sb_len,
  int eta_ord, int lcm_deg, int block_max_deg,
  mpc_t *eig_list, int *cum_eig, int num_cum_eig,
  int *block_log_len, int *sol_log_len, int num_classes,
  mpc_t ****const_term, int *rhs_log_len,
  bool use_dc
) {
  (void) b_idx;
  (void) num_classes;

  // Set initial conditions for both passes independently
  rs_set_initial_constraints(hsol, b_len, b_len, cum_eig, num_cum_eig, block_log_len, sol_log_len, false);
  rs_set_initial_constraints(psol, b_len, 1,     cum_eig, num_cum_eig, block_log_len, sol_log_len, true);

  const int block_non_zero = rs_block_has_non_zero(block, b_len, block_max_deg);

  if (!block_non_zero) {
    rs_zero_block_homogeneous_return(
      hsol, b_len, b_len, eta_ord,
      cum_eig, num_cum_eig,
      block_log_len, sol_log_len, false
    );
  }

  rs_seed_zero_order_logs(
    hsol, lcm, block, b_len, b_len, sb_len,
    eig_list, cum_eig, num_cum_eig,
    block_log_len, sol_log_len,
    false, NULL, NULL
  );
  rs_seed_zero_order_logs(
    psol, lcm, block, b_len, 1, sb_len,
    eig_list, cum_eig, num_cum_eig,
    block_log_len, sol_log_len,
    true, const_term, rhs_log_len
  );

  // Pre-allocate tmp_rhs for the larger dim2 = b_len; reused for both passes.
  mpc_t **tmp_rhs;
  malloc_rk2_tens(tmp_rhs, b_len, b_len);
  init_rk2_mpc(tmp_rhs, b_len, b_len);
  rs_pass_timers hom_timers = {0, 0, 0};
  rs_pass_timers inhom_timers = {0, 0, 0};

  for (int lam, n = 0; n < num_cum_eig; n++) {
    lam = cum_eig[n];

    if (sol_log_len[lam] == 0) {
      continue;
    }

    const int active_log_len = sol_log_len[lam] - 1;
    if (active_log_len <= 0) {
      continue;
    }

    const bool do_h = block_non_zero && (block_log_len[lam] != 0);
    const int k_start_p = (block_log_len[lam] == 0) ? 0 : 1;
    const int k_start_inv = do_h ? MIN(1, k_start_p) : k_start_p;

    // Compute inverse cache once for this eigenvalue class
    mpc_t ***inv_cache;
    malloc_rk3_tens(inv_cache, eta_ord + 1, b_len, b_len);
    init_rk3_mpc(inv_cache, eta_ord + 1, b_len, b_len);
    rs_precompute_inverse_cache(
      inv_cache, lcm, block, eig_list[lam], b_len, k_start_inv, eta_ord
    );

    // Homogeneous pass (shared inv_cache)
    if (do_h) {
      rs_solve_one_class(
        hsol, inv_cache, lcm, block, eig_list[lam], n,
        b_len, b_len, eta_ord, 1,
        lcm_deg, block_max_deg, active_log_len,
        false, NULL, 0,
        tmp_rhs, use_dc, NULL, &hom_timers
      );
    }

    // Particular pass (shared inv_cache)
    {
      const int rhs_log_len_lam = (rhs_log_len != NULL) ? rhs_log_len[lam] : 0;
      rs_solve_one_class(
        psol, inv_cache, lcm, block, eig_list[lam], n,
        b_len, 1, eta_ord, k_start_p,
        lcm_deg, block_max_deg, active_log_len,
        true, const_term, rhs_log_len_lam,
        tmp_rhs, use_dc, NULL, &inhom_timers
      );
    }

    mpc_rk3_clear(inv_cache, eta_ord + 1, b_len, b_len);
    del_rk3_tens(inv_cache, eta_ord + 1, b_len);
  }

  mpc_rk2_clear(tmp_rhs, b_len, b_len);
  del_rk2_tens(tmp_rhs, b_len);
}


/* -----------------------------------------------------------------------
 * Public entry points
 * ----------------------------------------------------------------------- */

void zero_solve_block_rs_augmented(mpc_t *****solutions,
  mpc_t *lcm, mpc_t ***block,
  int *b_idx, int b_len, int sb_len,
  int eta_ord, int lcm_deg, int block_max_deg,
  mpc_t *eig_list, int *cum_eig, int num_cum_eig,
  int *block_log_len, int *sol_log_len, int num_classes,
  bool particular, mpc_t ****const_term, int *rhs_log_len
) {
  zero_solve_block_rs_augmented_impl(
    solutions,
    lcm, block,
    b_idx, b_len, sb_len,
    eta_ord, lcm_deg, block_max_deg,
    eig_list, cum_eig, num_cum_eig,
    block_log_len, sol_log_len, num_classes,
    particular, const_term, rhs_log_len,
    true
  );
}



void zero_solve_block_rs_augmented_fused(
  mpc_t *****hsol, mpc_t *****psol,
  mpc_t *lcm, mpc_t ***block,
  int *b_idx, int b_len, int sb_len,
  int eta_ord, int lcm_deg, int block_max_deg,
  mpc_t *eig_list, int *cum_eig, int num_cum_eig,
  int *block_log_len, int *sol_log_len, int num_classes,
  mpc_t ****const_term, int *rhs_log_len
) {
  zero_solve_block_rs_augmented_fused_impl(
    hsol, psol,
    lcm, block,
    b_idx, b_len, sb_len,
    eta_ord, lcm_deg, block_max_deg,
    eig_list, cum_eig, num_cum_eig,
    block_log_len, sol_log_len, num_classes,
    const_term, rhs_log_len,
    true
  );
}


