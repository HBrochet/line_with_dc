#include <iostream>
#include <algorithm>
#include "mpc.h"

using namespace std;

#include "global_vars.h"
#include "malloc_defs.h"
#include "tensor_utils.h"
#include "utils.h"
extern "C" {
  #include "algebra.h"
}
#include "eq_solver.h"


/*
 * Divide-and-conquer series solver for a block of coupled ODEs.
 *
 * Solves the same recurrence as solve_block:
 *
 *   lcm[0] * k * c[m][k] =
 *       sum_n sum_{k'=0}^{k-1} block[m][n][k-k'-1] * c[n][k']   (block contribution)
 *     - sum_{k'=1}^{k-1} lcm[k-k'] * k' * c[m][k']              (lcm contribution)
 *     + const_term[m][k-1]                                        (sub-block, if sb_len > 0)
 *
 * with c[m][0] = solutions[b_idx[m]][0] given (initial condition).
 *
 * Algorithm: dc_recurse(lo, hi) fills slots lo..hi by
 *   1. Recursively solving the lower half [lo, mid]
 *   2. Propagating the cross-contribution of c[lo..mid] into the accumulated
 *      right-hand side rhs[m][k] for k in [mid+1, hi] (windowed convolution,
 *      window = block_max_deg and lcm_deg respectively)
 *   3. Recursively solving the upper half [mid+1, hi]
 *
 * Reference:
 *   Bostan, Chyzak, Ollivier, Salvy, Schost, Sedoglavic (2007)
 *   "Fast Computation of Power Series Solutions of Systems of Differential Equations"
 *
 * Adaptive threshold: DC is invoked only when
 *   eta_ord * max(block_max_deg, lcm_deg) > DC_THRESHOLD * b_len * b_len
 * Below this threshold the sequential solve_block is used instead, because the
 * log N overhead of the D&C recursion is not justified for small problems.
 */

static const int DC_THRESHOLD = 7;


/* -----------------------------------------------------------------------
 * Internal recursive helper.
 *
 * tmp_rec and inv are pre-allocated MPC temporaries passed from the caller
 * so that mpc_init3/mpc_clear are not called at every recursion level.
 * ----------------------------------------------------------------------- */
static void dc_recurse(
  mpc_t **solutions,
  mpc_t **rhs,
  mpc_t *lcm,
  mpc_t ***block,
  int *b_idx,
  int b_len,
  int lo, int hi,
  int lcm_deg,
  int block_max_deg,
  mpc_t tmp_rec,
  mpc_t inv
) {
  if (lo == hi) {
    // Base case: single coefficient
    // c[m][lo] = rhs[m][lo] / (lcm[0] * lo)
    int k = lo;
    mpc_mul_si(inv, lcm[0], k, MPFR_RNDN);
    for (int m = 0; m < b_len; m++) {
      mpc_div(solutions[b_idx[m]][k], rhs[m][k], inv, MPFR_RNDN);
    }
  } else {
    int mid = (lo + hi) / 2;

    // Step 1: solve lower half [lo, mid]
    dc_recurse(solutions, rhs, lcm, block, b_idx, b_len,
               lo, mid, lcm_deg, block_max_deg, tmp_rec, inv);

    // Step 2: propagate cross-contribution of c[lo..mid] into rhs[mid+1..hi]
    for (int k = mid + 1; k <= hi; k++) {
      // Block contribution: sum_n sum_{k'} block[m][n][k-k'-1] * c[n][k']
      // where k' in [max(lo, k-block_max_deg-1), min(mid, k-1)]
      int kp_b_lo = max(lo, k - block_max_deg - 1);
      int kp_b_hi = min(mid, k - 1);
      for (int m = 0; m < b_len; m++) {
        for (int kp = kp_b_lo; kp <= kp_b_hi; kp++) {
          for (int n = 0; n < b_len; n++) {
            mpc_mul(tmp_rec, block[m][n][k - kp - 1], solutions[b_idx[n]][kp], MPFR_RNDN);
            mpc_add(rhs[m][k], rhs[m][k], tmp_rec, MPFR_RNDN);
          }
        }
      }

      // LCM contribution: -sum_{k'} lcm[k-k'] * k' * c[m][k']
      // where k' in [max(lo, k-lcm_deg), min(mid, k-1)]
      int kp_l_lo = max(lo, k - lcm_deg);
      int kp_l_hi = min(mid, k - 1);
      for (int m = 0; m < b_len; m++) {
        for (int kp = kp_l_lo; kp <= kp_l_hi; kp++) {
          mpc_mul(tmp_rec, solutions[b_idx[m]][kp], lcm[k - kp], MPFR_RNDN);
          mpc_mul_si(tmp_rec, tmp_rec, kp, MPFR_RNDN);
          mpc_sub(rhs[m][k], rhs[m][k], tmp_rec, MPFR_RNDN);
        }
      }
    }

    // Step 3: solve upper half [mid+1, hi]
    dc_recurse(solutions, rhs, lcm, block, b_idx, b_len,
               mid + 1, hi, lcm_deg, block_max_deg, tmp_rec, inv);
  }
}


/* -----------------------------------------------------------------------
 * Public entry point — drop-in replacement for solve_block.
 * Same external signature and identical semantics.
 *
 * Falls back to solve_block for small problems where the D&C overhead
 * (extra log N factor from the recursion) is not justified.
 * ----------------------------------------------------------------------- */
void solve_block_dc(mpc_t **solutions,
  mpc_t *lcm, mpc_t ***block, mpc_t **const_term,
  int *b_idx, int b_len, int sb_len,
  int eta_ord, int lcm_deg, int block_max_deg
) {
  //////
  // ADAPTIVE THRESHOLD: fall back to sequential when problem is small
  //////
  const int D = (block_max_deg > lcm_deg) ? block_max_deg : lcm_deg;
  const int cost_proxy = eta_ord * (D > 0 ? D : 1);
  const int threshold = DC_THRESHOLD * b_len * b_len;
  if (cost_proxy <= threshold) {
    solve_block(solutions, lcm, block, const_term, b_idx, b_len, sb_len,
                eta_ord, lcm_deg, block_max_deg);
    return;
  }

  //////
  // CHECK IF INPUT BLOCK IS ZERO (mirrors solve_block lines 291-338)
  //////
  int block_non_zero = 0;
  for (int i = 0; i < b_len; i++) {
    for (int j = 0; j < b_len; j++) {
      for (int k = 0; k <= block_max_deg; k++) {
        if (!mpc_lessthan_tol(block[i][j][k])) {
          block_non_zero = 1;
          break;
        }
      }
      if (block_non_zero) break;
    }
    if (block_non_zero) break;
  }

  int const_term_non_zero = 0;
  if (sb_len > 0) {
    for (int i = 0; i < b_len; i++) {
      for (int k = 0; k < eta_ord; k++) {
        if (!mpc_lessthan_tol(const_term[i][k])) {
          const_term_non_zero = 1;
          break;
        }
      }
      if (const_term_non_zero) break;
    }
  }

  if (!block_non_zero && !const_term_non_zero) {
    for (int i = 0; i < b_len; i++) {
      for (int k = 1; k <= eta_ord; k++) {
        mpc_set_d(solutions[b_idx[i]][k], 0, MPFR_RNDN);
      }
    }
    return;
  }

  //////
  // ALLOCATE AND INITIALISE rhs[b_len][eta_ord+1]
  //////
  mpc_t **rhs;
  malloc_rk2_tens(rhs, b_len, eta_ord + 1);
  init_rk2_mpc(rhs, b_len, eta_ord + 1);

  // Pre-allocate MPC temporaries once (avoids mpc_init3/mpc_clear per recursion level)
  mpc_t tmp_seed, tmp_rec, inv;
  mpc_init3(tmp_seed, wp2, wp2);
  mpc_init3(tmp_rec, wp2, wp2);
  mpc_init3(inv, wp2, wp2);

  for (int m = 0; m < b_len; m++) {
    // slot 0 is unused (initial condition lives in solutions[b_idx[m]][0])
    mpc_set_d(rhs[m][0], 0, MPFR_RNDN);

    for (int k = 1; k <= eta_ord; k++) {
      mpc_set_d(rhs[m][k], 0, MPFR_RNDN);

      // Sub-block (const_term) contribution
      if (sb_len > 0) {
        mpc_add(rhs[m][k], rhs[m][k], const_term[m][k - 1], MPFR_RNDN);
      }

      // Block contribution from the initial condition c[n][0]
      // (the LCM contribution from k'=0 vanishes because the k' factor is 0)
      if (k <= block_max_deg + 1) {
        for (int n = 0; n < b_len; n++) {
          mpc_mul(tmp_seed, block[m][n][k - 1], solutions[b_idx[n]][0], MPFR_RNDN);
          mpc_add(rhs[m][k], rhs[m][k], tmp_seed, MPFR_RNDN);
        }
      }
    }
  }

  mpc_clear(tmp_seed);

  //////
  // INITIALISE SOLUTION SLOTS 1..eta_ord TO ZERO
  //////
  for (int m = 0; m < b_len; m++) {
    for (int k = 1; k <= eta_ord; k++) {
      mpc_set_d(solutions[b_idx[m]][k], 0, MPFR_RNDN);
    }
  }

  //////
  // DIVIDE-AND-CONQUER RECURSION
  //////
  dc_recurse(solutions, rhs, lcm, block, b_idx, b_len,
             1, eta_ord, lcm_deg, block_max_deg, tmp_rec, inv);

  //////
  // FREE
  //////
  mpc_clear(tmp_rec);
  mpc_clear(inv);
  mpc_rk2_clear(rhs, b_len, eta_ord + 1);
  del_rk2_tens(rhs, b_len);
}
