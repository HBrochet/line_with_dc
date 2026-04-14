#ifndef CPOLY_KARATSUBA_H
#define CPOLY_KARATSUBA_H

#include "mpc.h"

extern const int KARATSUBA_THRESHOLD;

int poly_min_int(int a, int b);
int poly_max_int(int a, int b);
void init_poly_vec_local(mpc_t *pol, int len);
void clear_poly_vec_local(mpc_t *pol, int len);
void zero_poly_vec_local(mpc_t *pol, int len);

#endif
