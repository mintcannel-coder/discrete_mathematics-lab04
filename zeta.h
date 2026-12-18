#ifndef ZETA_H
#define ZETA_H

/* Return 0 on success; 1 input error, 2 insufficient accuracy/range,
   3 expression-tree evaluation error. */
int zeta_even_eps(unsigned k, long double epsilon, long double *result,
                  long double *estimated_roundoff);
int zeta_three(long double epsilon, long double *result,
               unsigned long *terms, long double *error_bound);

/* Compatibility for the original demonstration. */
int zeta_even(unsigned k, long double *result);

#endif
