#include "zeta.h"
#include "expr_tree.h"

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>

#define PI 3.141592653589793238462643383279502884L
#define MAX_BERNOULLI_K 8U
#define MAX_HARMONIC_TERMS 3000000UL

/* Extract coefficients from the tree of the CLOSED generating function.
   For an exponential generating function, coefficient[n] = B_n/n!.
   expr_taylor_zero differentiates the AST at zero (Taylor jets).
   This is NOT a direct recurrence for Bernoulli numbers. */
static int bernoulli_from_tree(unsigned k, long double *value)
{
    const unsigned order = 2U * k;
    ExprStatus status = EXPR_OK;
    Expr *tree = expr_parse("x/(c_e^x-1)", &status);

    if (tree == NULL)
    {
        return 3;
    }

    long double coefficients[2U * MAX_BERNOULLI_K + 1U];
    status = expr_taylor_zero(tree, "x", order, coefficients);
    expr_free(tree);

    if (status != EXPR_OK)
    {
        return 3;
    }

    *value = coefficients[order] * tgammal((long double)order + 1.0L);
    return isfinite(*value) ? 0 : 2;
}

int zeta_even_eps(unsigned k, long double epsilon, long double *result,
                  long double *estimated_roundoff)
{
    if (result == NULL || estimated_roundoff == NULL ||
        !isfinite(epsilon) || epsilon <= 0.0L || k == 0U)
    {
        return 1;
    }

    if (k > MAX_BERNOULLI_K)
    {
        return 2;
    }

    long double bernoulli = 0.0L;
    if (bernoulli_from_tree(k, &bernoulli) != 0)
    {
        return 3;
    }

    unsigned n = 2U * k;
    long double sign = (k % 2U == 1U) ? 1.0L : -1.0L;
    *result = sign * bernoulli * powl(2.0L * PI, (long double)n) /
              (2.0L * tgammal((long double)n + 1.0L));

    /* This is an estimate, NOT a rigorous bound on floating point error. */
    *estimated_roundoff = 10000.0L * LDBL_EPSILON * fabsl(*result);
    if (!isfinite(*result))
    {
        return 2;
    }

    return epsilon >= *estimated_roundoff ? 0 : 2;
}

int zeta_even(unsigned k, long double *result)
{
    long double roundoff;
    return zeta_even_eps(k, 1.0e-10L, result, &roundoff);
}

/* Spec: zeta(3) = 1/2 * sum_{n>=1} H_n/n^2.
   The H_n are recovered as derivatives at zero from the CLOSED OGF
       G(x) = -ln(1-x)/(1-x),  G^(n)(0)/n! = H_n.
   This uses the AST and its differentiation/evaluation machinery, not
   H_n=H_(n-1)+1/n and not direct generation of harmonic numbers.
   The integral tail estimate uses H_n <= 1+ln(n):
       1/2 * sum_{n>N} H_n/n^2 <= (ln(N)+2)/(2N).
 */
int zeta_three(long double epsilon, long double *result,
               unsigned long *terms, long double *error_bound)
{
    if (result == NULL || terms == NULL || error_bound == NULL ||
        !isfinite(epsilon) || epsilon <= 0.0L)
    {
        return 1;
    }

    unsigned long need = 2;
    while (need < MAX_HARMONIC_TERMS &&
           (logl((long double)need) + 2.0L) /
           (2.0L * (long double)need) > epsilon)
    {
        need++;
    }

    long double analytic_tail =
        (logl((long double)need) + 2.0L) / (2.0L * (long double)need);

    if (analytic_tail > epsilon)
    {
        *terms = need;
        *error_bound = analytic_tail;
        *result = NAN;
        return 2;
    }

    ExprStatus status = EXPR_OK;
    Expr *tree = expr_parse("~ln(1-x)/(1-x)", &status);
    if (tree == NULL)
    {
        return 3;
    }

    long double *coefficients = calloc((size_t)need + 1U,
                                        sizeof(long double));
    if (coefficients == NULL)
    {
        expr_free(tree);
        return 3;
    }

    status = expr_taylor_zero(tree, "x", (size_t)need, coefficients);
    expr_free(tree);

    if (status != EXPR_OK)
    {
        free(coefficients);
        return 3;
    }

    long double total = 0.0L;
    for (unsigned long n = 1; n <= need; n++)
    {
        long double denominator = (long double)n * (long double)n;
        total += coefficients[n] / denominator;
    }

    free(coefficients);

    *result = total / 2.0L;
    *terms = need;
    *error_bound = analytic_tail;
    return isfinite(*result) ? 0 : 2;
}
