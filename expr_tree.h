#ifndef EXPR_TREE_H
#define EXPR_TREE_H
#include <stddef.h>
#include <stdio.h>
typedef struct Expr Expr;
typedef struct Trie Trie;
typedef enum { EXPR_OK=0, EXPR_PARSE, EXPR_ALLOC, EXPR_MISSING_VAR, EXPR_DOMAIN, EXPR_RANGE } ExprStatus;
/* Caller owns returned trees; use expr_free(). */
Expr *expr_parse(const char *source, ExprStatus *status);
Expr *expr_derivative(const Expr *expression, const char *variable, ExprStatus *status);
void expr_print(const Expr *expression, FILE *out);
void expr_free(Expr *expression);
/* trie holds lowercase ASCII-letter variable names only */
Trie *trie_create(void);
int trie_put(Trie *trie, const char *name, double value);
int trie_get(const Trie *trie, const char *name, double *value);
void trie_free(Trie *trie);
ExprStatus expr_evaluate(const Expr *expression, const Trie *variables, double *out);
const char *expr_status_message(ExprStatus status);

/* High-order differentiation at x=0 using the existing expression tree.
   out[n] = (d^n expression / dx^n)(0) / n!.
   Differentiation is propagated through the AST as Taylor coefficients;
   unlike repeatedly building full trees, memory stays O(order).
   Supports arithmetic, negation, logarithm and a constant-base exponential.
   Handles removable 0/0 singularities by cancellation of leading x powers.
*/
ExprStatus expr_taylor_zero(const Expr *expression, const char *variable,
                            size_t order, long double *out);

#endif
