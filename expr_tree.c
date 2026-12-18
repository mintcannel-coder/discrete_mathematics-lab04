#include "expr_tree.h"
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define PI 3.14159265358979323846264338327950288
#define EULER 2.7182818284590452353602874713526625
typedef enum
{
    NUM, VAR, ADD, SUB, MUL, DIV, POW, NEG, INV, SIN, COS, TAN, COT, LN, LOG
}
Kind;
struct Expr
{
    Kind kind;
    double num;
    char *name;
    struct Expr *a, *b;
};
struct Trie
{
    struct Trie *next[26];
    int present;
    double value;
};
static ExprStatus failure;
static char *dupstr(const char *s)
{
    size_t n=strlen(s)+1;
    char *p=malloc(n);
    if (p)
        memcpy(p,s,n);
    return p;
}

static Expr *node(Kind k, Expr *a, Expr *b)
{
    Expr *n=calloc(1,sizeof *n);
    if (!n)
    {
        failure=EXPR_ALLOC;
        return NULL;
    }
    n->kind=k;
    n->a=a;
    n->b=b;
    return n;
}

void expr_free(Expr *n)
{
    if (n)
    {
        expr_free(n->a);
        expr_free(n->b);
        free(n->name);
        free(n);
    }
}

static Expr *number(double x)
{
    Expr *n=node(NUM,NULL,NULL);
    if (n)
        n->num=x;
    return n;
}

static Expr *variable(const char *s)
{
    Expr *n=node(VAR,NULL,NULL);
    if (n)
    {
        n->name=dupstr(s);
        if (!n->name)
        {
            expr_free(n);
            failure=EXPR_ALLOC;
            return NULL;
        }
    }
    return n;
}

static Expr *copy(const Expr *n)
{
    if (!n)
        return NULL;
    Expr *a=copy(n->a),*b=copy(n->b);
    Expr *r=node(n->kind,a,b);
    if (!r)
    {
        expr_free(a);
        expr_free(b);
        return NULL;
    }
    r->num=n->num;
    if (n->name)
    {
        r->name=dupstr(n->name);
        if (!r->name)
        {
            expr_free(r);
            failure=EXPR_ALLOC;
            return NULL;
        }
    }
    return r;
}

static int eq(const Expr *a,const Expr *b)
{
    if (!a||!b)
        return a==b;
    if (a->kind!=b->kind)
        return 0;
    if (a->kind==NUM)
        return a->num==b->num;
    if (a->kind==VAR)
        return strcmp(a->name,b->name)==0;
    return eq(a->a,b->a)&&eq(a->b,b->b);
}

static int zero(const Expr*n)
{
    return n&&n->kind==NUM&&n->num==0;
}

static int one(const Expr*n)
{
    return n&&n->kind==NUM&&n->num==1;
}

static Expr *simplify(Expr *n);
static Expr *make(Kind k,Expr *a,Expr *b)
{
    Expr*n=node(k,a,b);
    if (!n)
    {
        expr_free(a);
        expr_free(b);
        return NULL;
    }
    return simplify(n);
}

static int safe_const(Kind k,double a,double b,double *v)
{
    double x=0;
    switch (k)
    {
    case ADD:
        x=a+b;
        break;
    case SUB:
        x=a-b;
        break;
    case MUL:
        x=a*b;
        break;
    case DIV:
        if (b==0)
            return 0;
        x=a/b;
        break;
    case POW:
        if (a==0&&b<=0)
            return 0;
        if (a<0&&floor(b)!=b)
            return 0;
        errno=0;
        x=pow(a,b);
        if (errno||!isfinite(x))
            return 0;
        break;
    case NEG:
        x=-a;
        break;
    case INV:
        if (a==0)
            return 0;
        x=1/a;
        break;
    case SIN:
        x=sin(a);
        break;
    case COS:
        x=cos(a);
        break;
    case TAN:
        if (fabs(cos(a))<1e-12)
            return 0;
        x=tan(a);
        break;
    case COT:
        if (fabs(sin(a))<1e-12)
            return 0;
        x=cos(a)/sin(a);
        break;
    case LN:
        if (a<=0)
            return 0;
        x=log(a);
        break;
    case LOG:
        if (a<=0||b<=0||b==1)
            return 0;
        x=log(a)/log(b);
        break;
    default:
        return 0;
    }
    if (!isfinite(x))
        return 0;
    if (fabs(x)<1e-12)
        x=0;
    else if (fabs(x-1)<1e-12)
        x=1;
    else if (fabs(x+1)<1e-12)
        x=-1;
    *v=x;
    return 1;
}

static Expr *replace_child(Expr*n, Expr *keep, Expr *discard)
{
    if (keep==n->a)
        n->a=NULL;
    else if (keep==n->b)
        n->b=NULL;
    if (discard==n->a)
        n->a=NULL;
    else if (discard==n->b)
        n->b=NULL;
    expr_free(discard);
    expr_free(n);
    return keep;
}

static Expr *simplify(Expr*n)
{
    if (!n)
        return NULL;
    Expr *a=n->a,*b=n->b;
    double v;
    if (a&&a->kind==NUM&&(!b||b->kind==NUM)&&safe_const(n->kind,a->num,b?b->num:0,&v))
    {
        expr_free(n);
        return number(v);
    }
    switch (n->kind)
    {
    case NEG:
        if (a&&a->kind==NEG)
        {
            Expr *keep=a->a;
            a->a=NULL;
            expr_free(n);
            return keep;
        }
        if (zero(a))
            return replace_child(n,a,NULL);
        break;
    case INV:
        if (a&&a->kind==INV)
        {
            Expr*keep=a->a;
            a->a=NULL;
            expr_free(n);
            return keep;
        }
        break;
    case ADD:
        if (zero(a))
            return replace_child(n,b,a);
        if (zero(b))
            return replace_child(n,a,b);
        /* combine equal monomials or equal powers of a named variable */
        {
            const Expr *ua=a,*ub=b;
            double ca=1,cb=1;
            if (a&&a->kind==MUL&&a->a&&a->a->kind==NUM)
            {
                ca=a->a->num;
                ua=a->b;
            }
            if (b&&b->kind==MUL&&b->a&&b->a->kind==NUM)
            {
                cb=b->a->num;
                ub=b->b;
            }
            if (ua&&ub&&eq(ua,ub)&&((ua->kind==VAR)||         (ua->kind==POW&&ua->a&&ua->a->kind==VAR)))
            {
                Expr *mon=copy(ua);
                expr_free(n);
                return make(MUL,number(ca+cb),mon);
            }
        }
        break;
    case SUB:
        if (zero(b))
            return replace_child(n,a,b);
        if (eq(a,b))
        {
            expr_free(n);
            return number(0);
        }
        if (zero(a))
        {
            n->a=NULL;
            n->b=NULL;
            expr_free(a);
            expr_free(n);
            return make(NEG,b,NULL);
        }
        break;
    case MUL:
        if (zero(a)||zero(b))
        {
            expr_free(n);
            return number(0);
        }
        if (one(a))
            return replace_child(n,b,a);
        if (one(b))
            return replace_child(n,a,b);
        /* x^u*x^v => x^(u+v), for identical named variables */
        if (a&&b&&a->kind==VAR&&b->kind==VAR&&eq(a,b))
        {
            Expr*base=copy(a);
            expr_free(n);
            return make(POW,base,number(2));
        }
        if (a&&b&&a->kind==POW&&b->kind==POW&&eq(a->a,b->a))
        {
            Expr*base=copy(a->a),*exp=make(ADD,copy(a->b),copy(b->b));
            expr_free(n);
            return make(POW,base,exp);
        }
        break;
    case DIV:
        if (zero(a)&&!(b&&b->kind==NUM&&b->num==0))
        {
            expr_free(n);
            return number(0);
        }
        if (one(b))
            return replace_child(n,a,b);
        if (eq(a,b))
        {
            expr_free(n);
            return number(1);
        }
        break;
    case POW:
        if (zero(b)&&!(a&&a->kind==NUM&&a->num==0))
        {
            expr_free(n);
            return number(1);
        }
        if (one(b))
            return replace_child(n,a,b);
        if (one(a))
        {
            expr_free(n);
            return number(1);
        }
        break;
    default:
        break;
    }
    return n;
}
typedef struct
{
    const char *p;
    ExprStatus error;
}
Parser;
static void ws(Parser*p)
{
    while (isspace((unsigned char)*p->p))
        p->p++;
}

static int op_precedence(char c)
{
    switch (c)
    {
    case '`':
        return 1;
    case '+':
    case '-':return 2;
    case '*':
    case '/':return 3;
    case '^':
             return 5;
    default:
             return 0;
    }
}

static Expr *parse_prec(Parser*p,int minp);
static Expr *parse_atom(Parser*p)
{
    ws(p);
    const char*s=p->p;
    if (*s=='(')
    {
        p->p++;
        Expr*n=parse_prec(p,1);
        ws(p);
        if (*p->p!=')')
        {
            p->error=EXPR_PARSE;
            expr_free(n);
            return NULL;
        }
        p->p++;
        return n;
    }
    if (*s=='~'||*s=='#')
    {
        p->p++;
        Kind k=*s=='~'?NEG:INV;
        Expr*a=parse_prec(p,4);
        if (!a)
            return NULL;
        return make(k,a,NULL);
    }
    /* regular unary minus is also supported */
    if (*s=='-')
    {
        p->p++;
        Expr*a=parse_prec(p,4);
        if (!a)
            return NULL;
        return make(NEG,a,NULL);
    }
    if (isdigit((unsigned char)*s)||*s=='.')
    {
        char *end;
        errno=0;
        double v=strtod(s,&end);
        if (end==s||errno||!isfinite(v))
        {
            p->error=EXPR_PARSE;
            return NULL;
        }
        p->p=end;
        return number(v);
    }
    if (!strncmp(s,"c_e",3)&&!islower((unsigned char)s[3]))
    {
        p->p+=3;
        return number(EULER);
    }
    if (!strncmp(s,"c_pi",4)&&!islower((unsigned char)s[4]))
    {
        p->p+=4;
        return number(PI);
    }
    if (islower((unsigned char)*s))
    {
        const char*start=s;
        while (islower((unsigned char)*p->p))
            p->p++;
        size_t len=(size_t)(p->p-start);
        if (len>255)
        {
            p->error=EXPR_PARSE;
            return NULL;
        }
        char id[256];
        memcpy(id,start,len);
        id[len]=0;
        ws(p);
        Kind kind=VAR;
        if (!strcmp(id,"sin"))
            kind=SIN;
        else if (!strcmp(id,"cos"))
            kind=COS;
        else if (!strcmp(id,"tg")||!strcmp(id,"tan"))
            kind=TAN;
        else if (!strcmp(id,"ctg")||!strcmp(id,"cot"))
            kind=COT;
        else if (!strcmp(id,"ln"))
            kind=LN;
        else if (!strcmp(id,"log"))
            kind=LOG;
        if (kind!=VAR&&*p->p=='(')
        {
            p->p++;
            Expr*a=parse_prec(p,1);
            if (!a)
                return NULL;
            Expr*b=NULL;
            ws(p);
            if (kind==LOG)
            {
                if (*p->p!=',')
                {
                    expr_free(a);
                    p->error=EXPR_PARSE;
                    return NULL;
                }
                p->p++;
                b=parse_prec(p,1);
                if (!b)
                {
                    expr_free(a);
                    return NULL;
                }
            }
            ws(p);
            if (*p->p!=')')
            {
                expr_free(a);
                expr_free(b);
                p->error=EXPR_PARSE;
                return NULL;
            }
            p->p++;
            return make(kind,a,b);
        }
        return variable(id);
    }
    p->error=EXPR_PARSE;
    return NULL;
}

static Expr *differentiate(const Expr*n,const char*var);
static Expr *parse_prec(Parser*p,int minp)
{
    Expr*lhs=parse_atom(p);
    if (!lhs)
        return NULL;
    for (;;)
    {
        ws(p);
        char ch=*p->p;
        int prec=op_precedence(ch);
        if (prec<minp)
            break;
        p->p++;
        Expr*rhs=parse_prec(p,prec+(ch=='^'?0:1));
        if (!rhs)
        {
            expr_free(lhs);
            return NULL;
        }
        if (ch=='`')
        {
            if (rhs->kind!=VAR)
            {
                expr_free(lhs);
                expr_free(rhs);
                p->error=EXPR_PARSE;
                return NULL;
            }
            Expr *d=differentiate(lhs,rhs->name);
            expr_free(lhs);
            expr_free(rhs);
            lhs=d;
        }
        else
        {
            Kind k= ch=='+'?ADD:ch=='-'?SUB:ch=='*'?MUL:ch=='/'?DIV:POW;
            lhs=make(k,lhs,rhs);
        }
        if (!lhs)
        {
            p->error=EXPR_ALLOC;
            return NULL;
        }
    }
    return lhs;
}

Expr *expr_parse(const char *src,ExprStatus*status)
{
    failure=EXPR_OK;
    Parser p=
    {
        src?src:"",EXPR_OK
    };
    Expr*n=parse_prec(&p,1);
    ws(&p);
    if (p.error==EXPR_OK&&*p.p)
        p.error=EXPR_PARSE;
    if (failure!=EXPR_OK)
        p.error=failure;
    if (p.error!=EXPR_OK)
    {
        expr_free(n);
        n=NULL;
    }
    if (status)
        *status=p.error;
    return n;
}

static Expr *differentiate(const Expr*n,const char*v)
{
    if (!n)
        return NULL;
#define D(a) differentiate((a),v)
#define C(a) copy((a))
#define M(k,a,b) make((k),(a),(b))
    Expr*u=n->a,*w=n->b;
    switch (n->kind)
    {
    case NUM:
        return number(0);
    case VAR:
        return number(strcmp(n->name,v)==0?1:0);
    case ADD:
        return M(ADD,D(u),D(w));
    case SUB:
        return M(SUB,D(u),D(w));
    case NEG:
        return M(NEG,D(u),NULL);
    case MUL:
        return M(ADD,M(MUL,D(u),C(w)),M(MUL,C(u),D(w)));
    case DIV:
        return M(DIV,M(SUB,M(MUL,D(u),C(w)),M(MUL,C(u),D(w))),M(POW,C(w),number(2)));
    case INV:
        return M(NEG,M(DIV,D(u),M(POW,C(u),number(2))),NULL);
    case POW:
        if (w->kind==NUM)
            return M(MUL,M(MUL,number(w->num),M(POW,C(u),number(w->num-1))),D(u));
        return M(MUL,C(n),M(ADD,M(MUL,D(w),M(LN,C(u),NULL)),M(DIV,M(MUL,C(w),D(u)),C(u))));
    case SIN:
        return M(MUL,M(COS,C(u),NULL),D(u));
    case COS:
        return M(NEG,M(MUL,M(SIN,C(u),NULL),D(u)),NULL);
    case TAN:
        return M(DIV,D(u),M(POW,M(COS,C(u),NULL),number(2)));
    case COT:
        return M(NEG,M(DIV,D(u),M(POW,M(SIN,C(u),NULL),number(2))),NULL);
    case LN:
        return M(DIV,D(u),C(u));
    case LOG:
        /* d(ln(u)/ln(w)) = (u'/u * ln(w) - ln(u) * w'/w) / ln(w)^2 */
        return M(
            DIV,
            M(
                SUB,
                M(MUL, M(DIV, D(u), C(u)), M(LN, C(w), NULL)),
                M(MUL, M(LN, C(u), NULL), M(DIV, D(w), C(w)))
            ),
            M(POW, M(LN, C(w), NULL), number(2))
        );
    default:
        return NULL;
    }
#undef D
#undef C
#undef M
}

Expr *expr_derivative(const Expr*n,const char*var,ExprStatus*status)
{
    failure=EXPR_OK;
    Expr*r=NULL;
    if (!n||!var||!*var)
    {
        failure=EXPR_PARSE;
    }
    else
    {
        for (const char*s=var;*s;s++)
            if (*s<'a'||*s>'z')
            {
                failure=EXPR_PARSE;
                break;
            }
        if (!failure)
            r=differentiate(n,var);
    }
    if (status)
        *status=failure;
    return r;
}

static const char *names[]=
{
    "num","var","+","-","*","/","^","~","#","sin","cos","tg","ctg","ln","log"
};
void expr_print(const Expr*n,FILE*f)
{
    if (!n)
    {
        fputs("<null>",f);
        return;
    }
    if (n->kind==NUM)
    {
        fprintf(f,"%.12g",n->num);
        return;
    }
    if (n->kind==VAR)
    {
        fputs(n->name,f);
        return;
    }
    fputc('(',f);
    fputs(names[n->kind],f);
    fputc(' ',f);
    expr_print(n->a,f);
    if (n->b)
    {
        fputc(' ',f);
        expr_print(n->b,f);
    }
    fputc(')',f);
}

Trie *trie_create(void)
{
    return calloc(1,sizeof(Trie));
}

int trie_put(Trie*root,const char*s,double value)
{
    if (!root||!s||!*s||!isfinite(value))
        return 0;
    Trie *p=root;
    for (;*s;s++)
    {
        if (*s<'a'||*s>'z')
            return 0;
        unsigned i=(unsigned)(*s-'a');
        if (!p->next[i]&&(p->next[i]=trie_create())==NULL)
            return 0;
        p=p->next[i];
    }
    p->present=1;
    p->value=value;
    return 1;
}

int trie_get(const Trie*root,const char*s,double *out)
{
    if (!root||!s||!*s||!out)
        return 0;
    const Trie*p=root;
    for (;*s;s++)
    {
        if (*s<'a'||*s>'z'||!p->next[*s-'a'])
            return 0;
        p=p->next[*s-'a'];
    }
    if (!p->present)
        return 0;
    *out=p->value;
    return 1;
}

void trie_free(Trie*p)
{
    if (!p)
        return;
    for (int i=0;i<26;i++)
        trie_free(p->next[i]);
    free(p);
}
ExprStatus expr_evaluate(const Expr*n,const Trie*vars,double*out)
{
    if (!n||!out)
        return EXPR_PARSE;
    if (n->kind==NUM)
    {
        *out=n->num;
        return EXPR_OK;
    }
    if (n->kind==VAR)
        return trie_get(vars,n->name,out)?EXPR_OK:EXPR_MISSING_VAR;
    double a=0,b=0;
    ExprStatus s=expr_evaluate(n->a,vars,&a);
    if (s)
        return s;
    if (n->b)
    {
        s=expr_evaluate(n->b,vars,&b);
        if (s)
            return s;
    }
    if (!safe_const(n->kind,a,b,out))
        return EXPR_DOMAIN;
    return EXPR_OK;
}

const char *expr_status_message(ExprStatus s)
{
    switch (s)
    {
    case EXPR_OK:
        return "ok";
    case EXPR_PARSE:
        return "syntax/argument error";
    case EXPR_ALLOC:
        return "memory allocation error";
    case EXPR_MISSING_VAR:
        return "variable missing in trie";
    case EXPR_DOMAIN:
        return "undefined mathematical operation";
    case EXPR_RANGE:
        return "out of supported range";
    default:
        return "unknown";
    }
}

/* ---------- High-order differentiation of an expression tree ----------
 * Each coefficient of a Taylor jet is an evaluated derivative:
 *   jet[k] = numerical value of expression^(k)(0) / k!
 * Operations below follow from the product, quotient, logarithm and
 * exponential differentiation rules. This is not a recurrence for the
 * Bernoulli or harmonic numbers: those are recovered from an AST.
 */

static long double *jet_allocate(size_t order)
{
    if (order > (SIZE_MAX / sizeof(long double)) - 1)
    {
        return NULL;
    }

    return calloc(order + 1, sizeof(long double));
}

static int jet_is_zero(long double value)
{
    return fabsl(value) < 1.0e-24L;
}

static long double *jet_calculate(const Expr *expression,
                                   const Trie *point,
                                   const char *variable,
                                   size_t order,
                                   ExprStatus *status)
{
    long double *left = NULL;
    long double *right = NULL;
    long double *result = NULL;

    if (expression == NULL)
    {
        *status = EXPR_PARSE;
        return NULL;
    }

    result = jet_allocate(order);
    if (result == NULL)
    {
        *status = EXPR_ALLOC;
        return NULL;
    }

    if (expression->kind == NUM)
    {
        result[0] = (long double)expression->num;
        return result;
    }

    if (expression->kind == VAR)
    {
        if (strcmp(expression->name, variable) != 0)
        {
            *status = EXPR_MISSING_VAR;
            goto error;
        }
        double x0 = 0.0;
        if (!trie_get(point, expression->name, &x0))
        {
            *status = EXPR_MISSING_VAR;
            goto error;
        }
        result[0] = (long double)x0;
        if (order > 0)
        {
            result[1] = 1.0L;
        }
        return result;
    }

    left = jet_calculate(expression->a, point, variable, order, status);
    if (left == NULL)
    {
        goto error;
    }

    if (expression->b != NULL)
    {
        right = jet_calculate(expression->b, point, variable, order, status);
        if (right == NULL)
        {
            goto error;
        }
    }

    switch (expression->kind)
    {
        case NEG:
            for (size_t n = 0; n <= order; n++)
            {
                result[n] = -left[n];
            }
            break;

        case ADD:
        case SUB:
            for (size_t n = 0; n <= order; n++)
            {
                result[n] = left[n] +
                    (expression->kind == ADD ? right[n] : -right[n]);
            }
            break;

        case MUL:
            for (size_t n = 0; n <= order; n++)
            {
                long double sum = 0.0L;
                for (size_t k = 0; k <= n; k++)
                {
                    sum += left[k] * right[n - k];
                }
                result[n] = sum;
            }
            break;

        case INV:
        case DIV:
        {
            /* Remove common leading powers of x: x/(exp(x)-1). */
            long double *numerator = expression->kind == DIV ? left : NULL;
            long double *denominator = expression->kind == DIV ? right : left;
            size_t shift = 0;

            while (shift <= order && jet_is_zero(denominator[shift]))
            {
                if (numerator != NULL && !jet_is_zero(numerator[shift]))
                {
                    *status = EXPR_DOMAIN;
                    goto error;
                }
                shift++;
            }

            if (shift > order)
            {
                *status = EXPR_DOMAIN;
                goto error;
            }

            size_t remaining = order - shift;
            long double first = denominator[shift];
            int linear = 1;

            for (size_t n = 2; n <= remaining; n++)
            {
                if (!jet_is_zero(denominator[shift + n]))
                {
                    linear = 0;
                    break;
                }
            }

            for (size_t n = 0; n <= remaining; n++)
            {
                long double value = 0.0L;
                if (numerator != NULL)
                {
                    value = numerator[shift + n];
                }
                else if (shift + n == 0)
                {
                    value = 1.0L;
                }

                if (linear)
                {
                    if (n > 0)
                    {
                        value -= denominator[shift + 1] * result[n - 1];
                    }
                }
                else
                {
                    for (size_t j = 1; j <= n; j++)
                    {
                        value -= denominator[shift + j] * result[n - j];
                    }
                }
                result[n] = value / first;
            }
            break;
        }

        case LN:
        {
            if (left[0] <= 0.0L)
            {
                *status = EXPR_DOMAIN;
                goto error;
            }
            result[0] = logl(left[0]);

            /* Linear argument -> O(order), e.g. ln(1-x). */
            int linear = 1;
            for (size_t n = 2; n <= order; n++)
            {
                if (!jet_is_zero(left[n]))
                {
                    linear = 0;
                    break;
                }
            }

            if (linear)
            {
                long double t = left[1] / left[0];
                long double power = 1.0L;
                for (size_t n = 1; n <= order; n++)
                {
                    power *= -t;
                    result[n] = -power / (long double)n;
                }
            }
            else
            {
                /* Differentiate ln(A): A * (ln A)' = A'. */
                for (size_t n = 1; n <= order; n++)
                {
                    long double value = (long double)n * left[n];
                    for (size_t k = 1; k < n; k++)
                    {
                        value -= (long double)k * result[k] * left[n-k];
                    }
                    result[n] = value / ((long double)n * left[0]);
                }
            }
            break;
        }

        case POW:
        {
            if (expression->a->kind != NUM || left[0] <= 0.0L)
            {
                *status = EXPR_RANGE;
                goto error;
            }

            /* For Bernoulli: exp(x) as c_e^x. */
            long double logarithm = logl(left[0]);
            if (fabsl(left[0] - expl(1.0L)) < 1.0e-14L)
            {
                logarithm = 1.0L;
            }

            result[0] = expl(logarithm * right[0]);
            int linear = 1;
            for (size_t n = 2; n <= order; n++)
            {
                if (!jet_is_zero(right[n]))
                {
                    linear = 0;
                    break;
                }
            }

            if (linear)
            {
                long double t = logarithm * right[1];
                for (size_t n = 1; n <= order; n++)
                {
                    result[n] = result[n-1] * t / (long double)n;
                }
            }
            else
            {
                for (size_t n = 1; n <= order; n++)
                {
                    long double value = 0.0L;
                    for (size_t k = 1; k <= n; k++)
                    {
                        value += (long double)k * logarithm *
                                 right[k] * result[n-k];
                    }
                    result[n] = value / (long double)n;
                }
            }
            break;
        }

        default:
            *status = EXPR_RANGE;
            goto error;
    }

    free(left);
    free(right);
    return result;

error:
    free(left);
    free(right);
    free(result);
    return NULL;
}

ExprStatus expr_taylor_zero(const Expr *expression, const char *variable,
                            size_t order, long double *out)
{
    if (expression == NULL || variable == NULL || out == NULL)
    {
        return EXPR_PARSE;
    }

    /* One extra degree is needed for cancelling a 0/0 at x=0. */
    if (order > SIZE_MAX - 2)
    {
        return EXPR_RANGE;
    }

    /* The evaluation point is stored in the trie from task 33. */
    Trie *point = trie_create();
    if (point == NULL)
    {
        return EXPR_ALLOC;
    }
    if (!trie_put(point, variable, 0.0))
    {
        trie_free(point);
        return EXPR_PARSE;
    }

    ExprStatus status = EXPR_OK;
    long double *coefficients = jet_calculate(expression, point, variable,
                                               order + 1, &status);
    trie_free(point);
    if (coefficients == NULL)
    {
        return status;
    }

    for (size_t n = 0; n <= order; n++)
    {
        if (!isfinite(coefficients[n]))
        {
            free(coefficients);
            return EXPR_RANGE;
        }
        out[n] = coefficients[n];
    }

    free(coefficients);
    return EXPR_OK;
}
