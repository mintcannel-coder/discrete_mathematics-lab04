#include "expr_tree.h"
#include "zeta.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <errno.h>
static void usage(const char *prog)
{
    printf("Usage:\n"
           "  %s demo\n"
           "  %s parse 'expression'\n"
           "  %s diff 'expression' variable\n"
           "  %s eval 'expression' name=value [name=value ...]\n"
           "  %s zeta2 K [epsilon]\n"
           "  %s zeta3 epsilon\n"
           "  %s coeff bernoulli N\n"
           "  %s coeff harmonic N\n"
           "  %s validate\n",
           prog, prog, prog, prog, prog, prog, prog, prog, prog);
    puts("Ops: ~ negation, # reciprocal, + - * / ^, ` variable (derivative), sin cos tg ctg ln log(expr,base), c_e c_pi.");
}

static int demo(void)
{
    ExprStatus st;
    Expr*n=expr_parse("((x^3 + 2*x) ` x)",&st);
    if (!n)
    {
        printf("parse: %s\n",expr_status_message(st));
        return 1;
    }
    printf("31. derivative operator during construction: ");
    expr_print(n,stdout);
    puts("");
    Expr *d=expr_derivative(n,"x",&st);
    if (!d)
    {
        expr_free(n);
        return 1;
    }
    printf("32. second derivative: ");
    expr_print(d,stdout);
    puts("");
    Trie*t=trie_create();
    if (!t||!trie_put(t,"x",3.0))
    {
        expr_free(n);
        expr_free(d);
        trie_free(t);
        return 1;
    }
    double v;
    st=expr_evaluate(n,t,&v);
    if (!st)
        printf("33. at x=3: %.12g\n",v);
    else printf("eval error: %s\n",expr_status_message(st));
    Expr *missing=expr_parse("y+1",&st);
    st=expr_evaluate(missing,t,&v);
    printf("33. missing variable error: %s\n",expr_status_message(st));
    expr_free(missing);
    expr_free(n);
    expr_free(d);
    trie_free(t);
    long double z;
    if (!zeta_even(1,&z))
        printf("34. zeta(2): %.15f (pi^2/6)\n", (double)z);
    unsigned long terms;
    long double bound;
    int rc=zeta_three(1e-4L,&z,&terms,&bound);
    printf("35. zeta(3): %.15f, terms=%lu, error<=%.3e, rc=%d\n", (double)z, terms, (double)bound, rc);
    return 0;
}
/* Numeric checks of tasks 21-30 through AST evaluation against first 7
   generating-function coefficients. This checks values, not symbolic identity. */
static int validate(void)
{
    const char *expression[] = {
        "x/(1-x-x^2)",
        "(1-(1-4*x)^0.5)/(2*x)",
        "x/(c_e^x-1)",
        "~ln(1-x)/(1-x)",
        "c_e^(c_e^x-1)",
        "(1+sin(x))/cos(x)",
        "x/ln(1+x)",
        "1/(1-4*x)^0.5",
        "c_e^(cos(sin(x))-1)",
        "c_e^(~x)/(1-x)"
    };

    const int expgen[] = {0, 0, 1, 0, 1, 1, 1, 0, 1, 1};

    const long double a[10][7] = {
        {0, 1, 1, 2, 3, 5, 8},
        {1, 1, 2, 5, 14, 42, 132},
        {1, -0.5L, 1.0L / 6, 0, -1.0L / 30, 0, 1.0L / 42},
        {0, 1, 1.5L, 11.0L / 6, 25.0L / 12, 137.0L / 60, 49.0L / 20},
        {1, 1, 2, 5, 15, 52, 203},
        {1, 1, 1, 2, 5, 16, 61},
        {1, 0.5L, -1.0L / 6, 0.25L, -19.0L / 30, 9.0L / 4, -863.0L / 84},
        {1, 2, 6, 20, 70, 252, 924},
        {1, 0, -1, 0, 8, 0, -127},
        {1, 0, 1, 2, 9, 44, 265}
    };

    int fail=0;
    long double fac[7]=
    {
        1,1,2,6,24,120,720
    };
    for (int i=0;i<10;i++)
    {
        ExprStatus st;
        Expr*n=expr_parse(expression[i],&st);
        if (!n)
        {
            printf("task %d: PARSE FAIL (%s)\n",21+i,expr_status_message(st));
            fail++;
            continue;
        }
        Trie*t=trie_create();
        int ok=1;
        for (int j=0;j<2;j++)
        {
            const long double x=(j==0?.01L:.025L);
            trie_put(t,"x",(double)x);
            double actual;
            st=expr_evaluate(n,t,&actual);
            long double approximation=0,power=1;
            for (int k=0;k<7;k++)
            {
                approximation+=a[i][k]*power/(expgen[i]?fac[k]:1);
                power*=x;
            }
            /* Pole-removed expressions lose precision near zero; use generous
               absolute threshold for truncation and floating point cancellation. */
            long double error=fabsl((long double)actual-approximation);
            if (st||error>0.00005L)
            {
                ok=0;
                printf("task %d: x=%.3f, |error|=%.4e, status=%s\n", 21 + i, (double)x, (double)error, expr_status_message(st));
            }
        }
        printf("task %d: %s (numerical check, 7 terms)\n",21+i,ok?"PASS":"FAIL");
        if (!ok)
            fail++;
        trie_free(t);
        expr_free(n);
    }
    return !!fail;
}

static int run_command(int argc, char **argv)
{
    if (argc < 2)
    {
        usage(argv[0]);
        return 1;
    }
    if (!strcmp(argv[1],"demo"))
        return demo();
    if (!strcmp(argv[1],"validate"))
        return validate();
    if (!strcmp(argv[1], "zeta2") && (argc == 3 || argc == 4))
    {
        char *end = NULL;
        errno = 0;
        unsigned long k = strtoul(argv[2], &end, 10);

        if (errno != 0 || *end != '\0' || argv[2][0] == '-' ||
            k == 0UL || k > 8UL)
        {
            puts("Error: k must be an integer from 1 to 8.");
            return 1;
        }

        long double epsilon = 1.0e-10L;
        if (argc == 4)
        {
            end = NULL;
            errno = 0;
            epsilon = strtold(argv[3], &end);
            if (errno != 0 || *end != '\0' || !isfinite(epsilon) ||
                epsilon <= 0.0L)
            {
                puts("Error: epsilon must be positive.");
                return 1;
            }
        }

        long double value = NAN;
        long double estimate = NAN;
        int rc = zeta_even_eps((unsigned)k, epsilon, &value, &estimate);

        if (rc == 1 || rc == 3)
        {
            puts("Error: calculation from generating function failed.");
            return rc;
        }

        printf("zeta(2*%lu)=%.15f\n", k, (double)value);
        printf("Estimated numeric roundoff: %.3e (not a proof of error bound)\n",
               (double)estimate);
        if (rc != 0)
        {
            puts("WARNING: requested epsilon is smaller than the estimated precision.");
        }
        return rc;
    }

    if (!strcmp(argv[1], "zeta3") && argc == 3)
    {
        char *end = NULL;
        errno = 0;
        long double epsilon = strtold(argv[2], &end);

        if (errno != 0 || *end != '\0' || !isfinite(epsilon) ||
            epsilon <= 0.0L)
        {
            puts("Error: epsilon must be positive.");
            return 1;
        }

        long double value = NAN;
        long double bound = NAN;
        unsigned long n = 0;
        int rc = zeta_three(epsilon, &value, &n, &bound);

        printf("zeta(3)~%.15f; terms=%lu; analytic series-tail bound <=%.6e\n",
               (double)value, n, (double)bound);
        if (rc != 0)
        {
            puts("WARNING: requested epsilon not attained / calculation failed.");
        }
        else
        {
            puts("Tail bound excludes floating-point rounding error.");
        }
        return rc;
    }
    if (!strcmp(argv[1], "coeff") && argc == 4)
    {
        char *end = NULL;
        unsigned long order = strtoul(argv[3], &end, 10);
        if (*end != '\0' || order > 16UL)
        {
            puts("Order must be 0..16.");
            return 1;
        }

        int bernoulli = strcmp(argv[2], "bernoulli") == 0;
        int harmonic = strcmp(argv[2], "harmonic") == 0;
        if (!bernoulli && !harmonic)
        {
            puts("Use: coeff bernoulli N or coeff harmonic N");
            return 1;
        }

        ExprStatus status = EXPR_OK;
        Expr *tree = expr_parse(bernoulli ? "x/(c_e^x-1)" :
                               "~ln(1-x)/(1-x)", &status);
        if (tree == NULL)
        {
            puts(expr_status_message(status));
            return 1;
        }

        long double coefficients[17];
        status = expr_taylor_zero(tree, "x", (size_t)order, coefficients);
        expr_free(tree);
        if (status != EXPR_OK)
        {
            puts(expr_status_message(status));
            return 1;
        }

        long double derivative = coefficients[order] * tgammal(order + 1.0L);
        printf("Taylor coefficient [x^%lu]G(x) = %.15f\n",
               order, (double)coefficients[order]);
        printf("Derivative G^(%lu)(0) = %.15f\n", order,
               (double)derivative);
        printf("Sequence value = %.15f\n",
               (double)(bernoulli ? derivative : coefficients[order]));
        return 0;
    }

    if ((!strcmp(argv[1],"parse")&&argc==3)||(!strcmp(argv[1],"diff")&&argc==4)||(!strcmp(argv[1],"eval")&&argc>=4))
    {
        ExprStatus st;
        Expr*n=expr_parse(argv[2],&st);
        if (!n)
        {
            printf("parse failed: %s\n",expr_status_message(st));
            return 1;
        }
        if (!strcmp(argv[1],"diff"))
        {
            Expr*d=expr_derivative(n,argv[3],&st);
            if (!d)
            {
                puts(expr_status_message(st));
                expr_free(n);
                return 1;
            }
            expr_print(d,stdout);
            puts("");
            expr_free(d);
        }
        else if (!strcmp(argv[1],"parse"))
        {
            expr_print(n,stdout);
            puts("");
        }
        else
        {
            Trie*t=trie_create();
            if (!t)
            {
                expr_free(n);
                return 1;
            }
            for (int i=3;i<argc;i++)
            {
                const char*eq=strchr(argv[i],'=');
                if (!eq)
                {
                    puts("expected var=value");
                    trie_free(t);
                    expr_free(n);
                    return 1;
                }
                size_t len=(size_t)(eq-argv[i]);
                if (len==0||len>255)
                {
                    puts("invalid name");
                    trie_free(t);
                    expr_free(n);
                    return 1;
                }
                char name[256];
                memcpy(name,argv[i],len);
                name[len]=0;
                char*end;
                double v=strtod(eq+1,&end);
                if (*end||end==eq+1||!trie_put(t,name,v))
                {
                    puts("invalid variable/value");
                    trie_free(t);
                    expr_free(n);
                    return 1;
                }
            }
            double value;
            st=expr_evaluate(n,t,&value);
            if (st)
                printf("evaluation error: %s\n",expr_status_message(st));
            else printf("%.15g\n",value);
            trie_free(t);
        }
        expr_free(n);
        return 0;
    }
    usage(argv[0]);
    return 1;
}


/* The CLI accepts quoted expressions, e.g. diff "x^3+2*x" x.
   Interactive and batch modes both reuse run_command(). */
static int parse_command_line(char *line, char **arguments, int capacity)
{
    int count = 1;
    arguments[0] = (char *)"lab4";
    char *cursor = line;

    while (*cursor != '\0')
    {
        while (isspace((unsigned char)*cursor))
        {
            cursor++;
        }

        if (*cursor == '\0' || *cursor == '#')
        {
            break;
        }

        if (count >= capacity)
        {
            return -1;
        }

        char quote = '\0';
        if (*cursor == '"' || *cursor == '\'')
        {
            quote = *cursor;
            cursor++;
        }

        arguments[count++] = cursor;

        if (quote != '\0')
        {
            while (*cursor != '\0' && *cursor != quote)
            {
                cursor++;
            }
            if (*cursor == '\0')
            {
                return -1;
            }
            *cursor = '\0';
            cursor++;
        }
        else
        {
            while (*cursor != '\0' && !isspace((unsigned char)*cursor))
            {
                cursor++;
            }
            if (*cursor != '\0')
            {
                *cursor = '\0';
                cursor++;
            }
        }
    }

    return count;
}

static int execute_text_line(char *line)
{
    char *argv[64];
    int argc = parse_command_line(line, argv, 64);
    if (argc < 0)
    {
        puts("Input error: unmatched quote or too many arguments.");
        return 1;
    }
    if (argc <= 1)
    {
        return 0;
    }
    if (strcmp(argv[1], "help") == 0)
    {
        usage(argv[0]);
        return 0;
    }
    return run_command(argc, argv);
}

static int run_batch(const char *filename)
{
    FILE *file = fopen(filename, "r");
    if (file == NULL)
    {
        perror("Cannot open input file");
        return 1;
    }

    char line[2048];
    int failures = 0;
    unsigned line_number = 0;
    while (fgets(line, sizeof(line), file) != NULL)
    {
        line_number++;
        printf("\n[File line %u] %s", line_number, line);
        if (strchr(line, '\n') == NULL && !feof(file))
        {
            fprintf(stderr, "Line %u is too long.\n", line_number);
            failures++;
            int c;
            while ((c = fgetc(file)) != EOF && c != '\n')
            {
            }
            continue;
        }
        failures += execute_text_line(line) != 0;
    }

    if (ferror(file))
    {
        perror("Failed to read batch input");
        failures++;
    }
    fclose(file);
    printf("\nBatch completed; errors: %d\n", failures);
    return failures != 0;
}

static void print_banner(void)
{
    puts("==================================================");
    puts("Discrete Mathematics - Laboratory work No. 4");
    puts("31: expression tree; 32: symbolic derivative");
    puts("33: trie variables; 34: zeta(2k); 35: zeta(3)");
    puts("Bernoulli/Harmonic coefficients: AST derivatives at x=0");
    puts("==================================================");
    puts("Available commands:");
    puts("  demo                   - show features 31-35");
    puts("  validate               - validate tasks 21-30 numerically");
    puts("  zeta2 K [epsilon]      - zeta(2K), 1 <= K <= 8");
    puts("  zeta3 epsilon          - zeta(3) with tail estimate");
    puts("  coeff bernoulli N      - nth derivative at zero, N<=16");
    puts("  coeff harmonic N       - nth Taylor coefficient, N<=16");
    puts("  parse \"expr\"           - expression tree");
    puts("  diff \"expr\" x          - symbolic derivative");
    puts("  eval \"expr\" x=2 y=3   - trie substitution");
    puts("  batch filename.txt     - multiple commands from file");
    puts("  help                   - full command instructions");
    puts("  exit                   - finish");
}

int main(int argc, char **argv)
{
    if (argc > 1)
    {
        /* In command mode the banner goes to stderr, preserving
           machine-readable stdout of legacy commands. */
        fprintf(stderr, "Discrete Mathematics lab 4 | ready | task %s\n", argv[1]);
        if (strcmp(argv[1], "batch") == 0 && argc == 3)
        {
            return run_batch(argv[2]);
        }
        return run_command(argc, argv);
    }

    print_banner();
    char line[2048];

    while (1)
    {
        printf("\nEnter command > ");
        fflush(stdout);

        if (fgets(line, sizeof(line), stdin) == NULL)
        {
            putchar('\n');
            break;
        }

        if (strcmp(line, "exit\n") == 0 || strcmp(line, "exit") == 0 ||
            strcmp(line, "0\n") == 0)
        {
            break;
        }

        if (strncmp(line, "batch ", 6) == 0)
        {
            char *filename = line + 6;
            filename[strcspn(filename, "\r\n")] = '\0';
            run_batch(filename);
            continue;
        }

        execute_text_line(line);
    }

    puts("Finished.");
    return 0;
}
