#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include <compalg/polynomial.h>

#define N_TRIALS 1000
#define MAXTERMS 60
#define MAXNVARS 10
#define MAXDEG 10

static const unsigned PRIMES[] = {2, 3, 5, 7, 11, 37, 101, 103, 1733, 3329,
    78467, 78569, 8380417};
static const MonomialOrder MO[] = {MO_lex, MO_glex, MO_grevlex};
static const char *M2_ORDER[] = {"Lex", "GLex", "GRevLex"};

int main(void)
{
    PolynomialRing R;
    size_t p, i, j, k, nvars, nterms, mo;
    Polynomial f;
    Monomial m, m1;
    ZZ coeffs[MAXTERMS];
    unsigned expts[MAXTERMS * MAXNVARS];

    srand(42);

    for (p = 0; p < sizeof(PRIMES)/sizeof(unsigned); ++p) {
        printf("print(\"Mod prime %u\")", PRIMES[p]);
        for (i = 0; i < N_TRIALS; ++i) {
            printf("-- Test %d:\n", i);
            nvars = rand() % MAXNVARS + 1;
            nterms = rand() % MAXTERMS + 1;
            printf("-- Number of variables: %d, Number of terms: %d\n", nvars,
                    nterms);

            Monomial_init(&m, nvars);
            Monomial_init(&m1, nvars);

            for (j = 0; j < nterms; ++j) {
                coeffs[j] = rand();
                for (k = 0; k < nvars; ++k) {
                    expts[j * nvars + k] = rand() % MAXDEG;
                }
            }

            for (mo = 0; mo < 3; ++mo) {
                PolyRing_init(&R, PRIMES[p], nvars, MO[mo]);
                Polynomial_init(&f, &R, 0);

                for (j = 0; j < nterms; ++j) {
                    m1.nvars = nvars;
                    for (k = 0; k < nvars; ++k) {
                        m1.expts[k] = expts[j * nvars + k];
                    }
                    Polynomial_add_monomial(&f, &m1, coeffs[j]);
                }

                if (Polynomial_is_zero(&f)) {
                    Polynomial_free(&f);
                    PolyRing_free(&R);
                    continue;
                }

                Polynomial_in(&m, &f);

                printf("R = ZZ/%u[", R.mod);
                for (k = 0; k < nvars; ++k) {
                    printf("%s, ", R.vars[k]);
                }
                printf("MonomialOrder => %s];\n", M2_ORDER[mo]);
                printf("polyf = 1_R * ("); Polynomial_print(&f); printf(");\n");
                printf("lm = 1_R * (");
                for (k = 0; k < nvars; ++k) {
                    if (k)
                        printf("*");
                    printf("(%s)^%u", f.ring->vars[k], m.expts[k]);
                }
                printf(");\n");
                printf("if polyf != 0 and leadMonomial polyf != lm then (print \"failure: test %zu order %zu\";\nprint (polyf, lm););\n", i, mo);

                Polynomial_free(&f);
                PolyRing_free(&R);
            }

            Monomial_free(&m);
            Monomial_free(&m1);
        }
    }
    return 0;
}
