#include <stdio.h>
#include <stdlib.h>

#include <compalg/types.h>
#include <compalg/polynomial.h>
#include <compalg/monomial.h>

#define N_TRIALS    100
#define MAXNVARS    10
#define MAXNTERMS   50
#define MAXDEG      10

static const unsigned PRIMES[] = {2, 3, 5, 7, 11, 37, 101, 103, 1733, 3329, 78467, 78569, 8380417};
static const MonomialOrder MO[] = {MO_lex, MO_glex, MO_grevlex};
static const char *M2_ORDER[] = {"Lex", "GLex", "GRevLex"};

int main(void)
{
    PolynomialRing R;
    Polynomial f, g, s;
    Monomial m;
    size_t i, j, k, p, nvars, mo, nterms;

    printf("Spoly = (f, g) -> (\n"
            "    m1 := leadMonomial f; m2 := leadMonomial g; m := lcm(m1, m2);\n"
            "    (m * f)//(leadTerm f) - (m * g)//(leadTerm g) \n"
            ");\n");

    srand(42);


    for (p = 0; p < sizeof(PRIMES)/sizeof(unsigned); ++p) {
        printf("print(\"********************************************\");\n");
        printf("print(\"Mod Prime %d\");\n", PRIMES[p]);
        printf("print(\"********************************************\");\n");
        for (nvars = 1; nvars <= MAXNVARS; ++nvars) {
            Monomial_init(&m, nvars);
            for (mo = 0; mo < 3; ++mo) {
                PolyRing_init(&R, PRIMES[p], nvars, MO[mo]);
                Polynomial_init(&f, &R, MAXNTERMS);
                Polynomial_init(&g, &R, MAXNTERMS);
                Polynomial_init(&s, &R, 2 * MAXNTERMS);


                printf("R = ZZ/%u[", PRIMES[p]);
                for (k = 0; k < nvars; ++k) {
                    printf("%s, ", R.vars[k]);
                }
                printf("MonomialOrder => %s];\n", M2_ORDER[mo]);

                for (i = 0; i < N_TRIALS; ++i) {
                    printf("-- Test %d\n", i);
                    nterms = rand() % MAXNTERMS + 1;
                    for (j = 0; j < nterms; ++j) {
                        for (k = 0; k < nvars; ++k) {
                            m.expts[k] = rand() % MAXDEG;
                        }
                        Polynomial_add_monomial(&f, &m, rand());
                    }
                    printf("polyf = 1_R * (");
                    Polynomial_print(&f);
                    printf(");\n");

                    nterms = rand() % MAXNTERMS + 1;
                    for (j = 0; j < nterms; ++j) {
                        for (k = 0; k < nvars; ++k) {
                            m.expts[k] = rand() % MAXDEG;
                        }
                        Polynomial_add_monomial(&g, &m, rand());
                    }

                    if (Polynomial_is_zero(&f) || Polynomial_is_zero(&g)) {
                        continue;
                    }
                    printf("polyg = 1_R * (");
                    Polynomial_print(&g);
                    printf(");\n");

                    Polynomial_S(&s, &f, &g);

                    printf("polys = 1_R * (");
                    Polynomial_print(&s);
                    printf(");\n");

                    printf("if Spoly(polyf, polyg) != polys then ( \
                        print \"failure, test %d\"; \
                            print R; \
                            print (polyf, polyg, polys, Spoly(polyf, polyg)); \
                          );\n", i);
                    Polynomial_zero(&f);
                    Polynomial_zero(&g);
                    Polynomial_zero(&s);
                }
                Polynomial_free(&f);
                Polynomial_free(&g);
                Polynomial_free(&s);
                PolyRing_free(&R);
            }
            Monomial_free(&m);
        }
    }

    return 0;
}
