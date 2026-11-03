#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <compalg/unipoly.h>

#define N_TRIALS 50
#define DEG 1300

unsigned PRIMES[] = {2, 3, 5, 7, 11, 37, 101, 103, 1733, 78467, 78569};

int main(void)
{
    UniPolyRing R = {2, 'x'};
    Poly f, g, h;
    int i, j, p;
    time_t start, end;
    double delta;

    srand(42);

    Poly_init(&f, DEG, &R);
    Poly_init(&g, DEG, &R);
    Poly_init(&h, DEG, &R);

    start = clock();
    for (p = 0; p < sizeof(PRIMES)/sizeof(unsigned); ++p) {
        R.mod = PRIMES[p];
        R.var = 'x';

        f.ring = &R;
        g.ring = &R;
        h.ring = &R;

        printf("print(\"--------------------------------------------\");");
        printf("print(\"-- Mod Prime %d --\");", PRIMES[p]);
        printf("print(\"--------------------------------------------\");");


        printf("ZZ/%d[x]\n", R.mod);
        for (i = 0; i < N_TRIALS; ++i) {
            for (j = 0; j <= DEG; ++j) {
                f.coeffs[j] = rand() % R.mod;
                g.coeffs[j] = rand() % R.mod;
                Poly_deg(&f);
                Poly_deg(&g);
            }
            Poly_gcd(&h, &f, &g);
            printf("-- Test %d\n", i);
            printf("f = ");
            Poly_print(&f);
            printf(";\n");
            printf("g = ");
            Poly_print(&g);
            printf(";\n");
            printf("h = ");
            Poly_print(&h);
            printf(";\n");
            printf("if (h != gcd(f, g)) then ( \
                        print \"failure\"; \
                        print(\"Test %d: \"); \
                        print (f, g); \
                        print (\"Expected: \", gcd(f, g)); \
                        print (\"Got: \", h); \
                        );\n", i);
        }
    }
    end = clock();

    delta = (end - start)/CLOCKS_PER_SEC;

    fprintf(stderr, "%1.7f ms", 1e3 * delta);

    Poly_free(&f);
    Poly_free(&g);
    Poly_free(&h);

    return 0;
}
