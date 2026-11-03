#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include <compalg/unipoly.h>

#define N_TRIALS 100
#define MAXDEG 1300

static const unsigned PRIMES[] = {2, 3, 5, 7, 11, 37, 101, 103, 1733, 3329, 78467, 78569, 8380417};

int main(void)
{
    UniPolyRing R = {2, 'x'};
    Poly f, g, q, r;
    size_t i, j, p;
    int deg1, deg2;

    srand((unsigned)time(NULL));

    Poly_init(&f, MAXDEG, &R);
    Poly_init(&g, MAXDEG, &R);
    Poly_init(&q, MAXDEG, &R);
    Poly_init(&r, MAXDEG, &R);

    for (p = 0; p < sizeof(PRIMES)/sizeof(unsigned); ++p) {
        R.mod = PRIMES[p];
        R.var = 'x';

        f.ring = &R;
        g.ring = &R;
        q.ring = &R;
        r.ring = &R;

        printf("print(\"********************************************\");");
        printf("print(\"Mod Prime %d\");", PRIMES[p]);
        printf("print(\"********************************************\");");

        printf("R = ZZ/%d[x]\n", R.mod);
        for (i = 0; i < N_TRIALS; ++i) {
            deg1 = rand() % MAXDEG;
            for (j = 0; j <= deg1; ++j) {
                f.coeffs[j] = rand() % R.mod;
            }
            if (rand() % 3)
                deg2 = rand() % (1 + deg1);
            else
                deg2 = rand() % MAXDEG;
            for (j = 0; j <= deg2; ++j) {
                g.coeffs[j] = rand() % R.mod;
            }
            if (!g.coeffs[deg2])
                g.coeffs[deg2] = 1;
            /*fprintf(stderr, "deg f: %d, deg g: %d\n", deg1, deg2);*/
            Poly_deg(&f);
            Poly_deg(&g);
            Poly_div(&q, &r, &f, &g);
            printf("f = ");
            Poly_print(&f);
            printf(";\n");
            printf("g = ");
            Poly_print(&g);
            printf(";\n");
            printf("q = ");
            Poly_print(&q);
            printf(";\n");
            printf("r = ");
            Poly_print(&r);
            printf(";\n");
            /*printf("print(\"Test %d: \");\
                        print (degree f, degree g);\
                        print (f == g*q + r);\
                        \n", i);*/
            printf("if (f != q*g + r or (r != 0 and first degree (1_R * r) >= first degree (1_R * g))) then (\
                        print \"failure\";\
                        print(\"Test %d: \");\
                        print (f, g, q, r);\
                        );\n", i);
            Poly_zero(&f);
            Poly_zero(&g);
        }
    }

    Poly_free(&f);
    Poly_free(&g);
    Poly_free(&q);
    Poly_free(&r);

    return 0;
}
