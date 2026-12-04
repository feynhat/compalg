#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include <compalg/types.h>
#include <compalg/polynomial.h>
#include <compalg/parser.h>
#include <compalg/f4.h>
#include <compalg/gb_reduce.h>

int main(void)
{
    PolynomialRing R;
    Polynomial *gen, *g;
    unsigned long k;
    size_t i, ng;
    clock_t start, end;

    PolyRing_read(&R);
    if (scanf("%lu", &k) != 1) {
        fprintf(stderr, "f4_gb_test: expected the number of generators\n");
        PolyRing_free(&R);
        return 1;
    }

    /* f4 ignores zero generators itself. */
    gen = malloc((k ? k : 1) * sizeof(Polynomial));
    for (i = 0; i < k; ++i)
        Polynomial_read(gen + i, &R);

    start = clock();
    ng = f4(&g, gen, k);
    ng = reduce_basis(g, ng);
    end = clock();

    printf("Reduced Groebner basis (%lu elements):\n", (unsigned long)ng);
    for (i = 0; i < ng; ++i) {
        printf("  ");
        Polynomial_print(g + i);
        printf("\n");
    }
    printf("Time: %.3f s\n", (double)(end - start) / CLOCKS_PER_SEC);

    for (i = 0; i < ng; ++i)
        Polynomial_free(g + i);
    free(g);
    for (i = 0; i < k; ++i)
        Polynomial_free(gen + i);
    free(gen);
    PolyRing_free(&R);

    return 0;
}
