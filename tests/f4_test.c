/* Check the defining Gröbner-basis properties using the input format
 * documented in tests/buchberger_test.c. */
#include <stdio.h>
#include <stdlib.h>

#include <compalg/types.h>
#include <compalg/polynomial.h>
#include <compalg/parser.h>
#include <compalg/f4.h>

static void free_basis(Polynomial *g, size_t n)
{
    size_t i;

    for (i = 0; i < n; ++i)
        Polynomial_free(g + i);
    free(g);
}

static int reduces_to_zero(const Polynomial *p, const Polynomial *g,
        size_t ng)
{
    Polynomial r;
    int result;

    if (!ng)
        return Polynomial_is_zero(p);
    Polynomial_init(&r, p->ring, 0);
    Polynomial_div(NULL, &r, g, p, ng, 1);
    result = Polynomial_is_zero(&r);
    Polynomial_free(&r);
    return result;
}

int main(void)
{
    PolynomialRing ring;
    Polynomial *gen, *computed, s;
    unsigned long input_size;
    size_t i, j, n, ncomputed;

    PolyRing_read(&ring);
    if (scanf("%lu", &input_size) != 1) {
        fprintf(stderr, "f4_test: expected generator count\n");
        PolyRing_free(&ring);
        return 1;
    }
    n = input_size;
    gen = malloc((n ? n : 1) * sizeof(Polynomial));
    for (i = 0; i < n; ++i)
        Polynomial_read(gen + i, &ring);

    ncomputed = f4(&computed, gen, n);
    for (i = 0; i < n; ++i) {
        if (!reduces_to_zero(gen + i, computed, ncomputed)) {
            fprintf(stderr, "f4_test: a generator does not reduce to zero\n");
            return 1;
        }
    }

    /* Buchberger's criterion independently checks the computed basis. */
    Polynomial_init(&s, &ring, 0);
    for (i = 0; i < ncomputed; ++i) {
        if (computed[i].coeffs[0] != 1) {
            fprintf(stderr, "f4_test: an output polynomial is not monic\n");
            return 1;
        }
        for (j = 0; j < i; ++j) {
            Polynomial_S(&s, computed + i, computed + j);
            if (!reduces_to_zero(&s, computed, ncomputed)) {
                fprintf(stderr, "f4_test: an S-polynomial has nonzero remainder\n");
                return 1;
            }
        }
    }
    Polynomial_free(&s);

    printf("f4 test passed: %lu computed elements\n",
            (unsigned long)ncomputed);
    free_basis(computed, ncomputed);
    free_basis(gen, n);
    PolyRing_free(&ring);
    return 0;
}
