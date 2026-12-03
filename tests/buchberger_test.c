/*
 * Test driver for buchberger and red_buchberger (src/buchberger.c).
 *
 * Reads one ideal from stdin.  The ring and the generators use the formats of
 * PolyRing_read and Polynomial_read, with the number of generators in between:
 *
 *     mod nvars order          order: 0 = Lex, 1 = GLex, 2 = GRevLex
 *     k                        number of generators
 *     nterms                   for each generator: its number of terms, then
 *     c e_0 ... e_{nvars-1}    a coefficient and nvars exponents per term
 *
 * Example inputs are in tests/buchberger/, and tests/buchberger/examples.m2
 * computes the same Groebner bases in Macaulay2.  The reduced basis is printed
 * sorted by leading monomial, smallest first, which is the order Macaulay2
 * uses, so the two outputs can be compared line by line.
 *
 * Build and run from the project root:
 *     gcc -std=c89 -Wall -Wextra -pedantic-errors -g -I. \
 *         -o tests/buchberger_test tests/buchberger_test.c \
 *         src/buchberger.c src/polynomial.c src/monomial.c src/parser.c \
 *         src/nt.c src/utility.c -lm
 *     tests/buchberger_test < tests/buchberger/twisted_cubic_lex.in
 */
#include <stdio.h>
#include <stdlib.h>

#include <compalg/types.h>
#include <compalg/monomial.h>
#include <compalg/polynomial.h>
#include <compalg/parser.h>
#include <compalg/buchberger.h>

/* Sorts g[0..n-1] by leading monomial, smallest first.  No g[i] may be 0. */
static void sort_by_lm(Polynomial *g, size_t n)
{
    size_t i, j;
    Polynomial tmp;
    Monomial a, b;
    MonomialOrder mo;

    if (!n)
        return;

    mo = g->ring->monomial_order;
    Monomial_init(&a, g->ring->nvars);
    Monomial_init(&b, g->ring->nvars);
    for (i = 1; i < n; ++i) {
        tmp = g[i];
        Polynomial_in(&a, &tmp);
        j = i;
        while (j > 0) {
            Polynomial_in(&b, g + j - 1);
            if (mo(&b, &a) <= 0)
                break;
            g[j] = g[j - 1];
            --j;
        }
        g[j] = tmp;
    }
    Monomial_free(&a);
    Monomial_free(&b);
}

static void print_basis(const char *title, const Polynomial *g, size_t n)
{
    size_t i;

    printf("%s (%lu elements):\n", title, (unsigned long)n);
    for (i = 0; i < n; ++i) {
        printf("  ");
        Polynomial_print(g + i);
        printf("\n");
    }
}

static void free_basis(Polynomial *g, size_t n)
{
    size_t i;

    for (i = 0; i < n; ++i)
        Polynomial_free(g + i);
    free(g);
}

int main(void)
{
    PolynomialRing R;
    Polynomial *gen, *nonzero, *g;
    unsigned long k;
    size_t i, n, nnonzero = 0;

    PolyRing_read(&R);
    if (scanf("%lu", &k) != 1) {
        fprintf(stderr, "buchberger_test: expected the number of generators "
                "after the ring line\n");
        PolyRing_free(&R);
        return 1;
    }

    gen = malloc((k ? k : 1) * sizeof(Polynomial));
    nonzero = malloc((k ? k : 1) * sizeof(Polynomial));
    for (i = 0; i < k; ++i) {
        Polynomial_read(gen + i, &R);
        /* buchberger needs every generator to have a leading term;
         * red_buchberger drops zeros itself and gets all of gen. */
        if (!Polynomial_is_zero(gen + i))
            nonzero[nnonzero++] = gen[i];
    }

    printf("Polynomial ring: ");
    PolyRing_print(&R);
    printf("\n");
    print_basis("Generators", gen, k);

    n = buchberger(&g, nonzero, nnonzero);
    print_basis("Groebner basis from buchberger", g, n);
    free_basis(g, n);

    n = red_buchberger(&g, gen, k);
    sort_by_lm(g, n);
    print_basis("Reduced Groebner basis", g, n);
    free_basis(g, n);

    /* nonzero holds shallow copies of elements of gen */
    free(nonzero);
    free_basis(gen, k);
    PolyRing_free(&R);

    return 0;
}
