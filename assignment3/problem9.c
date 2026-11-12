#include <stdio.h>
#include <stdlib.h>
#include <compalg/buchberger.h>
#include <compalg/parser.h>

int main(int argc, char **argv)
{
    PolynomialRing R;
    Polynomial p[3];
    MonomialOrder MO[] = {MO_lex, MO_glex, MO_grevlex};
    size_t i, mod, nvars, mo, n;

    if (argc != 5) {
        fprintf(stderr, "usage: problem9 <mod> <nvars> <monomial_order> <number-of-polynomials>\n");
        return 1;
    }
    mod = atoi(argv[1]);
    nvars = atoi(argv[2]);
    mo = atoi(argv[3]);
    n = atoi(argv[4]);

    if (mo > 2 || n > 3) {
        fprintf(stderr, "monomial_order must be 0..2 and number-of-polynomials at most 3\n");
        return 1;
    }

    PolyRing_init(&R, mod, nvars, MO[mo]);

    PolyRing_print(&R);
    printf("\n");
    for (i = 0; i < n; ++i) {
        Polynomial_read(p+i, &R);
        Polynomial_print(p + i);
        printf("\n");
    }

    for (i = 0; i < n; ++i) {
        Polynomial_free(p + i);
    }
    PolyRing_free(&R);

    return 0;
}

