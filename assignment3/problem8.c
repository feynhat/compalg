#include <stdio.h>
#include <compalg/buchberger.h>
#include <compalg/parser.h>

int main(void)
{
    PolynomialRing R;
    Polynomial p[2], *g;
    size_t i, n;

    PolyRing_read(&R);
    Polynomial_read(p, &R);
    Polynomial_read(p+1, &R);

    n = buchberger(&g, p, 2);

    /* print */
    printf("Polynomial ring: ");
    PolyRing_print(&R);
    printf("\n");

    printf("p = ");
    Polynomial_print(p);
    printf("\n");
    printf("q = ");
    Polynomial_print(p + 1);
    printf("\n");
    printf("Groebner basis: \n");
    for (i = 0; i < n; ++i) {
        Polynomial_print(g + i);
        printf("\n");
    }
    
    /* cleanup */
    PolyRing_free(&R);
    Polynomial_free(p);
    Polynomial_free(p+1);
    for (i = 0; i < n; ++i) {
        Polynomial_free(g + i);
    }
    free(g);

    return 0;
}

