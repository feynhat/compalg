#include <compalg/types.h>
#include <compalg/unipoly.h>

#include <stdio.h>

int main(void)
{
    UniPolyRing R = {7, 'x'};
    Poly f, g, h;

    Poly_init(&f, 6, &R);
    Poly_init(&g, 12, &R);
    Poly_init(&h, 6, &R); /* the gcd can be of degree at most 6 */

    /* f = x^6 - 1 */
    f.coeffs[6] = 1;
    f.coeffs[0] = -1;

    /* g = x^12 - 1 */
    g.coeffs[12] = 1;
    g.coeffs[0] = -1;

    Poly_gcd(&h, &f, &g);
    Poly_print(&h);
    printf("\n");

    Poly_free(&f);
    Poly_free(&g);
    Poly_free(&h);

    return 0;
}

