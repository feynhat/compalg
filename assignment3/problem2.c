#include <stdio.h>

#include <compalg/types.h>
#include <compalg/unipoly.h>

int main(void)
{
    UniPolyRing R = {7, 'x'};
    Poly f, g;

    /* f(x) = 1 + x + ... + x^5 */
    Poly_init(&f, 5, &R);
    f.coeffs[0] = f.coeffs[1] = f.coeffs[2] =
    f.coeffs[3] = f.coeffs[4] = f.coeffs[5] = 1;
    
    /* g(x) = 1 + x + ... + x^7 */
    Poly_init(&g, 7, &R);
    g.coeffs[0] = g.coeffs[1] = g.coeffs[2] = g.coeffs[3] =
    g.coeffs[4] = g.coeffs[5] = g.coeffs[6] = g.coeffs[7] = 1;

    printf("Resultant: %ld\n", Poly_resultant(&f, &g));

    Poly_free(&f);
    Poly_free(&g);

    return 0;
}

