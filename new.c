#include <stdio.h>

#include <compalg/unipoly.h>

int main(void)
{
    UniPolyRing R = {3329, 'x'};
    Poly f, g, h;
   
    Poly_init(&f, 12, &R);
    Poly_init(&g, 6, &R);
    Poly_init(&h, 12, &R);

    f.coeffs[0] = -1;
    f.coeffs[12] = 1;

    g.coeffs[0] = -1;
    g.coeffs[6] = 1;

    Poly_gcd(&h, &f, &g);

    Poly_print(&h);

    Poly_free(&f);
    Poly_free(&g);
    Poly_free(&h);
    return 0;
}

