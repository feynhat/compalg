#include <stdio.h>
#include <compalg/types.h>
#include <compalg/unipoly.h>

int main(void)
{
    UniPolyRing R;
    Poly a, b, c;

    UniPolyRing_init(&R, 2, 'x');
    Poly_init(&a, 2, &R);
    Poly_init(&b, 1, &R);
    Poly_init(&c, 1, &R);

    a->coeffs[2] = 1;
    b->coeffs[0] = 1;
    b->coeffs[1] = 1;
    Poly_add(&c, &a, &b);

    Poly_print(&c);

    return 0;
}
