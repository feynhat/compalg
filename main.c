#include <stdio.h>

#include <compalg/types.h>
#include <compalg/monomial.h>
#include <compalg/polynomial.h>

int main(void)
{
    PolynomialRing R;
    Polynomial p;
    Monomial m, m1, m2;
    QQ q;
    unsigned z[] = {0, 0, 0}, z1[] = {1, 0, 1}, z2[] = {0, 2, 0};
    /*char *vars[] = {"x", "y", "z"};*/

    PolyRing_init(&R, 7, 3, MO_grevlex);
    PolyRing_print(&R);
    printf("\n");


    Polynomial_init(&p, &R, 0);

    Monomial_init(&m, 3);
    Monomial_init(&m1, 3);
    m1.expts[0] = 1;
    m1.expts[2] = 1;
    Monomial_init(&m2, 3);
    m2.expts[1] = 2;

    Polynomial_add_monomial(&p, &m1, 1);
    Polynomial_add_monomial(&p, &m2, -1);

    Polynomial_print(&p);
    printf("\n");

    

    Polynomial_in(&m, &p);
    Monomial_print(&m);

    Monomial_free(&m);
    Monomial_free(&m1);
    Monomial_free(&m2);
    Polynomial_free(&p);
    PolyRing_free(&R);

    return 0;
}
