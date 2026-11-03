#include <stdio.h>

#include <compalg/polynomial.h>
#include <compalg/monomial.h>

int main(void)
{
    PolynomialRing R;
    Polynomial f;
    Monomial m1, m2, m3, m;
    MonomialOrder MO[] = {MO_lex, MO_glex, MO_grevlex};
    int mo;

    Monomial_init(&m, 3);

    Monomial_init(&m1, 3);
    m1.expts[0] = 2;
    m1.expts[1] = 4;
    m1.expts[2] = 1;

    Monomial_init(&m2, 3);
    m2.expts[0] = 1;
    m2.expts[1] = 6;
    m2.expts[2] = 0;

    Monomial_init(&m3, 3);
    m3.expts[0] = 2;
    m3.expts[1] = 2;
    m3.expts[2] = 0;

    for (mo = 0; mo < 3; ++mo) {
        PolyRing_init(&R, 19, 3, MO[mo]);

        Polynomial_init(&f, &R, 0);

        Polynomial_add_monomial(&f, &m1, 7);
        Polynomial_add_monomial(&f, &m2, -2);
        Polynomial_add_monomial(&f, &m3, 1);

        PolyRing_print(&R);
        printf("\n");
        Polynomial_print(&f);
        printf("\n");
        Polynomial_in(&m, &f);
        Monomial_print(&m);
        printf("\n");
        PolyRing_free(&R);
        Polynomial_free(&f);
    }
    Monomial_free(&m);
    Monomial_free(&m1);
    Monomial_free(&m2);
    Monomial_free(&m3);

    return 0;
}

