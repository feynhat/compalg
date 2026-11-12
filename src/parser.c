#include <compalg/parser.h>
#include <compalg/monomial.h>
#include <compalg/polynomial.h>

static const MonomialOrder MO[] = {MO_lex, MO_glex, MO_grevlex};

void PolyRing_read(PolynomialRing *R)
{
    unsigned mod;
    size_t nvars, mo;

    scanf("%u %lu %lu", &mod, &nvars, &mo);
    PolyRing_init(R, mod, nvars, MO[mo]);
}

void Polynomial_read(Polynomial *p, const PolynomialRing *R)
{
    size_t nterms, i, j;
    Monomial m;
    ZZ coeff;

    scanf("%lu", &nterms);

    Polynomial_init(p, R, nterms);

    for (i = 0; i < nterms; ++i) {
        scanf("%ld", &coeff);
        Monomial_init(&m, R->nvars);
        for (j = 0; j < R->nvars; ++j) {
            scanf("%u", m.expts + j);
        }
        Polynomial_add_monomial(p, &m, coeff);
        Monomial_free(&m);
    }
}
