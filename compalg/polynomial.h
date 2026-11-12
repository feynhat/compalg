#ifndef POLYNOMIAL_H
#define POLYNOMIAL_H

#include <compalg/types.h>
#include <compalg/monomial.h>

#include <stdlib.h>

void PolyRing_init(PolynomialRing *, unsigned, size_t, MonomialOrder);
void PolyRing_free(PolynomialRing *);
void PolyRing_print(const PolynomialRing *);

void Polynomial_init(Polynomial *, const PolynomialRing *, size_t);
void Polynomial_free(Polynomial *);
void Polynomial_realloc(Polynomial *, size_t);
void Polynomial_copy(Polynomial *, const Polynomial *);

int Polynomial_is_zero(const Polynomial *);
void Polynomial_zero(Polynomial *);

void Polynomial_scale(Polynomial *, ZZ, const Polynomial *);
void Polynomial_shift(Polynomial *, const Monomial *, const Polynomial *);

void Polynomial_monomial(Monomial *, const Polynomial *, size_t);
void Polynomial_in(Monomial *, const Polynomial *);
void Polynomial_add_monomial(Polynomial *, const Monomial *, ZZ);

void Polynomial_add(Polynomial *, const Polynomial *, const Polynomial *);
void Polynomial_sub(Polynomial *, const Polynomial *, const Polynomial *);
void Polynomial_mul(Polynomial *, const Polynomial *, const Polynomial *);
void Polynomial_div(Polynomial *, Polynomial *,
        const Polynomial *, const Polynomial *, size_t, int);

void Polynomial_S(Polynomial *, const Polynomial *, const Polynomial *);

void Polynomial_print(const Polynomial *);

#endif
