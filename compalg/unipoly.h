#ifndef UNIPOLY_H

#define UNIPOLY_H

#include <compalg/types.h>

/*
 * UniPolyRing has fixed size members so needs no allocation
void UniPolyRing_init(UniPolyRing *, unsigned, char);
void UniPolyRing_free(UniPolyRing *);
*/

void Poly_init(Poly *, int, const UniPolyRing *);
void Poly_copy(Poly *, const Poly *);
void Poly_free(Poly *);

int Poly_eq(Poly *, Poly *);
int Poly_deg(Poly *);

void Poly_scale(Poly *, ZZ, const Poly *);
void Poly_neg(Poly *, const Poly *);
void Poly_zero(Poly *);

void Poly_add(Poly *, const Poly *, const Poly *);
void Poly_sub(Poly *, const Poly *, const Poly *);
void Poly_mul(Poly *, const Poly *, const Poly *);
void Poly_div(Poly *, Poly *, const Poly *, const Poly *);

void Poly_gcd(Poly *, const Poly *, const Poly *);
void Poly_xgcd(Poly *, Poly *, const Poly *, const Poly *);

void Poly_sylvester(ZZMat *,const Poly *, const Poly *);
ZZ Poly_resultant(const Poly *, const Poly *);

void Poly_derivative(Poly *, const Poly *);

void Poly_print(const Poly *);

#endif

