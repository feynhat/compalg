#ifndef PARSER_H
#define PARSER_H

#include <compalg/types.h>
#include <compalg/polynomial.h>

void PolyRing_read(PolynomialRing *);
void Polynomial_read(Polynomial *, const PolynomialRing *);

#endif
