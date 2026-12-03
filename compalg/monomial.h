#ifndef MONOMIAL_H

#define MONOMIAL_H

#include <compalg/types.h>

#include <stdio.h>

void Monomial_init(Monomial *, size_t);
void Monomial_free(Monomial *);

int Monomial_eq(const Monomial *, const Monomial *);

int Monomial_divides(const Monomial *, const Monomial *);
void Monomial_div(Monomial *, const Monomial *, const Monomial *);

size_t Monomial_deg(const Monomial *);

int MO_lex(const Monomial *, const Monomial *);
int MO_glex(const Monomial *, const Monomial *);
int MO_grevlex(const Monomial *, const Monomial *);

void Monomial_lcm(Monomial *, const Monomial *, const Monomial *);

void Monomial_print(const Monomial *);

#endif
