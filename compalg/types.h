#ifndef TYPES_H

#define TYPES_H

#include <stdlib.h>

typedef long ZZ;
typedef double RR;

typedef struct {
    ZZ numer, denom;
} QQ;

typedef unsigned char byte;

typedef struct {
    size_t nrows;
    size_t ncols;
    QQ *entries;
} QQMat;

/* Matrix over Z; entries are interpreted modulo some p by the caller */
typedef struct {
    size_t nrows;
    size_t ncols;
    ZZ *entries;
} ZZMat;

typedef struct {
    size_t nrows;
    size_t ncols;
    RR *entries;
} FMat;

typedef struct {
    size_t nvars;
    unsigned *expts;
} Monomial;

typedef int (*MonomialOrder)(const Monomial *, const Monomial *); 

typedef struct {
    size_t nvars;
    char **vars;
    unsigned mod;
    MonomialOrder monomial_order;
} PolynomialRing;

typedef struct {
    const PolynomialRing *ring;
    size_t cap;
    size_t nterms;
    unsigned *expts;
    ZZ *coeffs;
} Polynomial;

typedef struct {
    unsigned mod;
    char var;
} UniPolyRing;

typedef struct {
    const UniPolyRing *ring;
    int deg;
    size_t cap;
    ZZ *coeffs;
} Poly;

typedef struct {
    const UniPolyRing *ring;
    int deg;
    QQ *coeffs;
} QQPoly;

/*
typedef struct {
    size_t dim;
    size_t npoints;
    QQ **points;
} VPolytope;

typedef struct {
    size_t dim;
    size_t nineq;
    QQMat *ineq;
} HPolytope;
*/

#endif
