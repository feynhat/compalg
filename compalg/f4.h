#ifndef F4_H

#define F4_H

#include <compalg/types.h>
#include <compalg/polynomial.h>
#include <compalg/nt.h>

/* Compute a Groebner basis using Faugere's F4 algorithm.  On return, *gb is
 * a malloc'd array owned by the caller, and the return value is its length.
 * Polynomial_free each element before freeing the array.  Zero generators are
 * ignored; an empty result is represented by *gb == NULL and length zero. */
size_t f4(Polynomial **, const Polynomial *, size_t);

#endif
