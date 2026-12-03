#ifndef BUCHBERGER_H

#define BUCHBERGER_H

#include <stdlib.h>
#include <compalg/types.h>
#include <compalg/polynomial.h>

size_t buchberger(Polynomial **, const Polynomial *, size_t);
size_t red_buchberger(Polynomial **, const Polynomial *, size_t);

#endif
