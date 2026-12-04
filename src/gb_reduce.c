#include <compalg/gb_reduce.h>
#include <compalg/types.h>
#include <compalg/polynomial.h>
#include <compalg/nt.h>

/* Return nonzero exactly when the leading monomial of p divides that of q. */
static int lm_divides(const Polynomial *p, const Polynomial *q)
{
    size_t i, nvars = p->ring->nvars;

    for (i = 0; i < nvars; ++i) {
        if (p->expts[i] > q->expts[i])
            return 0;
    }
    return 1;
}

/*
 * Turns the Groebner basis g[0..n-1] into the reduced Groebner basis of the
 * same ideal, in place, and returns its length.  Every g[i] must be nonzero.
 *
 * The reduced basis is stored in g[0..size-1], where size is the return value.
 * Dropped elements are freed and the array is not reallocated, so the caller
 * Polynomial_frees g[0..size-1] and then frees g as before.
 */
size_t reduce_basis(Polynomial *g, size_t n)
{
    size_t i, j, size = n;
    int redundant;
    Polynomial r, tmp;

    if (!n)
        return 0;

    /* Make the basis minimal.  Remove elements one at a time so that equal
     * leading monomials do not cause every copy to be discarded. */
    i = 0;
    while (i < size) {
        redundant = 0;
        for (j = 0; j < size; ++j) {
            if (i != j && lm_divides(g + j, g + i)) {
                redundant = 1;
                break;
            }
        }
        if (redundant) {
            Polynomial_free(g + i);
            --size;
            if (i < size)
                g[i] = g[size];
        } else {
            ++i;
        }
    }

    /* Reduce every element modulo all the others and make it monic.  Moving
     * the dividend to the end lets Polynomial_div use one contiguous array
     * excluding it.  Its leading monomial is preserved because the basis is
     * already minimal. */
    Polynomial_init(&r, g->ring, 0);
    for (i = 0; i < size; ++i) {
        tmp = g[i];
        g[i] = g[size - 1];
        g[size - 1] = tmp;

        Polynomial_div(NULL, &r, g, g + size - 1, size - 1, 1);
        Polynomial_free(g + size - 1);
        g[size - 1] = r;
        Polynomial_init(&r, g->ring, 0);
        Polynomial_scale(g + size - 1,
                mod_inv(g[size - 1].coeffs[0], g->ring->mod),
                g + size - 1);

        tmp = g[i];
        g[i] = g[size - 1];
        g[size - 1] = tmp;
    }
    Polynomial_free(&r);

    return size;
}
