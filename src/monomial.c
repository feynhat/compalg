#include <compalg/monomial.h>
#include <compalg/types.h>

#include <stdio.h>

void Monomial_init(Monomial *mon, size_t nvars)
{
    size_t i;

    mon->nvars = nvars;
    mon->expts = (unsigned *) malloc(sizeof(unsigned) * nvars);
    for (i = 0; i < mon->nvars; ++i) {
        mon->expts[i] = 0;
    }
}

void Monomial_free(Monomial *mon)
{
    free(mon->expts);
}

void Monomial_print(const Monomial *mon)
{
    size_t i;

    printf("(");
    for (i = 0; i < mon->nvars; ++i) {
            if (i)
                printf(",");
            printf(" %u ", mon->expts[i]);
    }
    printf(")");
}

int Monomial_eq(const Monomial *m, const Monomial *n)
{
    size_t i;

    for (i = 0; i < m->nvars; ++i) {
        if (m->expts[i] != n->expts[i])
            return 0;
    }
    return 1;
}

int Monomial_divides(const Monomial *m, const Monomial *n)
{
    size_t i;

    if (m->nvars != n->nvars) {
        /* error */
        return -1;
    }

    for (i = 0; i < m->nvars; ++i) {
        if (m->expts[i] > n->expts[i])
            return 0;
    }
    return 1;
}

void Monomial_div(Monomial *d, const Monomial *m, const Monomial *n)
{
    size_t i;

    if (m->nvars != n->nvars) {
        /* error */
        return;
    }
    if (!Monomial_divides(m, n)) {
        /* error */
        return;
    }

    for (i = 0; i < m->nvars; ++i) {
        d->expts[i] = n->expts[i] - m->expts[i];
    }
}

size_t Monomial_deg (const Monomial *m)
{
    size_t i, deg = 0;

    for (i = 0; i < m->nvars; ++i) {
        deg += m->expts[i];
    }
    return deg;
}

int MO_lex(const Monomial *m1, const Monomial *m2)
{
    /* assume: m1 and m2 have the same number of variables
     * return positive, if m1 > m2 (under LEX)
     * return negative, if m1 < m2 (under LEX)
     * return 0, otherwise
     */
    size_t i;

    for (i = 0; i < m1->nvars; ++i) {
        if (m1->expts[i] > m2->expts[i])
            return 1;
        if (m1->expts[i] < m2->expts[i])
            return -1;
    }
    return 0;
}

int MO_glex(const Monomial *m1, const Monomial *m2)
{
    /* assume: m1 and m2 have the same number of variables
     * return positive, if m1 > m2 (under GLEX)
     * return negative, if m1 < m2 (under GLEX)
     * return 0, otherwise
     */
    size_t i;
    unsigned total_deg_1 = 0, total_deg_2 = 0;

    for (i = 0; i < m1->nvars; ++i) {
        total_deg_1 += m1->expts[i];
        total_deg_2 += m2->expts[i];
    }

    if (total_deg_1 > total_deg_2)
        return 1;
    if (total_deg_1 < total_deg_2)
        return -1;

    return MO_lex(m1, m2);
}

/* wow TIL, REVLEX is NOT a monomial ordering
 * it is not a well-ordering
 * for example, 1 > z > z^2 > z^3 > ...
 * doesn't have a least element.
 *
int Monomial_revlex(const Monomial *m1, const Monomial *m2)
{
    size_t i;

    i = m1->nvars;
    while (i-- > 0) {
        if (m1->expts[i] < m2->expts[i])
            return 1;
        if (m1->expts[i] > m2->expts[i])
            return -1;
    }
    return 0;
}
*/

int MO_grevlex(const Monomial *m1, const Monomial *m2)
{
    /* assume: m1 and m2 have the same number of variables
     * return positive, if m1 > m2 (under GREVLEX)
     * return negative, if m1 < m2 (under GREVLEX)
     * return 0, otherwise
     */
    size_t i;
    unsigned total_deg_1 = 0, total_deg_2 = 0;

    for (i = 0; i < m1->nvars; ++i) {
        total_deg_1 += m1->expts[i];
        total_deg_2 += m2->expts[i];
    }

    if (total_deg_1 > total_deg_2)
        return 1;
    if (total_deg_1 < total_deg_2)
        return -1;

    i = m1->nvars;
    while (i-- > 0) {
        if (m1->expts[i] < m2->expts[i])
            return 1;
        if (m1->expts[i] > m2->expts[i])
            return -1;
    }
    return 0;
}

void Monomial_lcm(Monomial *m, const Monomial *m1, const Monomial *m2)
{
    size_t i;
    if (m->nvars != m1->nvars || m->nvars != m2->nvars) {
        /* error */
        return;
    }
    for (i = 0; i < m->nvars; ++i) {
        if (m1->expts[i] >= m2->expts[i])
            m->expts[i] = m1->expts[i];
        else
            m->expts[i] = m2->expts[i];
    }
}
