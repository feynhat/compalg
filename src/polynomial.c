#include <compalg/polynomial.h>
#include <compalg/types.h>
#include <compalg/nt.h>
#include <compalg/monomial.h>
#include <compalg/utility.h>

#include <stdio.h>
#include <stdlib.h>

void PolyRing_init(PolynomialRing *ring, unsigned mod,
        size_t nvars, MonomialOrder mo)
{
    static char current_variable = 'x';
    size_t i;

    if (!mod) {
        /* Rational */
    } else {
        /* mod must be prime */
        ring->nvars = nvars;
        ring->vars = (char **)malloc(sizeof(char *) * nvars);
        for (i = 0; i < nvars; ++i) {
            ring->vars[i] = (char *)malloc(24);
            sprintf(ring->vars[i], "%c_%lu", current_variable, i);
        }
        ring->monomial_order = mo;
        ring->mod = mod;

    }
    current_variable = 'a' + (current_variable - 'a' + 1) % 26;
}

void PolyRing_free(PolynomialRing *ring)
{
    size_t i;

    for (i = 0; i < ring->nvars; ++i) {
        free(ring->vars[i]);
    }
    free(ring->vars);
}

void PolyRing_print(const PolynomialRing *ring)
{
    size_t i;
    MonomialOrder mo = ring->monomial_order;

    if (!ring->mod) {
        /* Rational */
    } else {
        /* ZZ/pZZ */
        printf("ZZ_%u", ring->mod);
    }
    printf(" [");
    for (i = 0; i < ring->nvars; ++i) {
        if (i)
            printf(",");
        printf(" %s", ring->vars[i]);
    }
    printf(" ]");
    printf(", Monomial order: ");
    if (mo == MO_lex) {
        printf("Lex");
    } else if (mo == MO_glex) {
        printf("DegLex");
    } else if (mo == MO_grevlex) {
        printf("DegRevLex");
    } else {
        /* error: */
    }
}

void Polynomial_init(Polynomial *poly, const PolynomialRing *ring, size_t nterms)
{
    size_t i, j;

    poly->ring = ring;
    poly->cap = BIT_CEIL(nterms);
    poly->nterms = 0;
    poly->expts = (unsigned *)malloc(sizeof(unsigned) * poly->cap * ring->nvars);
    poly->coeffs = (ZZ *)malloc(sizeof(ZZ) * poly->cap);
    for (i = 0; i < poly->cap; ++i) {
        poly->coeffs[i] = 0;
        for (j = 0; j < ring->nvars; ++j) {
            poly->expts[i*ring->nvars + j] = 0;
        }
    }
}

void Polynomial_free(Polynomial *poly)
{
    free(poly->expts);
    free(poly->coeffs);
}

void Polynomial_realloc(Polynomial *poly, size_t nterms)
{
    if (nterms > poly->cap) {
        poly->cap = BIT_CEIL(nterms);
        poly->expts = realloc(poly->expts, sizeof(unsigned) * poly->cap * poly->ring->nvars);
        poly->coeffs = realloc(poly->coeffs, sizeof(ZZ) * poly->cap);
    }
}

void Polynomial_copy(Polynomial *res, const Polynomial *poly)
{
    size_t i, j;

    if (res == poly)
        return;

    res->ring = poly->ring;
    Polynomial_realloc(res, poly->nterms);
    res->nterms = poly->nterms;
    for (i = 0; i < poly->nterms; ++i) {
        res->coeffs[i] = poly->coeffs[i];
        for (j = 0; j < poly->ring->nvars; ++j) {
            res->expts[i * poly->ring->nvars + j] =
                poly->expts[i * poly->ring->nvars + j];
        }
    }
}

void Polynomial_add_monomial(Polynomial *poly, const Monomial *monom, ZZ coeff)
{
    size_t i, j, k, nvars = poly->ring->nvars, nterms = poly->nterms;
    int cmp = 0;
    Monomial curr;

    if (!MOD(coeff, poly->ring->mod))
        return;


    Monomial_init(&curr, nvars);
    for (i = 0; i < nterms; ++i) {
        for (j = 0; j < nvars; ++j) {
            curr.expts[j] = poly->expts[i * nvars + j];
        }
        if ((cmp = poly->ring->monomial_order(monom, &curr)) >= 0) {
            break;
        }
    }
    Monomial_free(&curr);


    if (i < nterms && !cmp) {
        poly->coeffs[i] = MOD(poly->coeffs[i] + coeff, poly->ring->mod);

        if (poly->coeffs[i])
            return;

        for (j = i; j < nterms - 1; ++j) {
            for (k = 0; k < nvars; ++k) {
                poly->expts[j * nvars + k]
                    = poly->expts[(j + 1) * nvars + k];
            }
            poly->coeffs[j] = poly->coeffs[j + 1];
        }
        --poly->nterms;
        return;
    }

    Polynomial_realloc(poly, nterms + 1);

    for (j = nterms; j > i; --j) {
        poly->coeffs[j] = poly->coeffs[j - 1];
        for (k = 0; k < nvars; ++k) {
            poly->expts[j * nvars + k]
                = poly->expts[(j-1) * nvars + k];
        }
    }

    poly->coeffs[i] = MOD(coeff, poly->ring->mod);
    for (j = 0; j < nvars; ++j) {
        poly->expts[i * nvars + j] = monom->expts[j];
    }
    ++poly->nterms;
}

void Polynomial_in(Monomial *mon, const Polynomial *poly)
{
    size_t i;

    for (i = 0; i < poly->ring->nvars; ++i) {
        mon->expts[i] = poly->expts[i];
    }
}

/*
   void Polynomial_in(Monomial *mon, const Polynomial *poly)
   {
   enum MonomialOrder mo = poly->ring->monomial_order;
   size_t i, j, m, nvars = poly->ring->nvars;

   i = 0;
   m = 0;
   while (i < poly->nterms && !(poly->coeffs[i] % poly->ring->mod)) {
   ++i;
   }
   if (i == poly->nterms) {
   } else {
   m = i;
   }
   for (i = 0; i < poly->nterms; ++i) {
   switch (mo) {
   case MO_LEX:
   j = 0;
   while (j < nvars
   && poly->expts[i * nvars + j]
   == poly->expts[m * nvars + j]) {
   ++j;
   }
   if (j < nvars
   && poly->coeffs[i] % poly->ring->mod
   && poly->expts[i * nvars + j] >
   poly->expts[m * nvars + j])
   m = i;
   break;
   case MO_REVLEX:
   break;
   case MO_GREVLEX:
   break;
   default:
   break;
   }
   }
   for (i = 0; i < nvars; ++i) {
   mon->expts[i] = poly->expts[m * nvars + i];
   }
   }
   */



void Polynomial_shift(Polynomial *res, const Monomial *m, const Polynomial *p)
{
    size_t i, j;

    if (m->nvars != p->ring->nvars) {
        /*error*/
        fprintf(stderr, "error");
        return;
    }

    for (i = 0; i < p->nterms; ++i) {
        res->coeffs[i] = p->coeffs[i];
        for (j = 0; j < m->nvars; ++j) {
            res->expts[i*m->nvars + j] = p->expts[i*m->nvars + j] + m->expts[j];
        }
    }
    res->nterms = p->nterms;
}

void Polynomial_scale(Polynomial *res, ZZ factor, const Polynomial *p)
{
    size_t i;
    ZZ mod = p->ring->mod;

    if (res->ring != p->ring) {
        fprintf(stderr, "Polynomial_scale: ring mismatch\n");
        return;
    }

    factor = MOD(factor, mod);          /* normalise, also handles factor = -1 */
    if (factor == 0) {                  /* the only case where terms vanish */
        Polynomial_zero(res);
        return;
    }

    if (res != p)
        Polynomial_copy(res, p);        /* must copy exponents and nterms, and grow res if needed */

    for (i = 0; i < res->nterms; ++i)
        res->coeffs[i] = MOD(factor * res->coeffs[i], mod);
}

void Polynomial_monomial(Monomial *m, const Polynomial *p, size_t i)
{
    size_t j;

    m->nvars = p->ring->nvars;
    for (j = 0; j < p->ring->nvars; ++j) {
        m->expts[j] = p->expts[i * p->ring->nvars + j];
    }
}

void Polynomial_add(Polynomial *res, const Polynomial *p, const Polynomial *q)
{
    size_t i = 0, j = 0, k, nvars = res->ring->nvars;
    Monomial m, n;
    Polynomial p1;
    int cmp = 0;

    if (res->ring != p->ring || res->ring != q->ring) {
        /* error */
        return;
    }

    Polynomial_init(&p1, p->ring, p->nterms + q->nterms);
    Monomial_init(&m, nvars);
    Monomial_init(&n, nvars);
    while (i < p->nterms || j < q->nterms) {
        if (i < p->nterms && j < q->nterms) {
            Polynomial_monomial(&m, p, i);
            Polynomial_monomial(&n, q, j);
            cmp = res->ring->monomial_order(&m, &n);
            if (cmp > 0) {
                p1.coeffs[p1.nterms] = p->coeffs[i];
                for (k = 0; k < nvars; ++k) {
                    p1.expts[p1.nterms*nvars + k] = m.expts[k];
                }
                ++i;
                ++p1.nterms;
            } else if (cmp < 0) {
                p1.coeffs[p1.nterms] = q->coeffs[j];
                for (k = 0; k < nvars; ++k) {
                    p1.expts[p1.nterms*nvars + k] = n.expts[k];
                }
                ++j;
                ++p1.nterms;
            } else {
                if (MOD(p->coeffs[i] + q->coeffs[j], p->ring->mod)) {
                    p1.coeffs[p1.nterms] = MOD(p->coeffs[i] + q->coeffs[j], p->ring->mod);
                    for (k = 0; k < nvars; ++k) {
                        p1.expts[p1.nterms*nvars + k] = n.expts[k];
                    }
                    ++p1.nterms;
                }
                ++i;
                ++j;
            }
        } else if (i < p->nterms) {
            Polynomial_monomial(&m, p, i);
            p1.coeffs[p1.nterms] = p->coeffs[i];
            for (k = 0; k < nvars; ++k) {
                p1.expts[p1.nterms*nvars + k] = m.expts[k];
            }
            ++i;
            ++p1.nterms;
        } else {
            Polynomial_monomial(&n, q, j);
            p1.coeffs[p1.nterms] = q->coeffs[j];
            for (k = 0; k < nvars; ++k) {
                p1.expts[p1.nterms*nvars + k] = n.expts[k];
            }
            ++j;
            ++p1.nterms;
        }
    }
    Polynomial_copy(res, &p1);
    Monomial_free(&m);
    Monomial_free(&n);
    Polynomial_free(&p1);
}

void Polynomial_sub(Polynomial *res, const Polynomial *p1, const Polynomial *p2)
{
    Polynomial neg;

    if (res->ring != p1->ring || res->ring != p2->ring) {
        /* error */
        return;
    }

    Polynomial_init(&neg, res->ring, p2->nterms);
    Polynomial_scale(&neg, -1, p2);
    Polynomial_add(res, p1, &neg);
    Polynomial_free(&neg);
}

void Polynomial_mul(Polynomial *res, const Polynomial *p, const Polynomial *q)
{
    Polynomial p1, prod;
    Monomial m;
    size_t i, j;

    if (res->ring != p->ring || res->ring != q->ring) {
        /*error*/
        return;
    }

    Polynomial_init(&prod, p->ring, p->nterms * q->nterms);
    Polynomial_init(&p1, p->ring, p->nterms);
    Monomial_init(&m, q->ring->nvars);

    for (i = 0; i < q->nterms; ++i) {
        Polynomial_copy(&p1, p);
        for (j = 0; j < q->ring->nvars; ++j) {
            m.expts[j] = q->expts[i*q->ring->nvars + j];
        }
        Polynomial_shift(&p1, &m, &p1);
        Polynomial_scale(&p1, q->coeffs[i], &p1);
        Polynomial_add(&prod, &prod, &p1);
    }
    Monomial_free(&m);

    Polynomial_copy(res, &prod);

    Polynomial_free(&p1);
    Polynomial_free(&prod);
}

void Polynomial_div(Polynomial *a, Polynomial *r,
        const Polynomial *f, const Polynomial *g, size_t s, int rem_only)
{
    Polynomial p, q;
    size_t i;
    int div_occurred = 0;
    Monomial m, n, div_mono;
    ZZ div_coeff;

    if (!rem_only) {
        for (i = 0; i < s; ++i)
            Polynomial_zero(a + i);
    }

    /* Scratch space for (div_coeff * div_mono) * f[i]; grown as needed. */
    Polynomial_init(&q, g->ring, 0);

    Polynomial_zero(r);

    Polynomial_init(&p, g->ring, g->nterms);
    Polynomial_copy(&p, g);

    Monomial_init(&m, g->ring->nvars);
    Monomial_init(&n, g->ring->nvars);
    Monomial_init(&div_mono, g->ring->nvars);

    while (!Polynomial_is_zero(&p)) {
        Polynomial_in(&n, &p);
        i = 0;
        div_occurred = 0;
        while (i < s && !div_occurred) {
            Polynomial_in(&m, f+i);
            if (Monomial_divides(&m, &n)) {
                Monomial_div(&div_mono, &m, &n);
                div_coeff = p.coeffs[0] *
                    mod_inv(f[i].coeffs[0], g->ring->mod);
                if (!rem_only)
                    Polynomial_add_monomial(a+i, &div_mono, div_coeff);
                /* Polynomial_shift does not grow its result. */
                Polynomial_realloc(&q, f[i].nterms);
                Polynomial_shift(&q, &div_mono, f + i);
                Polynomial_scale(&q, div_coeff, &q);
                Polynomial_sub(&p, &p, &q);
                div_occurred = 1;
            } else {
                ++i;
            }
        }
        if (!div_occurred) {
            /* p is unchanged, so n is still its leading monomial. */
            Polynomial_add_monomial(r, &n, p.coeffs[0]);
            Polynomial_add_monomial(&p, &n, -p.coeffs[0]);
        }
    }

    Polynomial_free(&q);
    Polynomial_free(&p);

    Monomial_free(&m);
    Monomial_free(&n);
    Monomial_free(&div_mono);
}

void Polynomial_S(Polynomial *s, const Polynomial *f, const Polynomial *g)
{
    Monomial lm1, lm2, lcm;
    ZZ c, d;
    Polynomial f1, g1;
    size_t i;

    if (s->ring != f->ring || s->ring != g->ring) {
        /* error */
        return;
    }

    Monomial_init(&lm1, s->ring->nvars);
    Monomial_init(&lm2, s->ring->nvars);
    Monomial_init(&lcm, s->ring->nvars);

    Polynomial_in(&lm1, f);
    Polynomial_in(&lm2, g);
    Monomial_lcm(&lcm, &lm1, &lm2);

    for (i = 0; i < s->ring->nvars; ++i) {
        lm1.expts[i] = lcm.expts[i] - lm1.expts[i];
        lm2.expts[i] = lcm.expts[i] - lm2.expts[i];
    }

    Polynomial_init(&f1, s->ring, f->nterms);
    Polynomial_init(&g1, s->ring, g->nterms);
    Polynomial_shift(&f1, &lm1, f);
    Polynomial_shift(&g1, &lm2, g);

    c = f->coeffs[0];
    d = g->coeffs[0];
    Polynomial_scale(&f1, mod_inv(c, s->ring->mod), &f1);
    Polynomial_scale(&g1, mod_inv(d, s->ring->mod), &g1);

    Polynomial_sub(s, &f1, &g1);

    Polynomial_free(&f1);
    Polynomial_free(&g1);
    Monomial_free(&lm1);
    Monomial_free(&lm2);
    Monomial_free(&lcm);
}

void Polynomial_zero(Polynomial *poly)
{
    size_t i, j;

    for (i = 0; i < poly->cap; ++i) {
        poly->coeffs[i] = 0;
        for (j = 0; j < poly->ring->nvars; ++j) {
            poly->expts[i * poly->ring->nvars + j] = 0;
        }
    }
    poly->nterms = 0;
}

int Polynomial_is_zero(const Polynomial *poly)
{
    size_t i;

    for (i = 0; i < poly->nterms; ++i)
    {
        if (MOD(poly->coeffs[i], poly->ring->mod))
            return 0;
    }
    return 1;
}

void Polynomial_print(const Polynomial *poly)
{
    size_t i, j, offset = 0;
    unsigned m = poly->ring->mod;

    if (Polynomial_is_zero(poly)) {
        printf("0");
        return;
    }

    for (i = 0; i < poly->nterms ; ++i) {
        offset = i * poly->ring->nvars;
        if (poly->coeffs[i] % poly->ring->mod) {
            if (i)
                printf(" + ");
            printf("%ld", MOD(poly->coeffs[i], m));
            for (j = 0; j < poly->ring->nvars; ++j) {
                if (poly->expts[offset + j]) {
                    printf("*");
                    printf("(%s)", poly->ring->vars[j]);
                    if (poly->expts[offset +j] > 1) {
                        printf("^%u", poly->expts[offset +j]);
                    }
                }
            }
        }
    }
}
