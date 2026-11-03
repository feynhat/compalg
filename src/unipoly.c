#include <compalg/unipoly.h>
#include <compalg/nt.h>
#include <compalg/utility.h>

#include <stdio.h>
#include <math.h>
#include <stdlib.h>

void Poly_init(Poly *res, int deg, const UniPolyRing *ring)
{
    size_t i;

    res->deg = deg;
    res->cap = (deg < -1) ? 1 : BIT_CEIL(deg + 1);
    res->coeffs = (ZZ *)malloc(sizeof(ZZ) * res->cap);
    res->ring = ring;
    for (i = 0; i < res->cap; ++i) {
        res->coeffs[i] = 0;
    }
}

void Poly_copy(Poly *res, const Poly *p)
{
    size_t i;

    /* Poly_init(res, p->deg, p->ring->var); */
    /* Assume that res already has enough memory allocated */
    if (p->deg + 1 > (int) res->cap) {
        /* error: insufficient memory */
    }
    res->ring = p->ring;
    res->deg = p->deg;
    for (i = 0; (long) i <= p->deg; ++i) {
        res->coeffs[i] = p->coeffs[i];
    }
    for (i = p->deg + 1; i < res->cap; ++i) {
        res->coeffs[i] = 0;
    }
}

void Poly_free(Poly *p)
{
    free(p->coeffs);
    p->cap = 0;
    p->deg = -2;
}

int Poly_deg (Poly *p)
{
    int d = (int)p->cap - 1;

    while (d >= 0 && !MOD(p->coeffs[d], p->ring->mod)) {
        --d;
    }
    p->deg  = d;
    return d;
}

void Poly_zero(Poly *p)
{
    size_t i;

    for (i = 0; i < p->cap; ++i) {
        p->coeffs[i] = 0;
    }
    p->deg = -1;
}

void Poly_scale(Poly *res, ZZ factor, const Poly *p)
{
    int i;

    for (i = 0; i <= p->deg; ++i) {
        res->coeffs[i] = factor * p->coeffs[i];
    }
    res->deg = p->deg;
}

void Poly_neg(Poly *res, const Poly *p)
{
    Poly_scale(res, -1, p);
}

void Poly_add(Poly *res, const Poly *p, const Poly *q)
{
    int i;
    int deg;

    deg = (p->deg >= q->deg) ? p->deg : q->deg;

    for (i = 0; i <= deg; ++i) {
        if (i > p->deg)
            res->coeffs[i] = q->coeffs[i];
        else if (i > q->deg)
            res->coeffs[i] = p->coeffs[i];
        else
            res->coeffs[i] = MOD(p->coeffs[i] + q->coeffs[i], p->ring->mod);
    }
    Poly_deg(res);
}

void Poly_sub(Poly *res, const Poly *p, const Poly *q)
{
    int i;
    int deg;

    deg = (p->deg >= q->deg) ? p->deg : q->deg;

    for (i = 0; i <= deg; ++i) {
        if (i > p->deg)
            res->coeffs[i] = q->coeffs[i];
        else if (i > q->deg)
            res->coeffs[i] = p->coeffs[i];
        else
            res->coeffs[i] = MOD(p->coeffs[i] - q->coeffs[i],  p->ring->mod);
    }
    Poly_deg(res);
}

void Poly_mul(Poly *res, const Poly *p, const Poly *q)
{
    int i, j;

    Poly_zero(res);
    for (i = 0; i <= p->deg; ++i) {
        for (j = 0; j <= q->deg; ++j) {
            res->coeffs[i + j] +=
                MOD(p->coeffs[i] * q->coeffs[j], p->ring->mod);
            /*printf("%d, %ld\n", i+j, res->coeffs[i+j]);*/
        }
    }
    /*printf("deg: %d\n", res->deg);*/
    Poly_deg(res);
    /*printf("deg: %d\n", res->deg);*/
}

void Poly_div(Poly *q, Poly *r, const Poly *a, const Poly *b)
{
    ZZ lead_r, inv;
    Poly h, d;

    if (b->deg < 0) {
        /* error: division by 0 */
    }

    Poly_zero(q);
    Poly_copy(r, a);
    Poly_init(&h, a->deg, a->ring);

    Poly_init(&d, a->deg - b->deg, a->ring);

    while (r->deg >= b->deg) {
        inv = mod_inv(b->coeffs[b->deg], b->ring->mod);
        lead_r = r->coeffs[r->deg];
        Poly_zero(&d);

        d.deg = r->deg - b->deg;
        d.coeffs[d.deg] = MOD(lead_r * inv, b->ring->mod);

        Poly_mul(&h, &d, b);
        Poly_sub(r, r, &h);
        Poly_add(q, q, &d);
    };

    Poly_free(&h);
    Poly_free(&d);
}

void Poly_gcd(Poly *res, const Poly *p1, const Poly *p2)
{
    Poly q, a, b;
    ZZ lead, inv;

    Poly_init(&a, p1->deg, p1->ring);
    Poly_init(&b, p2->deg, p1->ring);
    Poly_init(&q, p1->deg, p1->ring);

    Poly_copy(&a, p1);
    Poly_copy(&b, p2);

    Poly_div(&q, res, &a, &b);

    while (res->deg >= 0) {
        Poly_copy(&a, &b);
        Poly_copy(&b, res);
        Poly_div(&q, res, &a, &b);
    }

    /* Monify */
    lead = b.coeffs[b.deg];
    inv = mod_inv(lead, b.ring->mod);
    Poly_scale(&b, inv, &b);

    Poly_copy(res, &b);

    Poly_free(&q);
    Poly_free(&a);
    Poly_free(&b);
}

void Poly_print(const Poly *p)
{
    int i;

    if (p->deg == -1) {
        printf("0");
        return;
    }
    if (p->coeffs[p->deg] == -1) {
        if (p->deg) {
            printf("-");
        } else {
            printf("-1");
        }
    } else if (p->coeffs[p->deg] != 1 || !p->deg) {
        printf("%ld", MOD(p->coeffs[p->deg], p->ring->mod));
    }
    if (p->deg == 1) {
        putchar(p->ring->var);
    } else if (p->deg > 1) {
        printf("%c^%d", p->ring->var, p->deg);
    }
    for (i = p->deg-1; i >= 0; --i) {
        if(p->coeffs[i] > 0) {
            printf(" + ");
            if (p->coeffs[i] != 1 || !i) {
                printf("%ld", MOD(p->coeffs[i], p->ring->mod));
            }
        } else if (p->coeffs[i] < 0) {
            printf(" - ");
            if (p->coeffs[i] != -1 || !i) {
                printf("%ld", MOD(-p->coeffs[i], p->ring->mod));
            }
        }
        if (p->coeffs[i]) {
            if (i == 1) {
                putchar(p->ring->var);
            } else if (i > 1) {
                printf("%c^%d", p->ring->var, i);
            }
        }
    }
}
/*
void QQPoly_print(const Poly *p)
{
    int i;

    if (p->deg == -1) {
        printf("0\n");
        return;
    }
    if (p->coeffs[p->deg] == -1) {
        if (p->deg) {
            printf("-");
        } else {
            printf("-1");
        }
    } else if (p->coeffs[p->deg] != 1 || !p->deg) {
        printf("%.2f", p->coeffs[p->deg]);
    }
    if (p->deg == 1) {
        putchar(p->ring->var);
    } else if (p->deg > 1) {
        printf("%c^%d", p->ring->var, p->deg);
    }
    for (i = p->deg-1; i >= 0; --i) {
        if(p->coeffs[i] > 0) {
            printf(" + ");
            if (p->coeffs[i] != 1 || !i) {
                printf("%.2f", p->coeffs[i]);
            }
        } else if (p->coeffs[i] < 0) {
            printf(" - ");
            if (p->coeffs[i] != -1 || !i) {
                printf("%.2f", -p->coeffs[i]);
            }
        }
        if (p->coeffs[i]) {
            if (i == 1) {
                putchar(p->ring->var);
            } else if (i > 1) {
                printf("%c^%d", p->ring->var, i);
            }
        }
    }
}*/

