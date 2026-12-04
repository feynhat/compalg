#include <compalg/f4.h>
#include <compalg/la.h>
#include <compalg/utility.h>

#include <string.h>

typedef struct {
    size_t i, j;
    Monomial lcm;
} CriticalPair;

static int lm_divides(const Polynomial *, const Monomial *);
static size_t select(size_t *, const CriticalPair *, size_t);
static void add_pair(CriticalPair **, size_t *,
        const Polynomial *, size_t, size_t);
static void multiple(Polynomial *, const Polynomial *, const Monomial *);
static size_t find_monomial(const Monomial *, size_t, const Monomial *,
        MonomialOrder, int *);
static int seen(Monomial **, size_t *, const Monomial *, MonomialOrder);

static size_t symbolic_preprocessing(Polynomial **, /* F */
        Monomial **, size_t *, /* T */
        const Polynomial *, size_t, /* L */
        const Polynomial *, size_t); /* G */
static size_t reduction(Polynomial **, const Polynomial *, size_t,
        const Polynomial *, size_t);

size_t f4(Polynomial **gb, const Polynomial *gen, size_t n)
{
    Polynomial *G = NULL, *L, *R;
    CriticalPair *P = NULL;
    size_t ng = 0, np = 0, nl, nr;
    size_t i, j, k, s, ns, keep;
    size_t *selected;
    Monomial m;

    /* G := F. */
    for (i = 0; i < n; ++i) {
        if (Polynomial_is_zero(gen + i))
            continue;
        G = realloc(G, (ng + 1) * sizeof(Polynomial));
        Polynomial_init(G + ng, gen->ring, 0);
        Polynomial_copy(G + ng, gen + i);
        Polynomial_scale(G + ng,
                mod_inv(G[ng].coeffs[0], gen->ring->mod), G + ng);
        ++ng;
    }

    /* P := all unordered pairs of distinct elements of G. */
    for (j = 0; j < ng; ++j) {
        for (i = 0; i < j; ++i)
            add_pair(&P, &np, G, i, j);
    }

    while (np) {
        /* P_d := Select(P), and L := Left(P_d) union Right(P_d). */
        selected = malloc(np * sizeof(size_t));
        ns = select(selected, P, np);
        nl = 2 * ns;
        L = malloc(nl * sizeof(Polynomial));
        for (i = 0; i < ns; ++i) {
            multiple(L + 2*i, G + P[selected[i]].i, &P[selected[i]].lcm);
            multiple(L + 2*i + 1, G + P[selected[i]].j, &P[selected[i]].lcm);
        }

        /* P := P \ P_d. */
        keep = 0;
        s = 0;
        for (i = 0; i < np; ++i) {
            if (s < ns && selected[s] == i) {
                Monomial_free(&P[i].lcm);
                ++s;
            } else {
                if (keep != i)
                    P[keep] = P[i];
                ++keep;
            }
        }
        np = keep;
        free(selected);

        /* F-tilde := Reduction(L, G). */
        nr = reduction(&R, L, nl, G, ng);
        for (i = 0; i < nl; ++i)
            Polynomial_free(L + i);
        free(L);

        for (i = 0; i < nr; ++i) {
            if (Polynomial_is_zero(R + i))
                continue;
            m.nvars = G->ring->nvars;
            m.expts = R[i].expts;
            j = 0;
            while (j < ng && !lm_divides(G + j, &m))
                ++j;

            /* Add only rows with a genuinely new leading monomial.  Plain
             * update: make every pair with the new element, with no GM test. */
            if (j == ng) {
                G = realloc(G, (ng + 1) * sizeof(Polynomial));
                Polynomial_init(G + ng, R->ring, 0);
                Polynomial_copy(G + ng, R + i);
                k = ng;
                ++ng;
                for (j = 0; j < k; ++j)
                    add_pair(&P, &np, G, j, k);
            }
        }
        for (i = 0; i < nr; ++i)
            Polynomial_free(R + i);
        free(R);
    }

    free(P);
    *gb = G;
    return ng;
}

static int lm_divides(const Polynomial *p, const Monomial *m)
{
    size_t i;

    for (i = 0; i < m->nvars; ++i) {
        if (p->expts[i] > m->expts[i])
            return 0;
    }
    return 1;
}

static size_t select(size_t *selected, const CriticalPair *P, size_t np)
{
    size_t i, d, mindeg, ns = 0;

    mindeg = Monomial_deg(&P[0].lcm);
    for (i = 1; i < np; ++i) {
        d = Monomial_deg(&P[i].lcm);
        if (d < mindeg)
            mindeg = d;
    }
    for (i = 0; i < np; ++i) {
        if (Monomial_deg(&P[i].lcm) == mindeg)
            selected[ns++] = i;
    }
    return ns;
}

static void add_pair(CriticalPair **P, size_t *np,
        const Polynomial *G, size_t i, size_t j)
{
    CriticalPair *p;
    Monomial mi, mj;

    *P = realloc(*P, (*np + 1) * sizeof(CriticalPair));
    p = *P + *np;
    ++*np;
    p->i = i;
    p->j = j;
    Monomial_init(&mi, G->ring->nvars);
    Monomial_init(&mj, G->ring->nvars);
    Monomial_init(&p->lcm, G->ring->nvars);
    Polynomial_in(&mi, G + i);
    Polynomial_in(&mj, G + j);
    Monomial_lcm(&p->lcm, &mi, &mj);
    Monomial_free(&mi);
    Monomial_free(&mj);
}

/* Return (lcm(LM(f), LM(g)) / LM(f)) * f for a stored pair LCM. */
static void multiple(Polynomial *res, const Polynomial *f,
        const Monomial *lcm)
{
    Monomial lm, m;

    Monomial_init(&lm, f->ring->nvars);
    Monomial_init(&m, f->ring->nvars);
    Polynomial_in(&lm, f);
    Monomial_div(&m, &lm, lcm);
    Polynomial_init(res, f->ring, f->nterms);
    Polynomial_shift(res, &m, f);
    Monomial_free(&lm);
    Monomial_free(&m);
}

/* Binary search Done[0..nd-1], which is sorted in decreasing order under mo.
 * Return the position of m, or the position where m would be inserted, and
 * set *found to nonzero exactly when Done contains m. */
static size_t find_monomial(const Monomial *Done, size_t nd,
        const Monomial *m, MonomialOrder mo, int *found)
{
    size_t lo = 0, hi = nd, mid;

    while (lo < hi) {
        mid = lo + (hi - lo) / 2;
        if (mo(Done + mid, m) > 0)
            lo = mid + 1;
        else
            hi = mid;
    }
    *found = lo < nd && mo(Done + lo, m) == 0;
    return lo;
}

/* Add m to Done, keeping Done sorted in decreasing order, unless it is
 * already there.  Return nonzero if it was seen. */
static int seen(Monomial **Done, size_t *nd, const Monomial *m,
        MonomialOrder mo)
{
    size_t pos, j;
    int found;

    pos = find_monomial(*Done, *nd, m, mo, &found);
    if (found)
        return 1;

    /* Done's capacity is the smallest power of two that is at least *nd, so
     * the array is full exactly when *nd is zero or a power of two. */
    if ((*nd & (*nd - 1)) == 0)
        *Done = realloc(*Done, (*nd ? 2 * *nd : 1) * sizeof(Monomial));
    memmove(*Done + pos + 1, *Done + pos, (*nd - pos) * sizeof(Monomial));
    Monomial_init(*Done + pos, m->nvars);
    for (j = 0; j < m->nvars; ++j)
        (*Done)[pos].expts[j] = m->expts[j];
    ++*nd;
    return 0;
}

/* SymbolicPreprocessing(L, G): return the expanded polynomial list F and
 * the monomials Done that determine the reduction matrix. */
static size_t symbolic_preprocessing(Polynomial **F,
        Monomial **Done, size_t *nd, const Polynomial *L, size_t nl,
        const Polynomial *G, size_t ng)
{
    Monomial m, mult;
    size_t i, j, t, reducer, nf;

    nf = nl;
    *nd = 0;
    *Done = NULL;
    *F = malloc(nf * sizeof(Polynomial));
    for (i = 0; i < nf; ++i) {
        Polynomial_init(*F + i, G->ring, 0);
        Polynomial_copy(*F + i, L + i);
    }

    /* Done = LM(F), starts with the leading monomials of the input rows. */
    m.nvars = G->ring->nvars;
    for (i = 0; i < nf; ++i) {
        m.expts = (*F)[i].expts;
        seen(Done, nd, &m, G->ring->monomial_order);
    }

    /* Add one reducer for every other monomial. */
    for (i = 0; i < nf; ++i) {
        for (t = 0; t < (*F)[i].nterms; ++t) {
            m.expts = (*F)[i].expts + t * m.nvars;
            if (seen(Done, nd, &m, G->ring->monomial_order))
                continue;
            reducer = 0;

            /* check if m is top reducible modulo G */
            while (reducer < ng && !lm_divides(G + reducer, &m))
                ++reducer;
            /* if the counter did not reach the end, m is reducible */
            if (reducer < ng) {
                Monomial_init(&mult, m.nvars);
                for (j = 0; j < m.nvars; ++j)
                    mult.expts[j] = m.expts[j] - G[reducer].expts[j];
                *F = realloc(*F, (nf + 1) * sizeof(Polynomial));
                Polynomial_init(*F + nf, G->ring, G[reducer].nterms);
                Polynomial_shift(*F + nf, &mult, G + reducer);
                ++nf;
                Monomial_free(&mult);
            }
        }
    }
    return nf;
}

/* Reduction(L, G): row-reduce the symbolic preprocessing result and return
 * its nonzero rows as polynomials. */
static size_t reduction(Polynomial **R, const Polynomial *L, size_t nl,
        const Polynomial *G, size_t ng)
{
    Polynomial *F;
    Monomial *Done, m;
    ZZSparseMat M;
    size_t nf, nd, nr = 0;
    size_t i, j, k, t, col;
    ZZSparseRow *row;
    int found;

    nf = symbolic_preprocessing(&F, &Done, &nd, L, nl, G, ng);
    m.nvars = G->ring->nvars;

    /* Matrix columns are the monomials of Done, which symbolic_preprocessing
     * keeps in decreasing order and which contains every monomial of F. */
    ZZSparseMat_init(&M, nf, nd);
    for (i = 0; i < nf; ++i) {
        for (t = 0; t < F[i].nterms; ++t) {
            m.expts = F[i].expts + t * m.nvars;
            col = find_monomial(Done, nd, &m, G->ring->monomial_order,
                    &found);
            ZZSparseMat_set(&M, i, col,
                    MOD(F[i].coeffs[t], G->ring->mod));
        }
    }
    ZZSparseMat_gaussian(&M, G->ring->mod);

    /* Convert the nonzero reduced rows back to polynomials. */
    *R = malloc(nf * sizeof(Polynomial));
    for (i = 0; i < M.nrows; ++i) {
        row = M.rows + i;
        if (!row->nentries)
            continue;
        Polynomial_init(*R + nr, G->ring, row->nentries);
        (*R)[nr].nterms = row->nentries;
        for (j = 0; j < row->nentries; ++j) {
            (*R)[nr].coeffs[j] = row->entries[j];
            for (k = 0; k < m.nvars; ++k) {
                (*R)[nr].expts[j * m.nvars + k]
                    = Done[row->cols[j]].expts[k];
            }
        }
        ++nr;
    }

    for (i = 0; i < nf; ++i)
        Polynomial_free(F + i);
    for (i = 0; i < nd; ++i)
        Monomial_free(Done + i);
    free(F);
    free(Done);
    ZZSparseMat_free(&M);
    return nr;
}
