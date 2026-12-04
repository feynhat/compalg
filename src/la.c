#include <compalg/la.h>
#include <compalg/types.h>
#include <compalg/rational.h>
#include <compalg/nt.h>
#include <compalg/utility.h>

#include <stdlib.h>
#include <string.h>

/****************************************************************************/
/* Sparse Integer Matrices (entries taken modulo a prime p)                  */
/****************************************************************************/

/* Return the first position whose column is at least col. */
static size_t sparse_lower_bound(const ZZSparseRow *row, size_t col,
        int *found)
{
    size_t lo = 0, hi = row->nentries, mid;

    while (lo < hi) {
        mid = lo + (hi - lo) / 2;
        if (row->cols[mid] < col)
            lo = mid + 1;
        else
            hi = mid;
    }
    *found = lo < row->nentries && row->cols[lo] == col;
    return lo;
}

static void sparse_row_reserve(ZZSparseRow *row, size_t nentries)
{
    size_t cap;

    if (nentries <= row->cap)
        return;
    cap = row->cap ? row->cap : 1;
    while (cap < nentries)
        cap *= 2;
    row->cols = realloc(row->cols, cap * sizeof(size_t));
    row->entries = realloc(row->entries, cap * sizeof(ZZ));
    row->cap = cap;
}

void ZZSparseMat_init(ZZSparseMat *mat, size_t nrows, size_t ncols)
{
    size_t i;

    mat->nrows = nrows;
    mat->ncols = ncols;
    mat->rows = calloc(nrows, sizeof(ZZSparseRow));
    for (i = 0; i < nrows; ++i) {
        mat->rows[i].nentries = 0;
        mat->rows[i].cap = 0;
        mat->rows[i].cols = NULL;
        mat->rows[i].entries = NULL;
    }
}

void ZZSparseMat_free(ZZSparseMat *mat)
{
    size_t i;

    for (i = 0; i < mat->nrows; ++i) {
        free(mat->rows[i].cols);
        free(mat->rows[i].entries);
    }
    free(mat->rows);
    mat->rows = NULL;
    mat->nrows = 0;
    mat->ncols = 0;
}

void ZZSparseMat_set(ZZSparseMat *mat, size_t i, size_t j, ZZ val)
{
    ZZSparseRow *row = mat->rows + i;
    size_t pos;
    int found;

    pos = sparse_lower_bound(row, j, &found);
    if (!val) {
        if (found) {
            memmove(row->cols + pos, row->cols + pos + 1,
                    (row->nentries - pos - 1) * sizeof(size_t));
            memmove(row->entries + pos, row->entries + pos + 1,
                    (row->nentries - pos - 1) * sizeof(ZZ));
            --row->nentries;
        }
        return;
    }
    if (found) {
        row->entries[pos] = val;
        return;
    }

    sparse_row_reserve(row, row->nentries + 1);
    memmove(row->cols + pos + 1, row->cols + pos,
            (row->nentries - pos) * sizeof(size_t));
    memmove(row->entries + pos + 1, row->entries + pos,
            (row->nentries - pos) * sizeof(ZZ));
    row->cols[pos] = j;
    row->entries[pos] = val;
    ++row->nentries;
}

ZZ ZZSparseMat_get(const ZZSparseMat *mat, size_t i, size_t j)
{
    const ZZSparseRow *row = mat->rows + i;
    size_t pos;
    int found;

    pos = sparse_lower_bound(row, j, &found);
    return found ? row->entries[pos] : 0;
}

static void sparse_row_scale(ZZSparseRow *row, ZZ factor, ZZ mod)
{
    size_t i;

    for (i = 0; i < row->nentries; ++i)
        row->entries[i] = MOD(factor * row->entries[i], mod);
}

/* target += factor * source.  The two rows must be distinct. */
static void sparse_row_add(ZZSparseRow *target, const ZZSparseRow *source,
        ZZ factor, ZZ mod)
{
    size_t i = 0, j = 0, n = 0, cap;
    size_t *cols;
    ZZ *entries, val;

    cap = target->nentries + source->nentries;
    cols = malloc((cap ? cap : 1) * sizeof(size_t));
    entries = malloc((cap ? cap : 1) * sizeof(ZZ));

    while (i < target->nentries || j < source->nentries) {
        if (j >= source->nentries
                || (i < target->nentries
                    && target->cols[i] < source->cols[j])) {
            val = target->entries[i];
            cols[n] = target->cols[i];
            ++i;
        } else if (i >= target->nentries
                || source->cols[j] < target->cols[i]) {
            val = MOD(factor * source->entries[j], mod);
            cols[n] = source->cols[j];
            ++j;
        } else {
            val = MOD(target->entries[i] + factor * source->entries[j], mod);
            cols[n] = target->cols[i];
            ++i;
            ++j;
        }
        if (val) {
            entries[n] = val;
            ++n;
        }
    }

    free(target->cols);
    free(target->entries);
    target->cols = cols;
    target->entries = entries;
    target->nentries = n;
    target->cap = cap;
}

/* Subtract pivot rows from row until none of its entries from position pos on
 * lies in a pivot column.  pivot_of[c] is the row of mat whose leading entry,
 * a 1, is in column c, or mat->nrows if there is none; it must never be row
 * itself.  A pivot row has no entries left of its pivot, so each subtraction
 * leaves the entries before pos alone and removes the entry at pos. */
static void sparse_row_reduce(ZZSparseRow *row, size_t pos,
        const ZZSparseMat *mat, const size_t *pivot_of, ZZ mod)
{
    size_t p;

    while (pos < row->nentries) {
        p = pivot_of[row->cols[pos]];
        if (p == mat->nrows)
            ++pos;
        else
            sparse_row_add(row, mat->rows + p, MOD(-row->entries[pos], mod),
                    mod);
    }
}

/*
 * Reduce to reduced row-echelon form with monic pivots; return the rank.
 *
 * Rows are taken one at a time and reduced by the pivot rows found so far.  A
 * row with anything left becomes a pivot row for the column of its first
 * entry.  Afterwards the pivot rows are reduced by one another, then sorted by
 * pivot column with the zero rows after them.  The work done is proportional
 * to the entries touched, not to the size of the matrix.
 */
size_t ZZSparseMat_gaussian(ZZSparseMat *mat, ZZ mod)
{
    size_t i, j, n, col, rank = 0;
    size_t *pivot_of;
    ZZSparseRow *row, *sorted;
    ZZ val;

    pivot_of = malloc((mat->ncols ? mat->ncols : 1) * sizeof(size_t));
    for (col = 0; col < mat->ncols; ++col)
        pivot_of[col] = mat->nrows;

    for (i = 0; i < mat->nrows; ++i) {
        row = mat->rows + i;

        /* Reduce the entries modulo mod, dropping any that become zero. */
        n = 0;
        for (j = 0; j < row->nentries; ++j) {
            val = MOD(row->entries[j], mod);
            if (val) {
                row->cols[n] = row->cols[j];
                row->entries[n] = val;
                ++n;
            }
        }
        row->nentries = n;

        sparse_row_reduce(row, 0, mat, pivot_of, mod);
        if (row->nentries) {
            sparse_row_scale(row, mod_inv(row->entries[0], mod), mod);
            pivot_of[row->cols[0]] = i;
            ++rank;
        }
    }

    /* Clear the entries above each pivot.  Going from the last pivot column to
     * the first means every pivot row used for a reduction is already fully
     * reduced, so one pass over each row is enough. */
    col = mat->ncols;
    while (col > 0) {
        --col;
        if (pivot_of[col] != mat->nrows)
            sparse_row_reduce(mat->rows + pivot_of[col], 1, mat, pivot_of,
                    mod);
    }

    /* Pivot rows in order of pivot column, then the zero rows. */
    sorted = malloc((mat->nrows ? mat->nrows : 1) * sizeof(ZZSparseRow));
    n = 0;
    for (col = 0; col < mat->ncols; ++col) {
        if (pivot_of[col] != mat->nrows)
            sorted[n++] = mat->rows[pivot_of[col]];
    }
    for (i = 0; i < mat->nrows; ++i) {
        if (!mat->rows[i].nentries)
            sorted[n++] = mat->rows[i];
    }
    free(mat->rows);
    mat->rows = sorted;

    free(pivot_of);
    return rank;
}

/****************************************************************************/
/* Integer Matrices (entries taken modulo a prime p where noted)            */
/****************************************************************************/

/* Entries are initialised to 0. */
void ZZMat_init(ZZMat *mat, size_t nrows, size_t ncols)
{
    mat->nrows = nrows;
    mat->ncols = ncols;

    mat->entries = (ZZ *)calloc(nrows*ncols, sizeof(ZZ));
}

void ZZMat_free(ZZMat *mat)
{
    mat->nrows = 0;
    mat->ncols = 0;

    free(mat->entries);
    mat->entries = NULL;
}

void ZZMat_set(ZZMat *mat, size_t i, size_t j, ZZ val)
{
    mat->entries[i*mat->ncols + j] = val;
}

ZZ ZZMat_get(const ZZMat *mat, size_t i, size_t j)
{
    return mat->entries[i*mat->ncols + j];
}

/*
 * Determinant of a square matrix over Z/p, p prime (so that pivots are
 * invertible).  Gaussian elimination with all arithmetic reduced mod p;
 * p must be small enough that p*p fits in a ZZ.  The determinant of a
 * 0x0 matrix is 1.
 */
ZZ ZZMat_det(const ZZMat *mat, ZZ mod)
{
    ZZMat u;
    ZZ det, inv, f, t, pivot, tmp;
    size_t n, i, j, k, r;
    int negate;

    if (mat->nrows != mat->ncols) {
        /* error: not a square matrix */
    }

    n = mat->nrows;
    ZZMat_init(&u, n, n);
    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            t = ZZMat_get(mat, i, j);
            ZZMat_set(&u, i, j, MOD(t, mod));
        }
    }

    det = 1 % mod;
    negate = 0;
    for (j = 0; j < n; ++j) {
        for (r = j; r < n; ++r) {
            if (ZZMat_get(&u, r, j))
                break;
        }
        if (r == n) {
            /* no pivot in this column: singular */
            ZZMat_free(&u);
            return 0;
        }
        if (r != j) {
            negate = !negate;
            for (k = 0; k < n; ++k) {
                tmp = ZZMat_get(&u, j, k);
                ZZMat_set(&u, j, k, ZZMat_get(&u, r, k));
                ZZMat_set(&u, r, k, tmp);
            }
        }

        pivot = ZZMat_get(&u, j, j);
        det = MOD((det * pivot), mod);
        inv = mod_inv(pivot, mod);
        for (i = j + 1; i < n; ++i) {
            t = ZZMat_get(&u, i, j);
            if (!t)
                continue;
            f = MOD((t * inv), mod);
            for (k = j; k < n; ++k) {
                t = ZZMat_get(&u, i, k) - f * ZZMat_get(&u, j, k);
                ZZMat_set(&u, i, k, MOD(t, mod));
            }
        }
    }

    if (negate)
        det = MOD((-det), mod);
    ZZMat_free(&u);
    
    return det;
}

/****************************************************************************/
/* Rational Matrices                                                       */
/****************************************************************************/

void QQMat_init(QQMat *mat, size_t nrows, size_t ncols)
{
    mat->nrows = nrows;
    mat->ncols = ncols;

    mat->entries = (QQ *)malloc(sizeof(QQ)*nrows*ncols);
}

void QQMat_fromZZ(QQMat *mat, size_t nrows, size_t ncols, ZZ* entries)
{
    size_t i, j;
    QQ q;

    for (i = 0; i < nrows; ++i) {
        for (j = 0; j < ncols; ++j) {
            QQ_set(&q, entries[i*ncols + j], 1);
            QQMat_set(mat, i, j, &q);
        }
    }
}

void QQMat_free(QQMat *mat)
{
    mat->nrows = 0;
    mat->ncols = 0;

    free(mat->entries);
}

/*void QQMat_augment(QQMat *res, const QQMat *A, const QQMat *B)
{
    //TODO
}*/

void QQMat_copy(QQMat *res, const QQMat *mat)
{
    QQ q;
    size_t i, j;

    for (i = 0; i < mat->nrows; ++i) {
        for (j = 0; j < mat->ncols ; ++j) {
            QQMat_get(&q, mat, i, j);
            QQMat_set(res, i, j, &q);
        }
    }
}

void QQMat_set(QQMat *mat, size_t i, size_t j, QQ *val)
{
    QQ_set(mat->entries + i*mat->ncols + j, val->numer, val->denom);
}

void QQMat_get(QQ *q, const QQMat *mat, size_t i, size_t j)
{
    QQ p;

    p = mat->entries[i * (mat->ncols) + j];
    QQ_set(q, p.numer, p.denom);
}

void QQMat_hilbert(QQMat *mat, size_t n)
{
    size_t i, j;
    QQ q;

    /* QQMat_init(mat, n, n); */
    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            QQ_set(&q, 1, i + j + 1);
            QQMat_set(mat, i, j, &q);
        }
    }
}

/*
void QQMat_print(const QQMat *mat)
{
    size_t i, j;
    QQ q;

    for (i = 0; i < mat->nrows; ++i) {
        for (j = 0; j < mat->ncols; ++j) {
            QQMat_get(&q, mat, i, j);
            putchar(' ');
            QQ_print(&q);
        }
        putchar('\n');
    }
}
*/

/* Row reduces mat into res; returns the number of row swaps performed. */
static size_t gaussian_swaps(QQMat *res, const QQMat *mat)
{
    size_t i, j, i_0, k, swaps;
    QQ q, r, s, t, u, v, w;

    /* QQMat_init(res, mat->nrows, mat->ncols); */
    QQMat_copy(res, mat);
    i = 0;
    j = 0;
    swaps = 0;
    while (i < res->nrows && j < res->ncols) {
        for (i_0 = i; i_0 < res->nrows; ++i_0) {
            QQMat_get(&q, res, i_0, j);
            if (q.numer)
                break;
        }
        if (i_0 < res->nrows) {
            if (i_0 != i)
                ++swaps;
            for (k = 0; k < res->ncols; ++k) {
                QQMat_get(&q, res, i, k);
                QQMat_get(&r, res, i_0, k);
                QQMat_set(res, i, k, &r);
                QQMat_set(res, i_0, k, &q);
            }
        } else {
            ++j;
            continue;
        }
        if (j >= res->ncols) {
            return swaps;
        }
        i_0 = i + 1;
        while (i_0 < res->nrows) {
            QQMat_get(&q, res, i_0, j);
            if (q.numer) {
                QQMat_get(&r, res, i, j);
                QQ_div(&s, &q, &r);
                for (k = 0; k < res->ncols; ++k) {
                    QQMat_get(&t, res, i_0, k);
                    QQMat_get(&u, res, i, k);
                    QQ_mul(&v, &s, &u);
                    QQ_sub(&w, &t, &v);
                    QQMat_set(res, i_0, k, &w);
                }
            }
            ++i_0;
        }
        ++i;
        ++j;
    }
    return swaps;
}

void QQMat_gaussian(QQMat *res, const QQMat *mat)
{
    gaussian_swaps(res, mat);
}

void QQMat_solve(QQMat *res, const QQMat *mat, const QQMat *vec)
{
    QQMat aug, rref;
    QQ q, a, x, ax, b;
    size_t i, j, n;

    n = mat->nrows;
    QQMat_init(&aug, n, n + 1);
    QQMat_copy(&aug, mat);
    for (i = 0; i < n; ++i) {
        QQMat_get(&q, vec, i, 0);
        QQMat_set(&aug, i, n, &q);
    }
    QQMat_init(&rref, n, n + 1);
    QQMat_gaussian(&rref, &aug);
    i = n;
    while (i > 0) {
        --i;
        QQMat_get(&b, &rref, i, n);
        for (j = n-1; j > i; --j) {
            QQMat_get(&a, &rref, i, j);
            QQMat_get(&x, res, j, 0);
            QQ_mul(&ax, &a, &x);
            QQ_sub(&b, &b, &ax);
        }
        QQMat_get(&a, &rref, i, i);
        QQ_div(&b, &b, &a);
        QQMat_set(res, i, 0, &b);
    }
    QQMat_free(&aug);
    QQMat_free(&rref);
}

void QQMat_det(QQ *res, const QQMat *mat)
{
    QQMat u;
    QQ d;
    size_t i, swaps;

    if (mat->nrows != mat->ncols) {
        /* error: not a square matrix */
    }

    QQMat_init(&u, mat->nrows, mat->ncols);
    swaps = gaussian_swaps(&u, mat);

    /* u is upper triangular: det is the product of the diagonal */
    QQ_set(res, (swaps % 2) ? -1 : 1, 1);
    for (i = 0; i < u.nrows; ++i) {
        QQMat_get(&d, &u, i, i);
        QQ_mul(res, res, &d);
    }
    QQMat_free(&u);
}

void RanZMat(QQMat *res, size_t m, size_t n)
{
    size_t i, j;
    QQ q;

    /* srand(42); */

    for (i = 0; i < m; ++i) {
        for (j = 0; j < n; ++j) {
            QQ_set(&q, rand() % 10, 1);
            QQMat_set(res, i, j, &q);
        }
    }
}

void QQMat_mul(QQMat *res, const QQMat *A, const QQMat *B)
{
    size_t i, j, k;
    QQ p, a, b, ab;

    if (A->ncols != B->nrows) {
        /* error */
    }
    for (i = 0; i < A->nrows; ++i) {
        for (j = 0; j < B->ncols; ++j) {
            QQ_set(&p, 0, 1);
            for (k = 0; k < A->ncols; ++k) {
                QQMat_get(&a, A, i, k);
                QQMat_get(&b, B, k, j);
                QQ_mul(&ab, &a, &b);
                QQ_add(&p, &p, &ab);
            }
            QQMat_set(res, i, j, &p);
        }
    }
}

int QQMat_is_inv(const QQMat *mat)
{
    QQMat ref;
    QQ q;
    size_t i;
    int ok = 1;

    QQMat_init(&ref, mat->nrows, mat->ncols);
    QQMat_gaussian(&ref, mat);
    for (i = 0; i < mat->nrows && ok; ++i) {
        QQMat_get(&q, &ref, i, i);
        ok = (q.numer != 0);
    }
    QQMat_free(&ref);
    return ok;
}

/****************************************************************************/
/* Real Matrices                                                            */
/****************************************************************************/

void FMat_init(FMat *mat, size_t nrows, size_t ncols)
{
    mat->nrows = nrows;
    mat->ncols = ncols;

    mat->entries = (RR *)malloc(sizeof(RR)*nrows*ncols);
}

void FMat_fromZZ(FMat *mat, size_t nrows, size_t ncols, ZZ* entries)
{
    size_t i, j;
    RR q;

    for (i = 0; i < nrows; ++i) {
        for (j = 0; j < ncols; ++j) {
            q = entries[i*ncols + j];
            FMat_set(mat, i, j, q);
        }
    }
}

void FMat_free(FMat *mat)
{
    mat->nrows = 0;
    mat->ncols = 0;

    free(mat->entries);
}

/*void FMat_augment(FMat *res, const FMat *A, const FMat *B)
{
    //TODO
}*/

void FMat_copy(FMat *res, const FMat *mat)
{
    RR q;
    size_t i, j;

    for (i = 0; i < mat->nrows; ++i) {
        for (j = 0; j < mat->ncols ; ++j) {
            q = FMat_get(mat, i, j);
            FMat_set(res, i, j, q);
        }
    }
}

void FMat_set(FMat *mat, size_t i, size_t j, RR val)
{
    mat->entries[i*mat->ncols + j] = val;
}

RR FMat_get(const FMat *mat, size_t i, size_t j)
{
    return mat->entries[i * (mat->ncols) + j];
}

void FMat_hilbert(FMat *mat, size_t n)
{
    size_t i, j;
    RR q;

    /* FMat_init(mat, n, n); */
    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            q = 1.0 / (i + j + 1);
            FMat_set(mat, i, j, q);
        }
    }
}

/*
void FMat_print(const FMat *mat)
{
    size_t i, j;
    RR q;

    for (i = 0; i < mat->nrows; ++i) {
        for (j = 0; j < mat->ncols; ++j) {
            q = FMat_get(mat, i, j);
            putchar(' ');
            printf("%g", q);
        }
        putchar('\n');
    }
}
*/

void FMat_gaussian(FMat *res, const FMat *mat)
{
    size_t i, j, i_0, k;
    RR q, r, s, t, u, w;

    /* FMat_init(res, mat->nrows, mat->ncols); */
    FMat_copy(res, mat);
    i = 0;
    j = 0;
    while (i < res->nrows && j < res->ncols) {
        for (i_0 = i; i_0 < res->nrows; ++i_0) {
            q = FMat_get(res, i_0, j);
            if (!F_eq(q, 0))
                break;
        }
        if (i_0 < res->nrows) {
            for (k = 0; k < res->ncols; ++k) {
                q = FMat_get(res, i, k);
                r = FMat_get(res, i_0, k);
                FMat_set(res, i, k, r);
                FMat_set(res, i_0, k, q);
            }
        } else {
            ++j;
            continue;
        }
        if (j >= res->ncols) {
            return;
        }
        i_0 = i + 1;
        while (i_0 < res->nrows) {
            q = FMat_get(res, i_0, j);
            if (!F_eq(q, 0)) {
                r = FMat_get(res, i, j);
                s = q / r;
                for (k = 0; k < res->ncols; ++k) {
                    t = FMat_get(res, i_0, k);
                    u = FMat_get(res, i, k);
                    w = t - s * u;
                    FMat_set(res, i_0, k, w);
                }
            }
            ++i_0;
        }
        ++i;
        ++j;
    }
}

void FMat_solve(FMat *res, const FMat *mat, const FMat *vec)
{
    FMat aug, rref;
    RR q, a, x, b;
    size_t i, j, n;

    n = mat->nrows;
    FMat_init(&aug, n, n + 1);
    FMat_copy(&aug, mat);
    for (i = 0; i < n; ++i) {
        q = FMat_get(vec, i, 0);
        FMat_set(&aug, i, n, q);
    }
    FMat_init(&rref, n, n + 1);
    FMat_gaussian(&rref, &aug);
    i = n;
    while (i > 0) {
        --i;
        b = FMat_get(&rref, i, n);
        for (j = n-1; j > i; --j) {
            a = FMat_get(&rref, i, j);
            x = FMat_get(res, j, 0);
            b -= a * x;
        }
        a = FMat_get(&rref, i, i);
        b /= a;
        FMat_set(res, i, 0, b);
    }
    FMat_free(&aug);
    FMat_free(&rref);
}

void RanFMat(FMat *res, size_t m, size_t n)
{
    size_t i, j;
    RR q;

    /* srand(42); */

    for (i = 0; i < m; ++i) {
        for (j = 0; j < n; ++j) {
            q = ((double)rand()) / RAND_MAX;
            FMat_set(res, i, j, q);
        }
    }
}

void FMat_mul(FMat *res, const FMat *A, const FMat *B)
{
    size_t i, j, k;
    RR p;

    if (A->ncols != B->nrows) {
        /* error */
    }
    for (i = 0; i < A->nrows; ++i) {
        for (j = 0; j < B->ncols; ++j) {
            p = 0;
            for (k = 0; k < A->ncols; ++k) {
                p += FMat_get(A, i, k) * FMat_get(B, k, j);
            }
            FMat_set(res, i, j, p);
        }
    }
}

int FMat_is_inv(const FMat *mat)
{
    FMat ref;
    size_t i;
    int ok = 1;

    FMat_init(&ref, mat->nrows, mat->ncols);
    FMat_gaussian(&ref, mat);
    for (i = 0; i < mat->nrows && ok; ++i) {
        ok = !F_eq(FMat_get(&ref, i, i), 0.0);
    }
    FMat_free(&ref);
    return ok;
}
