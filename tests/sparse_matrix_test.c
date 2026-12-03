#include <stdio.h>
#include <compalg/la.h>

static int check(int condition, const char *message)
{
    if (!condition)
        fprintf(stderr, "sparse_matrix_test: %s\n", message);
    return condition;
}

int main(void)
{
    ZZSparseMat a;
    size_t i, j, rank;
    ZZ expected[2][4] = {
        {1, 2, 0, 1},
        {0, 0, 1, 1}
    };
    ZZ upper_expected[2][3] = {
        {1, 0, 2},
        {0, 1, 4}
    };

    ZZSparseMat_init(&a, 3, 4);
    /* Deliberately insert out of column order and exercise update/removal. */
    ZZSparseMat_set(&a, 0, 3, 4);
    ZZSparseMat_set(&a, 0, 0, 4);
    ZZSparseMat_set(&a, 0, 0, 1);
    ZZSparseMat_set(&a, 0, 1, 2);
    ZZSparseMat_set(&a, 0, 3, 0);
    ZZSparseMat_set(&a, 0, 3, 1);
    ZZSparseMat_set(&a, 1, 0, 2);
    ZZSparseMat_set(&a, 1, 1, 4);
    ZZSparseMat_set(&a, 1, 2, 1);
    ZZSparseMat_set(&a, 1, 3, 3);
    ZZSparseMat_set(&a, 2, 2, 2);
    ZZSparseMat_set(&a, 2, 3, 2);

    rank = ZZSparseMat_gaussian(&a, 5);
    if (!check(rank == 2, "incorrect rank"))
        return 1;
    for (i = 0; i < 2; ++i) {
        for (j = 0; j < 4; ++j) {
            if (!check(ZZSparseMat_get(&a, i, j) == expected[i][j],
                        "incorrect reduced row-echelon form"))
                return 1;
        }
    }
    if (!check(a.rows[2].nentries == 0, "dependent row was not zeroed"))
        return 1;

    ZZSparseMat_free(&a);

    /* The second pivot must also be eliminated from the row above it. */
    ZZSparseMat_init(&a, 2, 3);
    ZZSparseMat_set(&a, 0, 0, 1);
    ZZSparseMat_set(&a, 0, 1, 1);
    ZZSparseMat_set(&a, 0, 2, 1);
    ZZSparseMat_set(&a, 1, 0, 1);
    ZZSparseMat_set(&a, 1, 1, 2);
    rank = ZZSparseMat_gaussian(&a, 5);
    if (!check(rank == 2, "incorrect rank during upward elimination"))
        return 1;
    for (i = 0; i < 2; ++i) {
        for (j = 0; j < 3; ++j) {
            if (!check(ZZSparseMat_get(&a, i, j) == upper_expected[i][j],
                        "incorrect upward elimination"))
                return 1;
        }
    }

    ZZSparseMat_free(&a);
    printf("sparse matrix tests passed\n");
    return 0;
}
