#include <stdio.h>
#include <stdlib.h>
#include <compalg/types.h>
#include <compalg/polynomial.h>
#include <compalg/f4.h>

int main(int argc, char **argv)
{
    size_t i, j, k, l, nterms, N;

    if (argc != 2) {
        printf("usage: ./orthonormal N");
        return 0;
    }

    N = atoi(argv[1]);

    printf("3 %d 2\n", N*N); /* char nvars mon_ord */
    printf("%d\n", (N*(N+1))); /* char nvars mon_ord */
    for (i = 0; i < N; ++i) {
        for (j = 0; j <= i; ++j) {
            nterms = N + (i == j);
            printf("%d\n", nterms);
            for (k = 0; k < N; ++k) {
                printf("1");
                for (l = 0; l < N*N; ++l) {
                    printf(" %d", (l == i*N + k) + (l == j*N + k));
                }
                printf("\n");

            }
            if (i == j) {
                printf("-1");
                for (l = 0; l < N*N; ++l)
                    printf(" 0");
                printf("\n");
            }
        }
    }
    for (i = 0; i < N; ++i) {
        for (j = 0; j <= i; ++j) {
            nterms = N + (i == j);
            printf("%d\n", nterms);
            for (k = 0; k < N; ++k) {
                printf("1");
                for (l = 0; l < N*N; ++l) {
                    printf(" %d", (l == k*N + i) + (l == k*N + j));
                }
                printf("\n");

            }
            if (i == j) {
                printf("-1");
                for (l = 0; l < N*N; ++l)
                    printf(" 0");
                printf("\n");
            }
        }
    }
    return 0;
}
