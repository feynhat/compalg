#include <compalg/types.h>
#include <compalg/la.h>
#include <compalg/format.h>

int main(void)
{
    ZZ M[] = {2, 3, -1, 9, 1, -1, 0, 1, 3, 7, -2, 17};
    QQMat A;
    
    QQMat_init(&A, 3, 4);
    QQMat_fromZZ(&A, 3, 4, M);
    QQMat_gaussian(&A, &A);

    QQMat_fprint(stdout, &A, QQ_ALIGN_RIGHT, 3);

	return 0;
}
