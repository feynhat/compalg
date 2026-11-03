#include <compalg/utility.h>
#include <compalg/types.h>
#include <stdlib.h>

size_t BIT_CEIL (unsigned n)
{
    size_t out = 1;

    while (out <= n) out <<= 1;

    return out;
}
