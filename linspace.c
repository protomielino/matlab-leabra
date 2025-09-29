#include "linspace.h"

void linspace(float d1, float d2, int n, float *y)
{
    int i;
    float b_d2 = d2 - d1;
    for(i = 0; i < n; i++) {
        y[i] = d1 + i * b_d2 / (n - 1.0);
    }
    y[0] = d1;
    y[n-1] = d2;
}
