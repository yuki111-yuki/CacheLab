/*
 * mul.c - Matrix multiply C = A * B
 *
 * Each multiply function must have a prototype of the form:
 * void mul(int M, int N, int A[N][M], int B[M][N], int C[N][N]);
 *
 * A multiply function is evaluated by counting the number of misses
 * on a 1KB direct mapped cache with a block size of 32 bytes.
 */
#include <stdio.h>
#include "cachelab.h"

int is_mul(int M, int N, int A[N][M], int B[M][N], int C[N][N]);

/*
 * mul_submit - This is the solution multiply function that you will be
 *     graded on for Part C of the assignment. Do not change the
 *     description string "Multiply submission", as the driver searches
 *     for that string to identify the multiply function to be graded.
 *     C starts out holding garbage, so every element of C must be written.
 *
 * Cache: s = 5, E = 1, b = 5, and A, B, C are 256KB apart, so equal
 * (row, column) offsets in the three matrices share one set.  A row of
 * 32 ints is 128 bytes = 4 sets, so eight rows of a matrix cover eight
 * distinct sets and a 8x8 tile is exactly the largest tile that can live
 * in one set group without colliding with itself.
 *
 * The triple loop is blocked 8x8x8 in the order (j, i, k): the k block
 * keeps the current A tile and B tile hot while the 8 accumulators of one
 * C row are updated in place, so every C element is loaded and stored
 * once per k block instead of once per multiply.
 */
char mul_submit_desc[] = "Multiply submission";
void mul_submit(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int i, j, k, ii, kk;
    int a, a0, a1, a2, a3, a4, a5, a6, a7;

    /* The 8x8 tiling assumes both dimensions are multiples of 8. */
    if (M % 8 != 0 || N % 8 != 0) {
        for (i = 0; i < N; i++)
            for (j = 0; j < N; j++) {
                a = 0;
                for (k = 0; k < M; k++)
                    a += A[i][k] * B[k][j];
                C[i][j] = a;
            }
        return;
    }

    for (j = 0; j < N; j += 8) {
        for (i = 0; i < N; i += 8) {
            for (k = 0; k < M; k += 8) {
                for (ii = i; ii < i + 8; ii++) {
                    /* One 32-byte row slice of C: the first k block starts
                       the sums at zero (C holds garbage), later blocks pick
                       up the partial sums, then the slice is stored once. */
                    if (k == 0) {
                        a0 = 0;
                        a1 = 0;
                        a2 = 0;
                        a3 = 0;
                        a4 = 0;
                        a5 = 0;
                        a6 = 0;
                        a7 = 0;
                    } else {
                        a0 = C[ii][j];
                        a1 = C[ii][j + 1];
                        a2 = C[ii][j + 2];
                        a3 = C[ii][j + 3];
                        a4 = C[ii][j + 4];
                        a5 = C[ii][j + 5];
                        a6 = C[ii][j + 6];
                        a7 = C[ii][j + 7];
                    }
                    for (kk = k; kk < k + 8; kk++) {
                        a = A[ii][kk];
                        a0 += a * B[kk][j];
                        a1 += a * B[kk][j + 1];
                        a2 += a * B[kk][j + 2];
                        a3 += a * B[kk][j + 3];
                        a4 += a * B[kk][j + 4];
                        a5 += a * B[kk][j + 5];
                        a6 += a * B[kk][j + 6];
                        a7 += a * B[kk][j + 7];
                    }
                    C[ii][j] = a0;
                    C[ii][j + 1] = a1;
                    C[ii][j + 2] = a2;
                    C[ii][j + 3] = a3;
                    C[ii][j + 4] = a4;
                    C[ii][j + 5] = a5;
                    C[ii][j + 6] = a6;
                    C[ii][j + 7] = a7;
                }
            }
        }
    }
}

/*
 * mul - A simple baseline multiply function, not optimized for the cache.
 */
char mul_desc[] = "Simple i-j-k multiply";
void mul(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int i, j, k, tmp;

    for (i = 0; i < N; i++) {
        for (j = 0; j < N; j++) {
            tmp = 0;
            for (k = 0; k < M; k++)
                tmp += A[i][k] * B[k][j];
            C[i][j] = tmp;
        }
    }
}

/*
 * registerFunctions - This function registers your multiply functions
 *     with the driver. At runtime, the driver will evaluate each of the
 *     registered functions and summarize their performance. This is a
 *     handy way to experiment with different multiply strategies.
 */
void registerFunctions()
{
    /* Register your solution function */
    registerMulFunction(mul_submit, mul_submit_desc);

    /* Register any additional multiply functions */
    registerMulFunction(mul, mul_desc);
}

/*
 * is_mul - This helper function checks if C is the product of A and B.
 *     You can check the correctness of your multiply by calling
 *     it before returning from the multiply function.
 */
int is_mul(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int i, j, k, num;

    for (i = 0; i < N; i++) {
        for (j = 0; j < N; j++) {
            num = 0;
            for (k = 0; k < M; k++)
                num += A[i][k] * B[k][j];
            if (num != C[i][j])
                return 0;
        }
    }
    return 1;
}
