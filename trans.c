/*
 * trans.c - Matrix transpose B = A^T
 *
 * Each transpose function must have a prototype of the form:
 * void trans(int M, int N, int A[N][M], int B[M][N]);
 *
 * A transpose function is evaluated by counting the number of misses
 * on a 1KB direct mapped cache with a block size of 32 bytes.
 */
#include <stdio.h>
#include "cachelab.h"

int is_transpose(int M, int N, int A[N][M], int B[M][N]);

/*
 * transpose_submit - This is the solution transpose function that you
 *     will be graded on for Part B of the assignment. Do not change
 *     the description string "Transpose submission", as the driver
 *     searches for that string to identify the transpose function to
 *     be graded.
 *
 * Cache: s = 5 (32 sets), E = 1 (direct mapped), b = 5 (32-byte blocks).
 * The arrays live in one 4KB-aligned struct and B starts exactly 256KB
 * after A, so A and B are congruent modulo 1KB: A[i][j] and B[i][j] hit
 * the same set.  Only A and B are traced (stack accesses are filtered
 * out), so every access below is a 4-byte element load or store.
 *
 * Strategy: 8x8 blocks of one 32-byte A line read into eight registers
 * followed by eight B stores, i.e. one A miss pays for eight elements.
 * 64x64 needs more: its row stride is 256 bytes = 8 sets, so eight rows
 * of a block only cover four sets and collide pairwise.  That block is
 * therefore handled as four 4x4 quadrants, with the top-right quadrant
 * parked in the bottom-left slots of B until the second pass.
 */
char transpose_submit_desc[] = "Transpose submission";
void transpose_submit(int M, int N, int A[N][M], int B[M][N])
{
    int i, j, k, ii, jj;
    int a0, a1, a2, a3, a4, a5, a6, a7;

    if (M == 64 && N == 64) {
        /*
         * Pass 1: rows i..i+3.  The left 4x4 half goes straight to its
         * final place; the right 4x4 half is parked in the slots that
         * pass 2 fills with the bottom-left quadrant.
         */
        for (i = 0; i < 64; i += 8) {
            for (j = 0; j < 64; j += 8) {
                for (k = i; k < i + 4; k++) {
                    a0 = A[k][j];
                    a1 = A[k][j + 1];
                    a2 = A[k][j + 2];
                    a3 = A[k][j + 3];
                    a4 = A[k][j + 4];
                    a5 = A[k][j + 5];
                    a6 = A[k][j + 6];
                    a7 = A[k][j + 7];
                    B[j][k] = a0;
                    B[j + 1][k] = a1;
                    B[j + 2][k] = a2;
                    B[j + 3][k] = a3;
                    B[j][k + 4] = a4;
                    B[j + 1][k + 4] = a5;
                    B[j + 2][k + 4] = a6;
                    B[j + 3][k + 4] = a7;
                }
                /*
                 * Pass 2: for every one of the four rows j..j+3, move the
                 * parked values to B[k+4][i..i+3], refill B[k][i+4..i+7]
                 * from A's bottom-left quadrant, and take the bottom-right
                 * quadrant of A column-wise from column k+4.
                 */
                for (k = j; k < j + 4; k++) {
                    a0 = B[k][i + 4];
                    a1 = B[k][i + 5];
                    a2 = B[k][i + 6];
                    a3 = B[k][i + 7];
                    a4 = A[i + 4][k];
                    a5 = A[i + 5][k];
                    a6 = A[i + 6][k];
                    a7 = A[i + 7][k];
                    B[k][i + 4] = a4;
                    B[k][i + 5] = a5;
                    B[k][i + 6] = a6;
                    B[k][i + 7] = a7;
                    B[k + 4][i] = a0;
                    B[k + 4][i + 1] = a1;
                    B[k + 4][i + 2] = a2;
                    B[k + 4][i + 3] = a3;
                    a0 = A[i + 4][k + 4];
                    a1 = A[i + 5][k + 4];
                    a2 = A[i + 6][k + 4];
                    a3 = A[i + 7][k + 4];
                    B[k + 4][i + 4] = a0;
                    B[k + 4][i + 5] = a1;
                    B[k + 4][i + 6] = a2;
                    B[k + 4][i + 7] = a3;
                }
            }
        }
    } else if (M >= 8 && N >= 8) {
        /*
         * General 8x8 blocking.  j runs outermost: with a row stride that
         * is not a multiple of 8 sets, block-column-major order keeps the
         * eight B lines of a block column hot while the A rows stream by.
         * The last block in a direction starts at M-8 / N-8 so that every
         * block is a full 8x8 and no access leaves the matrix; the overlap
         * just rewrites elements with the same values.
         */
        for (j = 0; j < M; j += 8) {
            jj = (j + 8 <= M) ? j : M - 8;
            for (i = 0; i < N; i += 8) {
                ii = (i + 8 <= N) ? i : N - 8;
                for (k = ii; k < ii + 8; k++) {
                    a0 = A[k][jj];
                    a1 = A[k][jj + 1];
                    a2 = A[k][jj + 2];
                    a3 = A[k][jj + 3];
                    a4 = A[k][jj + 4];
                    a5 = A[k][jj + 5];
                    a6 = A[k][jj + 6];
                    a7 = A[k][jj + 7];
                    B[jj][k] = a0;
                    B[jj + 1][k] = a1;
                    B[jj + 2][k] = a2;
                    B[jj + 3][k] = a3;
                    B[jj + 4][k] = a4;
                    B[jj + 5][k] = a5;
                    B[jj + 6][k] = a6;
                    B[jj + 7][k] = a7;
                }
            }
        }
    } else {
        /* Tiny or degenerate sizes: one element at a time. */
        for (i = 0; i < N; i++)
            for (j = 0; j < M; j++)
                B[j][i] = A[i][j];
    }
}

/*
 * You can define additional transpose functions below. We've defined
 * a simple one below to help you get started.
 */

/*
 * trans - A simple baseline transpose function, not optimized for the cache.
 */
char trans_desc[] = "Simple row-wise scan transpose";
void trans(int M, int N, int A[N][M], int B[M][N])
{
    int i, j, tmp;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; j++) {
            tmp = A[i][j];
            B[j][i] = tmp;
        }
    }

}

/*
 * registerFunctions - This function registers your transpose
 *     functions with the driver.  At runtime, the driver will
 *     evaluate each of the registered functions and summarize their
 *     performance. This is a handy way to experiment with different
 *     transpose strategies.
 */
void registerFunctions()
{
    /* Register your solution function */
    registerTransFunction(transpose_submit, transpose_submit_desc);

    /* Register any additional transpose functions */
    registerTransFunction(trans, trans_desc);

}

/*
 * is_transpose - This helper function checks if B is the transpose of
 *     A. You can check the correctness of your transpose by calling
 *     it before returning from the transpose function.
 */
int is_transpose(int M, int N, int A[N][M], int B[M][N])
{
    int i, j;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; j++) {
            if (A[i][j] != B[j][i]) {
                return 0;
            }
        }
    }
    return 1;
}
