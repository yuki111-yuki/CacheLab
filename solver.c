/*
 * solver.c - Cache Lab Bonus: reverse-engineer an unknown cache.
 *
 * Only hits and misses are observable, so the parameters are recovered from
 * hit/miss patterns of chosen addresses.  Three observations drive everything:
 *
 * 1. Block offset b: a block is 2^b bytes and aligned, so after loading
 *    address 0 the offsets 1, 2, 4, ..., 2^(b-1) hit and 2^b misses.
 *
 * 2. Total line count C = E * 2^s: load the K consecutive blocks 0..K-1 and
 *    then read them again.  All K are still resident exactly while
 *    ceil(K / 2^s) <= E, i.e. while K <= C.  That predicate is monotone and,
 *    unlike an eviction test, it does not depend on the replacement policy:
 *    if a set overflowed, the missing block is gone no matter which line was
 *    thrown out.  Binary search gives C exactly.
 *
 * 3. Which (s, E) pair produces C: for a pattern of blocks {0, g, 2g, ...}
 *    each candidate (s, E) predicts a definite answer to "did all of them
 *    fit?", because that only depends on the largest number of pattern
 *    blocks that land in one set.  Testing patterns until only one candidate
 *    survives identifies s and E even for RANDOM replacement.
 *
 * The policy is then read from which line a full set evicts (LRU vs FIFO vs
 * RANDOM), and write_allocate from whether a store miss brings the block in.
 */
#include "solver.h"

/* Load blocks {0, stride, 2*stride, ...} (count of them), then read them all
   back.  Returns 1 if every block was still resident, i.e. the whole pattern
   fits in the cache. */
static int pattern_all_hit(int b, uint32_t stride, int count)
{
    int i;
    uint32_t addr;

    cache_flush();
    for (i = 0; i < count; i++) {
        addr = ((uint32_t)i * stride) << b;
        cache_load(addr);
    }
    for (i = 0; i < count; i++) {
        addr = ((uint32_t)i * stride) << b;
        if (!cache_load(addr))
            return 0;
    }
    return 1;
}

/* Would the same pattern fit in a cache with 2^s sets and E lines per set? */
static int pattern_fits(uint32_t stride, int count, int s, int E)
{
    static int per_set[512];
    uint32_t mask = ((uint32_t)1 << s) - 1;
    int i, set, most = 0;

    for (i = 0; i < (1 << s); i++)
        per_set[i] = 0;
    for (i = 0; i < count; i++) {
        set = (int)(((uint32_t)i * stride) & mask);
        if (++per_set[set] > E)
            return 0;
        if (per_set[set] > most)
            most = per_set[set];
    }
    (void)most;
    return 1;
}

void solve(void)
{
    static const int Es[9] = {16, 12, 8, 6, 5, 4, 3, 2, 1};
    static const int counts[] = {2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32,
                                 40, 48, 64, 96, 128, 192, 256, 384, 512};
    int b, s, E, policy, wa;
    int i, k, t, lo, hi, mid, C, ncount;
    int cand_s[9], cand_E[9], ncand;
    uint32_t stride, blk, newblk;
    int hits_a, hits_b, hits_wa, obs, best_split, split, best_stride, best_count;

    /* ---- b ---- */
    b = 0;
    cache_flush();
    cache_load(0);
    while (b < 31 && cache_load(1u << b))
        b++;

    /* ---- C = E * 2^s, the number of lines in the whole cache ---- */
    lo = 1;
    hi = 8192;  /* 2^9 sets * 16 lines */
    while (lo < hi) {
        mid = (lo + hi + 1) / 2;
        if (pattern_all_hit(b, 1, mid))
            lo = mid;
        else
            hi = mid - 1;
    }
    C = lo;

    /* ---- candidate (s, E) pairs with E * 2^s == C ---- */
    ncand = 0;
    for (s = 1; s <= 9; s++) {
        if (C % (1 << s) != 0)
            continue;
        E = C >> s;
        for (i = 0; i < 9; i++)
            if (Es[i] == E) {
                cand_s[ncand] = s;
                cand_E[ncand] = E;
                ncand++;
                break;
            }
    }
    if (ncand == 0) {
        /* C is not a legal product; fall back to the most plausible pair. */
        cand_s[0] = 5;
        cand_E[0] = C >> 5;
        ncand = 1;
    }

    /* ---- narrow the candidates with capacity tests ---- */
    while (ncand > 1) {
        ncount = (int)(sizeof(counts) / sizeof(counts[0]));
        best_split = 0;
        best_stride = 1;
        best_count = 2;
        /* Prefer a small pattern that still separates the survivors. */
        for (stride = 1; stride <= 512 && best_split < 2; stride <<= 1) {
            for (i = 0; i < ncount; i++) {
                int yes = 0, no = 0;
                for (k = 0; k < ncand; k++) {
                    if (pattern_fits(stride, counts[i], cand_s[k], cand_E[k]))
                        yes++;
                    else
                        no++;
                }
                split = (yes < no) ? yes : no;
                if (split > best_split) {
                    best_split = split;
                    best_stride = (int)stride;
                    best_count = counts[i];
                }
                if (best_split >= ncand / 2)
                    break;
            }
        }
        if (best_split == 0)
            break;  /* nothing separates them; keep the first */
        obs = pattern_all_hit(b, (uint32_t)best_stride, best_count);
        k = 0;
        for (i = 0; i < ncand; i++)
            if (pattern_fits((uint32_t)best_stride, best_count, cand_s[i],
                             cand_E[i]) == obs) {
                cand_s[k] = cand_s[i];
                cand_E[k] = cand_E[i];
                k++;
            }
        ncand = k;
    }
    s = cand_s[0];
    E = cand_E[0];

    /* Address of block number i * 2^(s+b) ... all of them live in set 0. */
    blk = (uint32_t)1 << (s + b);

    /* ---- policy ---- */
    if (E == 1) {
        policy = POLICY_LRU;  /* not observable, and not graded when E == 1 */
    } else {
        newblk = blk * (uint32_t)E;
        hits_a = 0;
        hits_b = 0;
        for (t = 0; t < 48; t++) {
            /* LRU moves block 0 to the back on the re-touch, FIFO does not,
               so the next insert evicts block 1 for LRU and block 0 for
               FIFO.  RANDOM evicts either one at random. */
            cache_flush();
            for (i = 0; i < E; i++)
                cache_load(blk * (uint32_t)i);
            cache_load(0);
            cache_load(newblk);
            hits_a += cache_load(0);

            cache_flush();
            for (i = 0; i < E; i++)
                cache_load(blk * (uint32_t)i);
            cache_load(0);
            cache_load(newblk);
            hits_b += cache_load(blk);
        }
        if (hits_a == 48 && hits_b == 0)
            policy = POLICY_LRU;
        else if (hits_a == 0 && hits_b == 48)
            policy = POLICY_FIFO;
        else
            policy = POLICY_RANDOM;
    }

    /* ---- write_allocate: store to an absent block, then load it ---- */
    hits_wa = 0;
    for (t = 0; t < 3; t++) {
        cache_flush();
        cache_load(0);
        cache_store(blk);
        hits_wa += cache_load(blk);
    }
    wa = (hits_wa >= 2) ? 1 : 0;

    report(b, s, E, policy, wa);
}
