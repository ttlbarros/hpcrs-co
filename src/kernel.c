/*==============================================================================
 * kernel.c
 *
 * Computational core of the CO-CRS search:
 *
 *   windowing_crs_co()           builds the (2L+1) x Nh window of samples
 *                                around the CO-CRS traveltime for a trial
 *                                (K1..K5), by linear interpolation;
 *   semblance()                  semblance coefficient of that window;
 *   run_differential_evolution() for every time sample, a differential-
 *                                evolution (DE/rand/1/bin) search over
 *                                (K1..K5) that maximises the semblance.
 *
 * The window and the semblance follow the original MATLAB/MEX
 * implementation (trace_CO_CRS_mex.c, Unicamp, 2014) exactly; see
 * the validation section of README.md.
 *
 * PARALLELISM: the loop over time samples is parallelised with OpenMP; each
 * sample runs an independent DE population with its own random stream,
 * seeded from (base_seed, i_sample), so the results do not depend on the
 * number of threads or on the scheduling order.
 *============================================================================*/

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "co_crs.h"

#ifdef _OPENMP
#include <omp.h>
#endif

/*------------------------------------------------------------------------
 * Minimal, fast, thread-safe PRNG (xorshift32). Good enough for a
 * stochastic optimizer; NOT cryptographically secure.
 *----------------------------------------------------------------------*/
void rng_seed(RngState *r, uint32_t seed)
{
    /* xorshift needs a non-zero seed */
    r->state = seed ? seed : 0x9E3779B9u;
}

static uint32_t xorshift32_next(RngState *r)
{
    uint32_t x = r->state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    r->state = x;
    return x;
}

double rng_uniform01(RngState *r)
{
    /* 24-bit mantissa uniform draw in [0, 1) */
    return (double)(xorshift32_next(r) >> 8) * (1.0 / 16777216.0);
}

int rng_randint(RngState *r, int n)
{
    return (int)(rng_uniform01(r) * (double)n);
}

/*------------------------------------------------------------------------
 * windowing_crs_co
 *
 * data:  n_samples x n_traces, trace-contiguous (trace ih starts at
 *        data + ih*n_samples), matching SUDataset layout.
 * s:     output window buffer, (2L+1) x Nh, row-major: s[ig_shifted*Nh+ih]
 *        where ig_shifted = ig + L, ig in [-L, L].
 *----------------------------------------------------------------------*/
void windowing_crs_co(int L, double t0, double dt,
                       double K1, double K2, double K3, double K4, double K5,
                       const double *delta_h, const double *delta_xm,
                       const double *data, int n_samples, int n_traces,
                       double *s, int Nh, double ap_h, double ap_xm,
                       double *n_traces_used_out, double *d_stk_out)
{
    (void)n_traces; /* kept in the signature for parity with the original
                        call site (windowing_crs_co(..., Nh, Nt, ...)); the
                        actual trace count used is Nh, passed separately */
    int Nwt = 2 * L + 1;
    memset(s, 0, sizeof(double) * (size_t)Nwt * (size_t)Nh);

    double d_stk = 0.0;
    double n_used = 0.0;

    for (int ih = 0; ih < Nh; ih++) {
        if (fabs(delta_h[ih]) > ap_h || fabs(delta_xm[ih]) > ap_xm) continue;

        n_used += 1.0;

        double dh = delta_h[ih];
        double dxm = delta_xm[ih];

        double base = t0 + K1 * dxm + K2 * dh;
        double tsq = base * base;
        tsq += 2.0 * t0 * dxm * K3 * dh;
        tsq += t0 * (dxm * dxm) * K4;
        tsq += t0 * (dh * dh) * K5;

        if (tsq < 0.0) continue;

        double ts = sqrt(tsq);
        double is_idx = ts / dt;
        int i1 = (int)is_idx;      /* truncation toward zero == floor for is_idx >= 0 */
        int i2 = i1 + 1;
        double a = is_idx - (double)i1;

        const double *trace = data + (size_t)ih * n_samples;

        for (int ig = -L; ig <= L; ig++) {
            int idx1 = i1 + ig;
            int idx2 = i2 + ig;
            if (idx1 >= 0 && idx2 < n_samples) {
                double val = (1.0 - a) * trace[idx1] + a * trace[idx2];
                s[(size_t)(ig + L) * Nh + ih] = val;
                if (ig == 0) d_stk += val;
            }
        }
    }

    if (n_used == 0.0) n_used = 1.0;
    *n_traces_used_out = n_used;
    *d_stk_out = d_stk;
}

/*------------------------------------------------------------------------
 * semblance
 *
 * s: Nwt x Nx, row-major: s[ig*Nx+ix]
 *----------------------------------------------------------------------*/
double semblance(const double *s, double n_traces, int Nx, int Nwt)
{
    double num = 0.0;
    double den = 0.0;

    for (int ig = 0; ig < Nwt; ig++) {
        double auxnum1 = 0.0;
        double auxden1 = 0.0;
        const double *row = s + (size_t)ig * Nx;
        for (int ix = 0; ix < Nx; ix++) {
            double val = row[ix];
            auxnum1 += val;
            auxden1 += val * val;
        }
        num += auxnum1 * auxnum1;
        den += auxden1;
    }

    if (den != 0.0) return num / (den * n_traces);
    return 0.0;
}

/*------------------------------------------------------------------------
 * Draw 3 distinct indices in [0, Np) that also differ from np_idx
 * (DE/rand/1 mutation).
 *----------------------------------------------------------------------*/
static void pick_three_distinct(RngState *rng, int Np, int np_idx, int r[3])
{
    for (;;) {
        r[0] = rng_randint(rng, Np);
        do { r[1] = rng_randint(rng, Np); } while (r[1] == r[0]);
        do { r[2] = rng_randint(rng, Np); } while (r[2] == r[0] || r[2] == r[1]);

        if (r[0] != np_idx && r[1] != np_idx && r[2] != np_idx) return;
    }
}

/*------------------------------------------------------------------------
 * run_differential_evolution
 *
 * For every time sample i_sample (t0 = dt * i_sample), runs a DE search
 * over the 5 CRS parameters (K1..K5) that maximizes semblance:
 *   1) random population Pop[Np][5] in [0,1)
 *   2) evaluate; track (coher_best, d_stk_best, best_p)
 *   3) for iter_max generations: mutate (DE/rand/1), binomial crossover,
 *      evaluate trial, greedy selection, and track the running best
 *----------------------------------------------------------------------*/
void run_differential_evolution(const double *data, double dt, int n_samples,
                                 int L,
                                 const double *delta_h, double ap_h,
                                 const double *delta_xm, double ap_xm,
                                 int n_traces,
                                 const double search_range[5][2],
                                 int iter_max, int Np, double CR, double F,
                                 unsigned int base_seed,
                                 double *data_trace_out, double *coher_trace_out,
                                 double *params_out)
{
    int Nwt = 2 * L + 1;
    int Nh = n_traces;

    #pragma omp parallel for schedule(dynamic) default(none) \
        shared(data, dt, n_samples, L, delta_h, ap_h, delta_xm, ap_xm, Nh, Nwt, \
               search_range, iter_max, Np, CR, F, base_seed, \
               data_trace_out, coher_trace_out, params_out)
    for (int i_sample = 0; i_sample < n_samples; i_sample++) {
        double t0 = dt * (double)i_sample;

        RngState rng;
        /* Deterministic, thread-independent seed per sample. */
        rng_seed(&rng, base_seed + 0x01000193u * (uint32_t)(i_sample + 1));

        double *s     = (double *)malloc(sizeof(double) * (size_t)Nwt * (size_t)Nh);
        double *Pop   = (double *)malloc(sizeof(double) * (size_t)Np * 5);
        double *mPop  = (double *)malloc(sizeof(double) * (size_t)Np * 5);
        double *U     = (double *)malloc(sizeof(double) * (size_t)Np * 5);
        double *fPop  = (double *)malloc(sizeof(double) * (size_t)Np);
        double *fU    = (double *)malloc(sizeof(double) * (size_t)Np);
        double p[5], p_trial[5], best_p[5];

        double coher_best = 0.0;
        double d_stk_best = 0.0;
        for (int k = 0; k < 5; k++) best_p[k] = 0.0;

        /* --- initial random population --- */
        for (int i = 0; i < Np; i++)
            for (int nd = 0; nd < 5; nd++)
                Pop[i * 5 + nd] = rng_uniform01(&rng);

        for (int i = 0; i < Np; i++) {
            for (int nd = 0; nd < 5; nd++)
                p[nd] = Pop[i * 5 + nd] * (search_range[nd][1] - search_range[nd][0]) + search_range[nd][0];

            double n_tr, d_stk;
            windowing_crs_co(L, t0, dt, p[0], p[1], p[2], p[3], p[4],
                              delta_h, delta_xm, data, n_samples, Nh,
                              s, Nh, ap_h, ap_xm, &n_tr, &d_stk);
            fPop[i] = semblance(s, n_tr, Nh, Nwt);

            if (fPop[i] > coher_best) {
                coher_best = fPop[i];
                d_stk_best = d_stk;
                for (int k = 0; k < 5; k++) best_p[k] = p[k];
            }
        }

        /* --- DE generations --- */
        for (int gen = 0; gen < iter_max; gen++) {
            for (int i = 0; i < Np; i++) {
                int r[3];
                pick_three_distinct(&rng, Np, i, r);

                for (int nd = 0; nd < 5; nd++) {
                    double val = Pop[r[0] * 5 + nd] + F * (Pop[r[1] * 5 + nd] - Pop[r[2] * 5 + nd]);
                    if (val < 0.0 || val > 1.0) mPop[i * 5 + nd] = Pop[i * 5 + nd];
                    else mPop[i * 5 + nd] = val;
                }

                int j_rand = rng_randint(&rng, 5);
                for (int nd = 0; nd < 5; nd++) {
                    if (rng_uniform01(&rng) <= CR || nd == j_rand)
                        U[i * 5 + nd] = mPop[i * 5 + nd];
                    else
                        U[i * 5 + nd] = Pop[i * 5 + nd];
                }

                for (int nd = 0; nd < 5; nd++)
                    p_trial[nd] = U[i * 5 + nd] * (search_range[nd][1] - search_range[nd][0]) + search_range[nd][0];

                double n_tr_u, d_stk_u;
                windowing_crs_co(L, t0, dt, p_trial[0], p_trial[1], p_trial[2], p_trial[3], p_trial[4],
                                  delta_h, delta_xm, data, n_samples, Nh,
                                  s, Nh, ap_h, ap_xm, &n_tr_u, &d_stk_u);
                fU[i] = semblance(s, n_tr_u, Nh, Nwt);

                if (fU[i] > coher_best) {
                    coher_best = fU[i];
                    d_stk_best = d_stk_u;
                    for (int k = 0; k < 5; k++) best_p[k] = p_trial[k];
                }

                if (fU[i] > fPop[i]) {
                    for (int nd = 0; nd < 5; nd++) Pop[i * 5 + nd] = U[i * 5 + nd];
                    fPop[i] = fU[i];
                }
            }
        }

        data_trace_out[i_sample] = d_stk_best;
        coher_trace_out[i_sample] = coher_best;
        for (int k = 0; k < 5; k++)
            params_out[(size_t)k * n_samples + i_sample] = best_p[k];

        free(s); free(Pop); free(mPop); free(U); free(fPop); free(fU);
    }
}
