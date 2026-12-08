/*==============================================================================
 * test_kernel.c
 *
 * Tests of the CO-CRS kernel on a synthetic common-offset gather (no input
 * files needed):
 *
 *   1. windowing_crs_co() + semblance() against an independent reference
 *      implementation written here, for random parameters;
 *   2. the semblance at the true parameters of a synthetic event is close
 *      to 1;
 *   3. the differential-evolution search recovers the event (coherence,
 *      emergence angles and stack amplitude);
 *   4. the search is deterministic for a given seed and does not depend on
 *      the number of OpenMP threads.
 *
 * The program prints one line per check and exits with a non-zero status if
 * any check fails.
 *============================================================================*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "co_crs.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define NH  11          /* half-offset positions */
#define NX  11          /* midpoint positions    */
#define NTR (NH * NX)

static const double DT = 0.004;
static const double FPEAK = 25.0;              /* Ricker peak frequency (Hz) */
static const double KTRUE[5] = {2.0e-4, -1.0e-4, 2.0e-7, 4.0e-7, -3.0e-7};
static const double T0 = 0.2;                  /* zero-trace time of the event */
static const double V = 1500.0;                /* near-surface velocity (m/s)  */

static int n_fail = 0;
static void check(int ok, const char *what, double value)
{
    printf("  %-58s %12.4e  %s\n", what, value, ok ? "PASS" : "FAIL");
    if (!ok) n_fail++;
}

static double ricker(double t)
{
    double a = M_PI * FPEAK * t;
    a *= a;
    return (1.0 - 2.0 * a) * exp(-a);
}

/* CO-CRS traveltime (squared), as in the original implementation. */
static double crs_tsq(double t0, const double K[5], double dxm, double dh)
{
    double base = t0 + K[0] * dxm + K[1] * dh;
    return base * base + 2.0 * t0 * dxm * K[2] * dh
         + t0 * dxm * dxm * K[3] + t0 * dh * dh * K[4];
}

/* Independent reference for windowing_crs_co() + semblance(). */
static double ref_semblance(const double *data, int ns, const double *dh, const double *dxm,
                            int ntr, double t0, const double K[5], int L, double ap)
{
    double num = 0.0, den = 0.0, n_used = 0.0;
    double *col = calloc((size_t)ntr, sizeof(double));
    for (int ig = -L; ig <= L; ig++) {
        double sum = 0.0, sum2 = 0.0;
        for (int k = 0; k < ntr; k++) {
            col[k] = 0.0;
            if (fabs(dh[k]) > ap || fabs(dxm[k]) > ap) continue;
            if (ig == -L) n_used += 1.0;
            double tsq = crs_tsq(t0, K, dxm[k], dh[k]);
            if (tsq < 0.0) continue;
            double is = sqrt(tsq) / DT;
            int i1 = (int)floor(is);
            double a = is - i1;
            if (i1 + ig >= 0 && i1 + 1 + ig < ns)
                col[k] = (1.0 - a) * data[(size_t)k * ns + i1 + ig] + a * data[(size_t)k * ns + i1 + 1 + ig];
            sum += col[k];
            sum2 += col[k] * col[k];
        }
        num += sum * sum;
        den += sum2;
    }
    free(col);
    if (n_used == 0.0) n_used = 1.0;
    return den != 0.0 ? num / (den * n_used) : 0.0;
}

int main(void)
{
    const int ns = 76;                 /* 0 to 0.3 s */
    const int L = 5;
    const double ap = 50.0;
    double dh[NTR], dxm[NTR];
    double *data = calloc((size_t)ns * NTR, sizeof(double));

    /* synthetic CO gather: one event following the CO-CRS traveltime */
    for (int ix = 0; ix < NX; ix++)
        for (int ih = 0; ih < NH; ih++) {
            int k = ix * NH + ih;
            dxm[k] = -50.0 + 10.0 * ix;
            dh[k]  = -50.0 + 10.0 * ih;
            double t = sqrt(crs_tsq(T0, KTRUE, dxm[k], dh[k]));
            for (int i = 0; i < ns; i++) data[(size_t)k * ns + i] = ricker(i * DT - t);
        }

    printf("hpcrs-co kernel tests\n");

    /* 1. kernel vs reference implementation */
    {
        double *s = malloc(sizeof(double) * (2 * L + 1) * NTR);
        double lo[5] = {-1e-3, -1e-3, -1e-6, -1e-6, -1e-6}, hi[5] = {1e-3, 1e-3, 1e-6, 1e-6, 1e-6};
        RngState r;
        rng_seed(&r, 12345u);
        double maxdiff = 0.0;
        for (int n = 0; n < 5000; n++) {
            double K[5];
            for (int j = 0; j < 5; j++) K[j] = lo[j] + (hi[j] - lo[j]) * rng_uniform01(&r);
            double t0 = DT * rng_randint(&r, ns);
            double n_used, d_stk;
            windowing_crs_co(L, t0, DT, K[0], K[1], K[2], K[3], K[4], dh, dxm, data, ns, NTR,
                             s, NTR, ap, ap, &n_used, &d_stk);
            double c = semblance(s, n_used, NTR, 2 * L + 1);
            double c_ref = ref_semblance(data, ns, dh, dxm, NTR, t0, K, L, ap);
            maxdiff = fmax(maxdiff, fabs(c - c_ref));
        }
        check(maxdiff < 1e-12, "semblance vs reference, max |difference|", maxdiff);
        free(s);
    }

    /* 2. semblance at the true parameters */
    {
        double *s = malloc(sizeof(double) * (2 * L + 1) * NTR);
        double n_used, d_stk;
        windowing_crs_co(L, T0, DT, KTRUE[0], KTRUE[1], KTRUE[2], KTRUE[3], KTRUE[4], dh, dxm,
                         data, ns, NTR, s, NTR, ap, ap, &n_used, &d_stk);
        double c = semblance(s, n_used, NTR, 2 * L + 1);
        check(c > 0.98, "semblance at the true parameters", c);
        free(s);
    }

    /* 3. differential-evolution search */
    const double range[5][2] = {{-1e-3, 1e-3}, {-1e-3, 1e-3}, {-1e-6, 1e-6}, {-1e-6, 1e-6}, {-1e-6, 1e-6}};
    const int Np = 40, iter_max = 200;
    const double CR = 0.7, F = 0.2;
    double *stk1 = malloc(sizeof(double) * ns), *coh1 = malloc(sizeof(double) * ns);
    double *par1 = malloc(sizeof(double) * 5 * ns);
    run_differential_evolution(data, DT, ns, L, dh, ap, dxm, ap, NTR, range, iter_max, Np, CR, F,
                               7u, stk1, coh1, par1);
    {
        int i0 = (int)lround(T0 / DT);
        double K1 = par1[0 * ns + i0], K2 = par1[1 * ns + i0];
        double bs = asin(V / 2 * (K2 - K1)) * 180.0 / M_PI, bs_true = asin(V / 2 * (KTRUE[1] - KTRUE[0])) * 180.0 / M_PI;
        double bg = asin(V / 2 * (K2 + K1)) * 180.0 / M_PI, bg_true = asin(V / 2 * (KTRUE[1] + KTRUE[0])) * 180.0 / M_PI;
        check(coh1[i0] > 0.95, "DE: coherence at the event", coh1[i0]);
        check(fabs(bs - bs_true) < 0.5, "DE: |beta_s - true| (deg)", fabs(bs - bs_true));
        check(fabs(bg - bg_true) < 0.5, "DE: |beta_g - true| (deg)", fabs(bg - bg_true));
        double rel = fabs(stk1[i0] / NTR - 1.0);
        check(rel < 0.10, "DE: stack / (number of traces * peak) - 1", rel); /* linear interpolation lowers the peak */
    }

    /* 4. determinism and independence of the number of threads */
    {
        double *stk2 = malloc(sizeof(double) * ns), *coh2 = malloc(sizeof(double) * ns);
        double *par2 = malloc(sizeof(double) * 5 * ns);
#ifdef _OPENMP
        int nthreads = omp_get_max_threads();
        omp_set_num_threads(nthreads > 1 ? 1 : 2);
#endif
        run_differential_evolution(data, DT, ns, L, dh, ap, dxm, ap, NTR, range, iter_max, Np, CR, F,
                                   7u, stk2, coh2, par2);
#ifdef _OPENMP
        omp_set_num_threads(nthreads);
#endif
        int same = memcmp(coh1, coh2, sizeof(double) * ns) == 0
                && memcmp(stk1, stk2, sizeof(double) * ns) == 0
                && memcmp(par1, par2, sizeof(double) * 5 * ns) == 0;
        check(same, "same seed, different number of threads: identical", same ? 0.0 : 1.0);
        free(stk2); free(coh2); free(par2);
    }

    free(stk1); free(coh1); free(par1); free(data);
    if (n_fail == 0) printf("RESULT: PASS\n");
    else printf("RESULT: FAIL (%d checks)\n", n_fail);
    return n_fail == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
