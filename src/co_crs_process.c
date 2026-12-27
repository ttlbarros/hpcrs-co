/*==============================================================================
 * co_crs_process.c
 *
 * Processing pipelines:
 *
 *   co_crs_multipar(cfg)          single offset: reads only the needed
 *                                 offset window from disk;
 *   process_single_offset(...)    one offset processed against a volume
 *                                 already in memory;
 *   co_crs_multi_offsets(cfg)     reads the volume once and loops over the
 *                                 offsets with process_single_offset().
 *
 * Both pipelines share compute_co_result(): loop over CMPs, run the DE
 * search, store the stack, the coherence and K1..K5, and derive the
 * emergence angles betas/betag.
 *============================================================================*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "co_crs.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*------------------------------------------------------------------------
 * Accumulated result of processing all CMPs for a single offset_0, before
 * it is written out to .mat/.su files.
 *
 * All double arrays use SU-style "trace-contiguous" layout, i.e. CMP j's
 * n_samples values are contiguous: array[j*n_samples + i] == sample i of
 * CMP j. This is exactly the layout su_write() expects, and is only
 * transposed into MATLAB's column-major layout at the point of writing
 * the .mat file (see write_mat_matrix_tc below).
 *----------------------------------------------------------------------*/
typedef struct {
    double *dataCO;
    double *coherCO;
    double *K_CO[5];   /* K_CO[0]=K1_CO ... K_CO[4]=K5_CO */
    double *betas;
    double *betag;
    SUHeader *headers_out;
    int n_samples;
    int n_cmp;
} CoResult;

static void co_result_free(CoResult *r)
{
    free(r->dataCO); free(r->coherCO); free(r->betas); free(r->betag);
    for (int k = 0; k < 5; k++) free(r->K_CO[k]);
    /* headers_out is owned by the caller (it is the same buffer passed
     * in), so it is not freed here. */
}

/* Real part of the complex arcsine of a real x: asin(x) for |x| <= 1 and
 * sign(x)*pi/2 for |x| > 1 (the argument can exceed 1 when the estimated
 * slopes are larger than 1/v). */
static double real_arcsin_of_real(double x)
{
    if (x > 1.0)  return  M_PI / 2.0;
    if (x < -1.0) return -M_PI / 2.0;
    return asin(x);
}

/*------------------------------------------------------------------------
 * Core CMP loop: for each cdp0 in cdp_i[0..n_cmp), compute CO geometry
 * against 'headers_full' (the offset-window filtered header set) and run
 * the Differential Evolution search against 'data_full' (the matching
 * n_samples x n_full trace matrix). Fills 'res' (caller must co_result_free).
 *----------------------------------------------------------------------*/
static void compute_co_result(const SUHeader *headers_full, int n_full,
                               const double *data_full, int n_samples,
                               const int32_t *cdp_i, const SUHeader *headers_out,
                               int n_cmp, double offset_0, const Config *cfg,
                               CoResult *res)
{
    res->n_samples = n_samples;
    res->n_cmp = n_cmp;
    res->headers_out = (SUHeader *)headers_out;

    size_t total = (size_t)n_samples * (size_t)n_cmp;
    res->dataCO  = (double *)calloc(total, sizeof(double));
    res->coherCO = (double *)calloc(total, sizeof(double));
    for (int k = 0; k < 5; k++) res->K_CO[k] = (double *)calloc(total, sizeof(double));
    res->betas = (double *)malloc(total * sizeof(double));
    res->betag = (double *)malloc(total * sizeof(double));

    double search_range[5][2] = {
        { cfg->K1Lim[0], cfg->K1Lim[1] },
        { cfg->K2Lim[0], cfg->K2Lim[1] },
        { cfg->K3Lim[0], cfg->K3Lim[1] },
        { cfg->K4Lim[0], cfg->K4Lim[1] },
        { cfg->K5Lim[0], cfg->K5Lim[1] },
    };

    double h_x0 = offset_0 / 2.0;
    double h_y0 = 0.0;

    double *delta_h  = (double *)malloc(sizeof(double) * n_full);
    double *delta_xm = (double *)malloc(sizeof(double) * n_full);
    double *x_tmp    = (double *)malloc(sizeof(double) * n_full);
    double *d_tr = (double *)malloc(sizeof(double) * n_samples);
    double *c_tr = (double *)malloc(sizeof(double) * n_samples);
    double *p_tr = (double *)malloc(sizeof(double) * 5 * n_samples);

    unsigned int seed_base = cfg->seed ? cfg->seed : (unsigned int)time(NULL);

    for (int i_cmp = 0; i_cmp < n_cmp; i_cmp++) {
        int32_t cdp0 = cdp_i[i_cmp];
        double dt, cdp_x0, cdp_y0;

        get_header_info_co(headers_full, n_full, h_x0, h_y0, cdp0, -1.0, -1.0,
                            delta_h, delta_xm, x_tmp, &dt, &cdp_x0, &cdp_y0);

        printf("[INFO] Processing CMP %d (%d/%d)...\n", cdp0, i_cmp + 1, n_cmp);

        /* Distinct, deterministic seed per CMP so re-runs are reproducible
         * while different CMPs (and, inside run_differential_evolution,
         * different time samples) still draw independent streams. */
        unsigned int seed_cmp = seed_base ^ (0x9E3779B9u * (uint32_t)(i_cmp + 1));

        run_differential_evolution(data_full, dt, n_samples, cfg->L,
                                    delta_h, cfg->ap_h, delta_xm, cfg->ap_xm,
                                    n_full, search_range,
                                    cfg->iter_max, cfg->Np, cfg->CR, cfg->F,
                                    seed_cmp,
                                    d_tr, c_tr, p_tr);

        double *dst_data  = res->dataCO  + (size_t)i_cmp * n_samples;
        double *dst_coher = res->coherCO + (size_t)i_cmp * n_samples;
        memcpy(dst_data,  d_tr, sizeof(double) * n_samples);
        memcpy(dst_coher, c_tr, sizeof(double) * n_samples);
        for (int k = 0; k < 5; k++) {
            double *dst_k = res->K_CO[k] + (size_t)i_cmp * n_samples;
            memcpy(dst_k, p_tr + (size_t)k * n_samples, sizeof(double) * n_samples);
        }
    }

    free(delta_h); free(delta_xm); free(x_tmp);
    free(d_tr); free(c_tr); free(p_tr);

    /* betas = (180/pi) * Re(arcsin((vs/2)*(K2-K1)))
     * betag = (180/pi) * Re(arcsin((vg/2)*(K2+K1))) */
    for (size_t idx = 0; idx < total; idx++) {
        double K1 = res->K_CO[0][idx];
        double K2 = res->K_CO[1][idx];
        res->betas[idx] = (180.0 / M_PI) * real_arcsin_of_real((cfg->vs / 2.0) * (K2 - K1));
        res->betag[idx] = (180.0 / M_PI) * real_arcsin_of_real((cfg->vg / 2.0) * (K2 + K1));
    }
}

/* Transpose a trace-contiguous (col-major-by-CMP) buffer into row-major
 * (samples x cmp) as expected by mat_write_matrix(), write it, then free
 * the scratch buffer. */
static void write_mat_matrix_tc(MatWriter *mw, const char *name,
                                 const double *tc, int n_samples, int n_cmp)
{
    double *rm = (double *)malloc(sizeof(double) * (size_t)n_samples * n_cmp);
    for (int c = 0; c < n_cmp; c++)
        for (int i = 0; i < n_samples; i++)
            rm[(size_t)i * n_cmp + c] = tc[(size_t)c * n_samples + i];
    mat_write_matrix(mw, name, rm, n_samples, n_cmp);
    free(rm);
}

/* Writes the standard set of 9 output variables shared by both pipelines
 * (dataCO, coherCO, K1_CO..K5_CO, betas, betag), plus an optional extra
 * 'offset_0' scalar (used only by process_single_offset's .mat). */
static int write_mat_outputs(const char *mat_path, const CoResult *r,
                              int include_offset0, double offset_0)
{
    MatWriter *mw = mat_open(mat_path);
    if (!mw) return -1;

    if (include_offset0) mat_write_scalar(mw, "offset_0", offset_0);
    write_mat_matrix_tc(mw, "dataCO",  r->dataCO,  r->n_samples, r->n_cmp);
    write_mat_matrix_tc(mw, "coherCO", r->coherCO, r->n_samples, r->n_cmp);
    write_mat_matrix_tc(mw, "K1_CO",   r->K_CO[0], r->n_samples, r->n_cmp);
    write_mat_matrix_tc(mw, "K2_CO",   r->K_CO[1], r->n_samples, r->n_cmp);
    write_mat_matrix_tc(mw, "K3_CO",   r->K_CO[2], r->n_samples, r->n_cmp);
    write_mat_matrix_tc(mw, "K4_CO",   r->K_CO[3], r->n_samples, r->n_cmp);
    write_mat_matrix_tc(mw, "K5_CO",   r->K_CO[4], r->n_samples, r->n_cmp);
    write_mat_matrix_tc(mw, "betas",   r->betas,   r->n_samples, r->n_cmp);
    write_mat_matrix_tc(mw, "betag",   r->betag,   r->n_samples, r->n_cmp);

    mat_close(mw);
    printf("[INFO] Wrote MAT-file '%s'.\n", mat_path);
    return 0;
}

static int write_su_outputs(const char *prefix, const CoResult *r, SUByteOrder order)
{
    char path[700];
    int rc = 0;

    snprintf(path, sizeof(path), "%s.data.co.su", prefix);
    rc |= su_write(path, r->dataCO, r->n_samples, r->n_cmp, r->headers_out, order);

    snprintf(path, sizeof(path), "%s.coher.co.su", prefix);
    rc |= su_write(path, r->coherCO, r->n_samples, r->n_cmp, r->headers_out, order);

    snprintf(path, sizeof(path), "%s.betas.co.su", prefix);
    rc |= su_write(path, r->betas, r->n_samples, r->n_cmp, r->headers_out, order);

    snprintf(path, sizeof(path), "%s.betag.co.su", prefix);
    rc |= su_write(path, r->betag, r->n_samples, r->n_cmp, r->headers_out, order);

    return rc;
}

/*==========================================================================
 * co_crs_multipar -- single-offset pipeline. Reads only the needed offset
 * window.
 *========================================================================*/
int co_crs_multipar(const Config *cfg)
{
    if (cfg->n_offsets < 1) {
        fprintf(stderr, "[ERROR] co_crs_multipar: no offset_0 configured.\n");
        return -1;
    }
    double offset_0 = cfg->offsets[0];
    if (cfg->n_offsets > 1) {
        fprintf(stderr,
            "[WARN] co_crs_multipar: %d offsets configured but this is the "
            "single-offset pipeline; only offset_0=%.6g is used. Configure "
            "multiple offsets to switch to the multi-offset pipeline "
            "automatically (see main.c).\n", cfg->n_offsets, offset_0);
    }

    double offset_min = offset_0 - 2.0 * cfg->ap_h;
    double offset_max = offset_0 + 2.0 * cfg->ap_h;

    printf("[INFO] Reading data from '%s' (offset window [%g, %g])...\n",
           cfg->filename, offset_min, offset_max);

    SUDataset ds;
    if (su_read(cfg->filename, cfg->input_endian, "offset", offset_min, offset_max, &ds) != 0) return -1;
    if (ds.n_traces == 0) {
        fprintf(stderr, "[ERROR] No traces found in the requested offset window.\n");
        su_dataset_free(&ds);
        return -1;
    }

    int n_samples = ds.n_samples;
    int total_traces = ds.n_traces;

    int32_t  *cdp_i      = (int32_t *)malloc(sizeof(int32_t) * total_traces);
    SUHeader *headers_out = (SUHeader *)malloc(sizeof(SUHeader) * total_traces);
    int n_cmp = 0;

    for (int i = 0; i < total_traces; i++) {
        if ((double)ds.headers[i].offset != offset_0) continue;
        int32_t cdp = ds.headers[i].cdp;
        if (cfg->fCMP != -1 && (cdp < cfg->fCMP || cdp > cfg->lCMP)) continue;
        cdp_i[n_cmp] = cdp;
        headers_out[n_cmp] = ds.headers[i];
        n_cmp++;
    }

    if (n_cmp == 0) {
        fprintf(stderr, "[ERROR] No CMP found with offset_0=%g in [%d, %d].\n",
                offset_0, cfg->fCMP, cfg->lCMP);
        free(cdp_i); free(headers_out); su_dataset_free(&ds);
        return -1;
    }

    printf("[INFO] Total traces read: %d | CMPs to process: %d\n", total_traces, n_cmp);

    CoResult res;
    compute_co_result(ds.headers, total_traces, ds.data, n_samples,
                       cdp_i, headers_out, n_cmp, offset_0, cfg, &res);

    char mat_path[700];
    snprintf(mat_path, sizeof(mat_path), "%s.mat", cfg->append);
    write_mat_outputs(mat_path, &res, /*include_offset0=*/0, offset_0);
    write_su_outputs(cfg->append, &res, ds.byte_order);

    printf("[INFO] Processing complete. Files saved with prefix '%s'.\n", cfg->append);

    co_result_free(&res);
    free(cdp_i); free(headers_out);
    su_dataset_free(&ds);
    return 0;
}

/*==========================================================================
 * process_single_offset -- one offset processed against an already-loaded
 * full dataset.
 *========================================================================*/
int process_single_offset(double offset_0, const SUDataset *full, const Config *cfg)
{
    double offset_min = offset_0 - 2.0 * cfg->ap_h;
    double offset_max = offset_0 + 2.0 * cfg->ap_h;

    int n_full_all = full->n_traces;
    int n_samples  = full->n_samples;

    int *sub_idx = (int *)malloc(sizeof(int) * n_full_all);
    int n_sub = 0;
    for (int i = 0; i < n_full_all; i++) {
        double off = full->headers[i].offset;
        if (off >= offset_min && off <= offset_max) sub_idx[n_sub++] = i;
    }

    if (n_sub == 0) {
        printf("[Offset %g] No traces found in range [%g, %g].\n", offset_0, offset_min, offset_max);
        free(sub_idx);
        return -1;
    }

    double   *sub_data    = (double *)malloc(sizeof(double) * (size_t)n_samples * n_sub);
    SUHeader *sub_headers = (SUHeader *)malloc(sizeof(SUHeader) * n_sub);
    for (int j = 0; j < n_sub; j++) {
        int i = sub_idx[j];
        memcpy(sub_data + (size_t)j * n_samples, full->data + (size_t)i * n_samples,
               sizeof(double) * n_samples);
        sub_headers[j] = full->headers[i];
    }
    free(sub_idx);

    int32_t  *cdp_i       = (int32_t *)malloc(sizeof(int32_t) * n_sub);
    SUHeader *headers_out = (SUHeader *)malloc(sizeof(SUHeader) * n_sub);
    int n_cmp = 0;
    for (int j = 0; j < n_sub; j++) {
        if ((double)sub_headers[j].offset != offset_0) continue;
        int32_t cdp = sub_headers[j].cdp;
        if (cfg->fCMP != -1 && (cdp < cfg->fCMP || cdp > cfg->lCMP)) continue;
        cdp_i[n_cmp] = cdp;
        headers_out[n_cmp] = sub_headers[j];
        n_cmp++;
    }

    if (n_cmp == 0) {
        printf("[Offset %g] No CMP available at the exact offset.\n", offset_0);
        free(sub_data); free(sub_headers); free(cdp_i); free(headers_out);
        return -1;
    }

    printf("\n--- Processing offset_0 = %g m (%d CMPs) ---\n", offset_0, n_cmp);

    CoResult res;
    compute_co_result(sub_headers, n_sub, sub_data, n_samples,
                       cdp_i, headers_out, n_cmp, offset_0, cfg, &res);

    char prefix[700];
    snprintf(prefix, sizeof(prefix), "%s_off_%d", cfg->append, (int)offset_0);

    char mat_path[760];
    snprintf(mat_path, sizeof(mat_path), "%s.mat", prefix);
    write_mat_outputs(mat_path, &res, /*include_offset0=*/1, offset_0);
    write_su_outputs(prefix, &res, full->byte_order);

    co_result_free(&res);
    free(sub_data); free(sub_headers); free(cdp_i); free(headers_out);
    return 0;
}

/*==========================================================================
 * co_crs_multi_offsets -- reads the full volume once, then loops over
 * cfg->offsets[] via process_single_offset.
 *========================================================================*/
int co_crs_multi_offsets(const Config *cfg)
{
    printf("[INFO] Reading full volume from '%s'...\n", cfg->filename);

    SUDataset full;
    if (su_read(cfg->filename, cfg->input_endian, NULL, 0.0, 0.0, &full) != 0) return -1;
    if (full.n_traces == 0) {
        fprintf(stderr, "[ERROR] File '%s' contains no traces.\n", cfg->filename);
        su_dataset_free(&full);
        return -1;
    }

    int n_ok = 0;
    for (int i = 0; i < cfg->n_offsets; i++) {
        if (process_single_offset(cfg->offsets[i], &full, cfg) == 0) n_ok++;
    }

    printf("\nAll offsets processed successfully (%d/%d produced output).\n",
           n_ok, cfg->n_offsets);

    su_dataset_free(&full);
    return 0;
}
