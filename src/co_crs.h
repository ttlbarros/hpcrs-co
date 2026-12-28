/*==============================================================================
 * co_crs.h
 *
 * hpcrs-co: common-offset common-reflection-surface (CO-CRS) attribute
 * estimation and stacking.
 *
 * This header declares:
 *   - the 240-byte SU trace header (SUHeader);
 *   - the run configuration (Config), read from a plain-text file
 *     (config_parser.c);
 *   - the modules of the program: SU I/O, CO geometry, the coherence kernel
 *     with the differential-evolution search, the MAT-file writer and the
 *     processing pipelines.
 *
 * PORTABILITY NOTE:
 *   Seismic Unix headers are packed to 240 bytes. The reader detects the
 *   file byte order and converts header words and IEEE 32-bit samples to
 *   native order; SU outputs use the input byte order.
 *============================================================================*/

#ifndef CO_CRS_H
#define CO_CRS_H

#include <stdint.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------------------
 * Standard Seismic Unix trace header (CWP segy.h, default SU layout).
 * Integer and floating-point words are contiguous within each group.
 *----------------------------------------------------------------------*/
#pragma pack(push, 1)
typedef struct {
    int32_t tracl, tracr, fldr, tracf, ep, cdp, cdpt;
    int16_t trid, nvs, nhs, duse;
    int32_t offset, gelev, selev, sdepth, gdel, sdel, swdep, gwdep;
    int16_t scalel, scalco;
    int32_t sx, sy, gx, gy;
    int16_t counit, wevel, swevel, sut, gut, sstat, gstat, tstat, laga, lagb, delrt, muts, mute;
    uint16_t ns, dt;
    int16_t gain, igc, igi, corr, sfs, sfe, slen, styp, stas;
    int16_t stae, tatyp, afilf, afils, nofilf, nofils, lcf, hcf, lcs, hcs, year, day;
    int16_t hour, minute, sec, timbas, trwf, grnors, grnofr, grnlof, gaps, otrav;
    float d1, f1, d2, f2, ungpow, unscale;
    int32_t ntr;
    int16_t mark, shortpad, unass[14];
} SUHeader;
#pragma pack(pop)

#define SU_HEADER_SIZE 240

typedef enum { SU_AUTO, SU_LITTLE, SU_BIG } SUByteOrder;

/* Compile-time-ish sanity check helper (called once at startup, see su_io.c) */
void su_check_header_size(void);

/*------------------------------------------------------------------------
 * In-memory SU dataset: a 2D trace matrix (samples x traces, column-major
 * i.e. one trace is contiguous) plus
 * one SUHeader per trace.
 *----------------------------------------------------------------------*/
typedef struct {
    double  *data;      /* size n_samples * n_traces, trace k = data + k*n_samples */
    SUHeader *headers;  /* size n_traces */
    int n_samples;
    int n_traces;
    SUByteOrder byte_order;
} SUDataset;

void su_dataset_free(SUDataset *ds);

/*------------------------------------------------------------------------
 * Run configuration (see config_parser.c and the .cfg files in examples/).
 *----------------------------------------------------------------------*/
typedef struct {
    SUByteOrder input_endian; /* SU_AUTO ordinarily, or an explicit override */
    char   filename[512];   /* input .su file */
    char   append[512];     /* output filename prefix */

    /* Offset(s) of interest. If n_offsets > 1, the pipeline runs in
     * multi-offset mode (co_crs_multi_offsets): the whole volume is read
     * once and re-used for every offset_0 in the list. If n_offsets == 1,
     * the pipeline runs in single-offset mode (co_crs_multipar): only the
     * needed offset window is read from disk. */
    double offsets[256];
    int    n_offsets;

    double ap_h;
    double ap_xm;
    int    fCMP;
    int    lCMP;
    int    L;

    double vs;
    double vg;

    /* Search ranges for the 5 CRS parameters K1..K5, each [min, max] */
    double K1Lim[2], K2Lim[2], K3Lim[2], K4Lim[2], K5Lim[2];

    /* Differential Evolution parameters */
    int    Np;
    double CR;
    double F;
    int    iter_max;

    /* Optional PRNG seed (0 => seed from time(NULL)) */
    unsigned int seed;
} Config;

int config_load(const char *path, Config *cfg); /* returns 0 on success */
void config_print(const Config *cfg);           /* verbose dump, English */

/*------------------------------------------------------------------------
 * SU I/O (su_io.c)
 *----------------------------------------------------------------------*/

/* Read an SU file, optionally keeping only the traces whose header word
 * hw_name ("offset" or "cdp") lies in [min_val, max_val]. Pass
 * hw_name = NULL to read every trace. */
int su_read(const char *filename, SUByteOrder order, const char *hw_name,
            double min_val, double max_val, SUDataset *out);

/* Write ntraces traces of nt samples each, one output header per trace
 * (headers[k] is copied and its 'ns' field is set to nt). */
int su_write(const char *filename, const double *data, int nt, int ntraces,
             const SUHeader *headers, SUByteOrder order);

/*------------------------------------------------------------------------
 * CO geometry (geometry.c)
 *----------------------------------------------------------------------*/

/* All output arrays must be pre-allocated with n_headers doubles
 * (delta_h_out, delta_xm_out, x_out). cdpx_binning/cdpy_binning: pass
 * -1.0/-1.0 to centre on the mean midpoint of the traces of CMP cdp0. */
void get_header_info_co(const SUHeader *headers, int n_headers,
                         double h_x0, double h_y0, int32_t cdp0,
                         double cdpx_binning, double cdpy_binning,
                         double *delta_h_out, double *delta_xm_out,
                         double *x_out, double *dt_out,
                         double *cdp_x0_out, double *cdp_y0_out);

/*------------------------------------------------------------------------
 * Coherence kernel and differential-evolution search (kernel.c)
 *----------------------------------------------------------------------*/

/* Small, fast PRNG (xorshift32). Each time sample gets its own stream,
 * seeded from (seed, sample index), so the results do not depend on the
 * number of threads or on the scheduling order. */
typedef struct { uint32_t state; } RngState;
void   rng_seed(RngState *r, uint32_t seed);
double rng_uniform01(RngState *r);          /* uniform in [0, 1) */
int    rng_randint(RngState *r, int n);     /* uniform integer in [0, n) */

/* Coherency (semblance) time-window builder. Fills 's' (Nwt x Nh, row
 * s[ig][ih]) by NMO/CRS-correcting and interpolating each valid trace, and
 * accumulates the central (ig==0) stacked sample. Returns via out params. */
void windowing_crs_co(int L, double t0, double dt,
                       double K1, double K2, double K3, double K4, double K5,
                       const double *delta_h, const double *delta_xm,
                       const double *data, int n_samples, int n_traces,
                       double *s /* Nwt*Nh, row-major: s[ig*Nh+ih] */,
                       int Nh, double ap_h, double ap_xm,
                       double *n_traces_used_out, double *d_stk_out);

/* Semblance coefficient for a given window 's' (Nwt x Nx, row-major). */
double semblance(const double *s, double n_traces, int Nx, int Nwt);

/* Differential Evolution search over (K1..K5) for every time sample.
 * data_trace_out/coher_trace_out must have n_samples doubles each;
 * params_out must have 5*n_samples doubles, with params_out[p*n_samples+i]
 * = best K(p+1) for sample i. */
void run_differential_evolution(const double *data, double dt, int n_samples,
                                 int L,
                                 const double *delta_h, double ap_h,
                                 const double *delta_xm, double ap_xm,
                                 int n_traces,
                                 const double search_range[5][2],
                                 int iter_max, int Np, double CR, double F,
                                 unsigned int base_seed,
                                 double *data_trace_out, double *coher_trace_out,
                                 double *params_out);

/*------------------------------------------------------------------------
 * Minimal MATLAB v5 .mat writer (mat_writer.c): real double 2D matrices,
 * uncompressed.
 *----------------------------------------------------------------------*/

typedef struct MatWriter MatWriter;

MatWriter *mat_open(const char *filename); /* NULL on failure */
/* data is a row-major C array with 'rows' rows and 'cols' columns
 * (data[i*cols+j] == element (i,j)); it is transposed internally into
 * MATLAB's column-major storage. */
int mat_write_matrix(MatWriter *mw, const char *varname,
                      const double *data, int rows, int cols);
/* Convenience: write a 1x1 scalar. */
int mat_write_scalar(MatWriter *mw, const char *varname, double value);
void mat_close(MatWriter *mw);

/*------------------------------------------------------------------------
 * Processing pipelines (co_crs_process.c)
 *----------------------------------------------------------------------*/

/* Single-offset pipeline: reads only the needed offset window from disk. */
int co_crs_multipar(const Config *cfg);

/* Multi-offset pipeline: reads the whole volume once, then loops over
 * cfg->offsets[0..n_offsets-1] in memory. */
int co_crs_multi_offsets(const Config *cfg);

/* Processes one offset against an already-loaded full dataset. Returns 0
 * on success, non-zero if this offset produced no CMPs. */
int process_single_offset(double offset_0, const SUDataset *full,
                           const Config *cfg);

#ifdef __cplusplus
}
#endif

#endif /* CO_CRS_H */
