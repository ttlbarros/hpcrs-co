/*==============================================================================
 * su_io.c
 *
 * Reading and writing SU files (little-endian). SUHeader (co_crs.h) is
 * packed to exactly 240 bytes, so each header is read or written with a
 * single fread()/fwrite(); the reserved bytes are passed through unchanged.
 *============================================================================*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "co_crs.h"

/* Verify at program startup that the compiler really packed SUHeader to
 * exactly 240 bytes with no hidden padding. This guards against building
 * on a toolchain/ABI where #pragma pack(1) is not honoured as expected. */
void su_check_header_size(void)
{
    if (sizeof(SUHeader) != SU_HEADER_SIZE) {
        fprintf(stderr,
            "[FATAL] SUHeader struct size is %zu bytes, expected %d bytes.\n"
            "        This usually means the compiler is inserting padding\n"
            "        despite #pragma pack(1). Aborting to avoid corrupt I/O.\n",
            sizeof(SUHeader), SU_HEADER_SIZE);
        exit(EXIT_FAILURE);
    }
}

void su_dataset_free(SUDataset *ds)
{
    if (!ds) return;
    free(ds->data);
    free(ds->headers);
    ds->data = NULL;
    ds->headers = NULL;
    ds->n_samples = 0;
    ds->n_traces = 0;
}

/* Value, as a double, of a header word used to select traces
 * ("offset" or "cdp"). */
static double header_field_value(const SUHeader *h, const char *name)
{
    if (strcmp(name, "offset") == 0) return (double)h->offset;
    if (strcmp(name, "cdp")    == 0) return (double)h->cdp;
    fprintf(stderr, "[FATAL] su_io: unsupported header word '%s' requested "
                     "for filtering.\n", name);
    exit(EXIT_FAILURE);
}

int su_read(const char *filename, const char *hw_name,
            double min_val, double max_val, SUDataset *out)
{
    FILE *f = fopen(filename, "rb");
    if (!f) {
        fprintf(stderr, "[ERROR] Could not open SU file '%s' for reading.\n", filename);
        return -1;
    }

    /* Read 'ns' (number of samples per trace) at byte offset 114, then
     * rewind to the start. */
    int16_t ns16;
    if (fseek(f, 114, SEEK_SET) != 0 || fread(&ns16, sizeof(ns16), 1, f) != 1) {
        fprintf(stderr, "[ERROR] File '%s' is empty or truncated.\n", filename);
        fclose(f);
        return -1;
    }
    fseek(f, 0, SEEK_SET);
    int n_samples = (int)ns16;
    if (n_samples <= 0) {
        fprintf(stderr, "[ERROR] Invalid ns=%d read from '%s'.\n", n_samples, filename);
        fclose(f);
        return -1;
    }

    size_t trace_bytes = (size_t)n_samples * sizeof(float);

    /* Growable buffers, doubling capacity as needed. */
    size_t cap = 1024;
    size_t n_traces = 0;
    SUHeader *headers = (SUHeader *)malloc(cap * sizeof(SUHeader));
    double   *data    = (double   *)malloc(cap * (size_t)n_samples * sizeof(double));
    float    *trace_buf = (float *)malloc(trace_bytes);
    if (!headers || !data || !trace_buf) {
        fprintf(stderr, "[ERROR] Out of memory while allocating read buffers.\n");
        free(headers); free(data); free(trace_buf); fclose(f);
        return -1;
    }

    SUHeader hdr;
    while (1) {
        size_t got = fread(&hdr, 1, SU_HEADER_SIZE, f);
        if (got < (size_t)SU_HEADER_SIZE) break; /* EOF or truncated tail */

        got = fread(trace_buf, 1, trace_bytes, f);
        if (got < trace_bytes) break; /* truncated trace data: stop */

        int keep = 1;
        if (hw_name) {
            double val = header_field_value(&hdr, hw_name);
            keep = (val >= min_val && val <= max_val);
        }
        if (!keep) continue;

        if (n_traces == cap) {
            /* Grow one buffer at a time and reassign immediately after each
             * successful realloc(), so that on failure we only ever free
             * pointers that are still valid (avoids a use-after-free if the
             * first realloc succeeds -- and thus invalidates the old
             * pointer -- while the second one fails). */
            size_t new_cap = cap * 2;

            SUHeader *h2 = (SUHeader *)realloc(headers, new_cap * sizeof(SUHeader));
            if (!h2) {
                fprintf(stderr, "[ERROR] Out of memory while growing header buffer.\n");
                free(headers); free(data); free(trace_buf); fclose(f);
                return -1;
            }
            headers = h2;

            double *d2 = (double *)realloc(data, new_cap * (size_t)n_samples * sizeof(double));
            if (!d2) {
                fprintf(stderr, "[ERROR] Out of memory while growing data buffer.\n");
                free(headers); free(data); free(trace_buf); fclose(f);
                return -1;
            }
            data = d2;

            cap = new_cap;
        }

        headers[n_traces] = hdr;
        double *dst = data + n_traces * (size_t)n_samples;
        for (int i = 0; i < n_samples; i++) dst[i] = (double)trace_buf[i];
        n_traces++;
    }

    free(trace_buf);
    fclose(f);

    if (n_traces == 0) {
        fprintf(stderr, "[WARN] No traces matched the requested filter in '%s'.\n", filename);
        free(headers);
        free(data);
        out->data = NULL;
        out->headers = NULL;
        out->n_samples = n_samples;
        out->n_traces = 0;
        return 0;
    }

    /* Shrink to fit (optional but tidy). */
    SUHeader *h_final = (SUHeader *)realloc(headers, n_traces * sizeof(SUHeader));
    double   *d_final = (double   *)realloc(data, n_traces * (size_t)n_samples * sizeof(double));
    out->headers   = h_final ? h_final : headers;
    out->data      = d_final ? d_final : data;
    out->n_samples = n_samples;
    out->n_traces  = (int)n_traces;

    printf("[INFO] Read %d traces (%d samples each) from '%s'.\n",
           out->n_traces, out->n_samples, filename);
    return 0;
}

int su_write(const char *filename, const double *data, int nt, int ntraces,
             const SUHeader *headers)
{
    FILE *f = fopen(filename, "wb");
    if (!f) {
        fprintf(stderr, "[ERROR] Could not open '%s' for writing.\n", filename);
        return -1;
    }

    float *trace_buf = (float *)malloc((size_t)nt * sizeof(float));
    if (!trace_buf) {
        fprintf(stderr, "[ERROR] Out of memory while writing '%s'.\n", filename);
        fclose(f);
        return -1;
    }

    for (int k = 0; k < ntraces; k++) {
        SUHeader hdr = headers[k];   /* copy of the input header */
        hdr.ns = (int16_t)nt;        /* number of output samples */

        if (fwrite(&hdr, 1, SU_HEADER_SIZE, f) != (size_t)SU_HEADER_SIZE) {
            fprintf(stderr, "[ERROR] Short write of header %d in '%s'.\n", k, filename);
            free(trace_buf); fclose(f);
            return -1;
        }

        const double *trace = data + (size_t)k * nt;
        for (int i = 0; i < nt; i++) trace_buf[i] = (float)trace[i];

        if (fwrite(trace_buf, sizeof(float), (size_t)nt, f) != (size_t)nt) {
            fprintf(stderr, "[ERROR] Short write of trace %d in '%s'.\n", k, filename);
            free(trace_buf); fclose(f);
            return -1;
        }
    }

    free(trace_buf);
    fclose(f);
    printf("[INFO] Wrote %d traces (%d samples each) to '%s'.\n", ntraces, nt, filename);
    return 0;
}
