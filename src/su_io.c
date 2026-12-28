/*==============================================================================
 * su_io.c
 *
 * Read fixed-length SU traces and write SU output in the input byte order.
 *============================================================================*/

#include <stddef.h>
#include <stdio.h>
#include <sys/types.h>
#include <stdlib.h>
#include <string.h>
#include "co_crs.h"

static SUByteOrder native_order(void)
{
    const uint16_t one = 1;
    return *(const unsigned char *)&one ? SU_LITTLE : SU_BIG;
}

static void swap_words(void *buffer, size_t bytes, size_t width)
{
    unsigned char *p = buffer;
    for (size_t i = 0; i < bytes; i += width) {
        for (size_t j = 0; j < width / 2; j++) {
            unsigned char tmp = p[i + j];
            p[i + j] = p[i + width - 1 - j];
            p[i + width - 1 - j] = tmp;
        }
    }
}

/* Each interval of the packed header consists entirely of 2- or 4-byte
 * words. Work on their object representation, including float bit patterns. */
static void swap_header(SUHeader *h)
{
    static const struct { size_t end, width; } groups[] = {
        {offsetof(SUHeader, trid), 4},   {offsetof(SUHeader, offset), 2},
        {offsetof(SUHeader, scalel), 4}, {offsetof(SUHeader, sx), 2},
        {offsetof(SUHeader, counit), 4}, {offsetof(SUHeader, d1), 2},
        {offsetof(SUHeader, mark), 4},   {sizeof(SUHeader), 2}
    };
    size_t start = 0;
    for (size_t i = 0; i < sizeof(groups) / sizeof(groups[0]); i++) {
        swap_words((unsigned char *)h + start, groups[i].end - start, groups[i].width);
        start = groups[i].end;
    }
}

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

int su_read(const char *filename, SUByteOrder order, const char *hw_name,
            double min_val, double max_val, SUDataset *out)
{
    FILE *f = fopen(filename, "rb");
    if (!f) {
        fprintf(stderr, "[ERROR] Could not open SU file '%s' for reading.\n", filename);
        return -1;
    }

    unsigned char raw_ns[2];
    off_t size;
    if (fseeko(f, 0, SEEK_END) || (size = ftello(f)) < SU_HEADER_SIZE ||
        fseeko(f, offsetof(SUHeader, ns), SEEK_SET) ||
        fread(raw_ns, 1, sizeof(raw_ns), f) != sizeof(raw_ns) ||
        fseeko(f, 0, SEEK_SET)) {
        fprintf(stderr, "[ERROR] Cannot read a complete SU header from '%s'.\n", filename);
        fclose(f);
        return -1;
    }
    const int ns_le = raw_ns[0] | (raw_ns[1] << 8);
    const int ns_be = (raw_ns[0] << 8) | raw_ns[1];
    int little = order != SU_BIG && ns_le && size % (SU_HEADER_SIZE + 4 * ns_le) == 0;
    int big = order != SU_LITTLE && ns_be && size % (SU_HEADER_SIZE + 4 * ns_be) == 0;
    if (!little && !big) {
        fprintf(stderr, "[ERROR] File size does not match the SU trace length in '%s'.\n", filename);
        fclose(f);
        return -1;
    }
    if (little && big) {
        fprintf(stderr, "[ERROR] Ambiguous SU byte order in '%s'; set input_endian = little or big.\n",
                filename);
        fclose(f);
        return -1;
    }
    order = little ? SU_LITTLE : SU_BIG;
    int n_samples = little ? ns_le : ns_be;
    size_t trace_bytes = (size_t)n_samples * sizeof(float);
    off_t records = size / (off_t)(SU_HEADER_SIZE + trace_bytes);
    int swap = order != native_order();

    /* Growable buffers, no larger than the input when it has few traces. */
    size_t cap = records < 1024 ? (size_t)records : 1024;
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
    for (off_t record = 0; record < records; record++) {
        if (fread(&hdr, 1, SU_HEADER_SIZE, f) != SU_HEADER_SIZE ||
            fread(trace_buf, 1, trace_bytes, f) != trace_bytes) {
            fprintf(stderr, "[ERROR] Could not read a complete trace from '%s'.\n", filename);
            free(headers); free(data); free(trace_buf); fclose(f);
            return -1;
        }
        if (swap) swap_header(&hdr);
        if (hdr.ns != n_samples) {
            fprintf(stderr, "[ERROR] Inconsistent SU trace length in '%s'.\n", filename);
            free(headers); free(data); free(trace_buf); fclose(f);
            return -1;
        }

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

        if (swap) swap_words(trace_buf, trace_bytes, sizeof(float));
        headers[n_traces] = hdr;
        double *dst = data + n_traces * (size_t)n_samples;
        for (int i = 0; i < n_samples; i++) dst[i] = (double)trace_buf[i];
        n_traces++;
    }

    free(trace_buf);
    fclose(f);

    out->byte_order = order;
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
             const SUHeader *headers, SUByteOrder order)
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

    int swap = order != native_order();
    for (int k = 0; k < ntraces; k++) {
        SUHeader hdr = headers[k];   /* copy of the input header */
        hdr.ns = (uint16_t)nt;        /* number of output samples */

        if (swap) swap_header(&hdr);
        if (fwrite(&hdr, 1, SU_HEADER_SIZE, f) != (size_t)SU_HEADER_SIZE) {
            fprintf(stderr, "[ERROR] Short write of header %d in '%s'.\n", k, filename);
            free(trace_buf); fclose(f);
            return -1;
        }

        const double *trace = data + (size_t)k * nt;
        for (int i = 0; i < nt; i++) trace_buf[i] = (float)trace[i];

        if (swap) swap_words(trace_buf, (size_t)nt * sizeof(float), sizeof(float));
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
