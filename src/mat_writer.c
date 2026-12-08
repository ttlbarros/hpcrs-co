/*==============================================================================
 * mat_writer.c
 *
 * Minimal MATLAB Level-5 (.mat) writer: real double-precision 2D matrices,
 * written uncompressed into a single file. It does not implement the full
 * MAT v5 specification (no compression, cells, structs, complex or sparse
 * matrices). The files open in MATLAB, GNU Octave and with
 * scipy.io.loadmat().
 *
 * MAT v5 layout (real double matrix only):
 *   [128-byte file header: 116B text, 8B subsystem offset, 2B version,
 *    2B endian indicator "MI"]
 *   for each variable:
 *     [8B tag: type=miMATRIX(14), size=N]
 *       [8B tag: type=miUINT32(6), size=8]  [8B array flags: class, 0]
 *       [8B tag: type=miINT32(5), size=8]   [8B dims: rows, cols]
 *       [8B tag: type=miINT8(1),  size=L]   [L bytes name, padded to 8B]
 *       [8B tag: type=miDOUBLE(9),size=M]   [M bytes column-major doubles]
 *============================================================================*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#include "co_crs.h"

#define MI_INT8    1
#define MI_INT32   5
#define MI_UINT32  6
#define MI_DOUBLE  9
#define MI_MATRIX  14
#define MX_DOUBLE_CLASS 6

struct MatWriter {
    FILE *f;
};

/* Round n up to the next multiple of 8 (MAT v5 elements are 64-bit aligned). */
static size_t padded_len(size_t n) { return ((n + 7) / 8) * 8; }

static void write_i32(FILE *f, int32_t v) { fwrite(&v, sizeof(v), 1, f); }
static void write_u32(FILE *f, uint32_t v) { fwrite(&v, sizeof(v), 1, f); }

static void write_tag(FILE *f, int32_t type, int32_t nbytes)
{
    write_i32(f, type);
    write_i32(f, nbytes);
}

static void write_padded(FILE *f, const void *data, size_t n)
{
    static const char zeros[8] = { 0 };
    fwrite(data, 1, n, f);
    size_t pad = padded_len(n) - n;
    if (pad) fwrite(zeros, 1, pad, f);
}

MatWriter *mat_open(const char *filename)
{
    FILE *f = fopen(filename, "wb");
    if (!f) {
        fprintf(stderr, "[ERROR] Could not open '%s' for writing (MAT file).\n", filename);
        return NULL;
    }

    /* --- 128-byte MAT v5 file header --- */
    char header[128];
    memset(header, ' ', sizeof(header));

    time_t now = time(NULL);
    struct tm tmv;
    localtime_r(&now, &tmv);
    char datebuf[64];
    strftime(datebuf, sizeof(datebuf), "%a %b %d %H:%M:%S %Y", &tmv);

    char desc[256];
    int n = snprintf(desc, sizeof(desc),
                      "MATLAB 5.0 MAT-file, Platform: hpcrs-co, Created by hpcrs_co on %s",
                      datebuf);
    if (n > 116) n = 116;
    memcpy(header, desc, (size_t)n);

    memset(header + 116, 0, 8);     /* subsystem data offset: unused */
    header[124] = 0x00;             /* version = 0x0100, little-endian bytes */
    header[125] = 0x01;
    /* Endian indicator: empirically (verified against scipy.io.savemat()
     * output), a little-endian writer stores this two-character field as
     * "IM", not the "MI" one might expect from a literal reading of the
     * spec text. Readers use whichever of the two bytes is 'I' to figure
     * out which byte of the version field (124/125) holds the major
     * version number, so this must match exactly. */
    header[126] = 'I';
    header[127] = 'M';

    fwrite(header, 1, sizeof(header), f);

    MatWriter *mw = (MatWriter *)malloc(sizeof(MatWriter));
    mw->f = f;
    return mw;
}

int mat_write_matrix(MatWriter *mw, const char *varname,
                      const double *data, int rows, int cols)
{
    if (!mw || !mw->f) return -1;
    FILE *f = mw->f;

    size_t namelen = strlen(varname);
    size_t namelen_padded = padded_len(namelen);
    size_t numel = (size_t)rows * (size_t)cols;
    size_t data_bytes = numel * sizeof(double); /* always a multiple of 8 */

    int32_t content_size =
        (int32_t)(8 + 8) +                          /* array flags subelement */
        (int32_t)(8 + 8) +                          /* dimensions subelement (2D) */
        (int32_t)(8 + namelen_padded) +              /* array name subelement */
        (int32_t)(8 + data_bytes);                   /* real data subelement */

    /* Outer miMATRIX tag */
    write_tag(f, MI_MATRIX, content_size);

    /* Array flags: word0 = class (mxDOUBLE_CLASS, real, non-logical),
     * word1 = reserved (0) */
    write_tag(f, MI_UINT32, 8);
    write_u32(f, MX_DOUBLE_CLASS);
    write_u32(f, 0);

    /* Dimensions array: rows, cols */
    write_tag(f, MI_INT32, 8);
    write_i32(f, rows);
    write_i32(f, cols);

    /* Array name */
    write_tag(f, MI_INT8, (int32_t)namelen);
    write_padded(f, varname, namelen);

    /* Real data, converted from row-major C layout to MATLAB's
     * column-major layout. */
    write_tag(f, MI_DOUBLE, (int32_t)data_bytes);
    if (numel > 0) {
        double *colmajor = (double *)malloc(data_bytes);
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < cols; j++)
                colmajor[(size_t)j * rows + i] = data[(size_t)i * cols + j];
        fwrite(colmajor, sizeof(double), numel, f);
        free(colmajor);
    }

    return 0;
}

int mat_write_scalar(MatWriter *mw, const char *varname, double value)
{
    return mat_write_matrix(mw, varname, &value, 1, 1);
}

void mat_close(MatWriter *mw)
{
    if (!mw) return;
    if (mw->f) fclose(mw->f);
    free(mw);
}
