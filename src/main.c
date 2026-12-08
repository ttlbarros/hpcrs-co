/*==============================================================================
 * main.c
 *
 * hpcrs_co: common-offset CRS attribute estimation and stacking.
 *
 * Usage:
 *     hpcrs_co <config_file.cfg>
 *
 * All run parameters are read from the configuration file (see
 * the .cfg files in examples/):
 *   - one offset_0 value: single-offset pipeline (co_crs_multipar), which
 *     reads only the required offset window from disk;
 *   - several comma-separated offset_0 values: multi-offset pipeline
 *     (co_crs_multi_offsets), which reads the whole volume once and reuses
 *     it for every offset.
 *============================================================================*/

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "co_crs.h"

/* Wall-clock helper. Using clock_gettime(CLOCK_MONOTONIC, ...) instead of
 * clock() because clock() reports aggregate CPU time across all threads on
 * glibc/Linux, which would look misleadingly large once OpenMP is enabled
 * (kernel.c parallelizes the per-time-sample DE search). */
static double wall_time_seconds(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void print_usage(const char *prog)
{
    fprintf(stderr,
        "Usage: %s <config_file.cfg>\n\n"
        "  <config_file.cfg>  Plain-text configuration file (key = value).\n"
        "                     See the .cfg files in examples/ for complete examples.\n",
        prog);
}

int main(int argc, char **argv)
{
    printf("==================================================================\n");
    printf(" hpcrs-co: common-offset CRS attribute estimation and stacking\n");
    printf("==================================================================\n");

    if (argc != 2) {
        print_usage(argv[0]);
        return EXIT_FAILURE;
    }

    /* Guard against any toolchain silently breaking the packed 240-byte
     * SU header layout before we trust it for binary I/O. */
    su_check_header_size();

    Config cfg;
    printf("[INFO] Loading configuration from '%s'...\n", argv[1]);
    if (config_load(argv[1], &cfg) != 0) {
        fprintf(stderr, "[FATAL] Failed to load configuration. Aborting.\n");
        return EXIT_FAILURE;
    }
    config_print(&cfg);

    double t_start = wall_time_seconds();
    int rc;

    if (cfg.n_offsets <= 1) {
        printf("[INFO] Single offset configured -> running the single-offset "
               "pipeline (co_crs_multipar).\n");
        rc = co_crs_multipar(&cfg);
    } else {
        printf("[INFO] %d offsets configured -> running the multi-offset "
               "pipeline (co_crs_multi_offsets).\n", cfg.n_offsets);
        rc = co_crs_multi_offsets(&cfg);
    }

    double elapsed = wall_time_seconds() - t_start;
    printf("[INFO] Total wall-clock time: %.3f s\n", elapsed);

    if (rc != 0) {
        fprintf(stderr, "[FATAL] Processing failed.\n");
        return EXIT_FAILURE;
    }

    printf("[INFO] Done.\n");
    return EXIT_SUCCESS;
}
