/*==============================================================================
 * config_parser.c
 *
 * Reads a plain-text "key = value" configuration file into a Config struct
 * (see co_crs.h).
 *
 * File format:
 *   - one "key = value" assignment per line
 *   - blank lines are ignored
 *   - '#' starts a comment that runs to the end of the line
 *   - numeric lists (e.g. K1Lim, offset_0) are comma-separated:
 *         K1Lim = -1e-3, 1e-3
 *         offset_0 = 10.0, 30.0, 50.0     (multi-offset mode)
 *
 * See the .cfg files in examples/ for complete examples.
 *============================================================================*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include "co_crs.h"

/* Strip a trailing '#' comment (if any), then trim leading/trailing
 * whitespace in place. Returns pointer to the (possibly shortened) start
 * of the string within the buffer. */
static char *clean_line(char *line)
{
    char *hash = strchr(line, '#');
    if (hash) *hash = '\0';

    /* trim trailing whitespace/newline */
    size_t len = strlen(line);
    while (len > 0 && isspace((unsigned char)line[len - 1])) line[--len] = '\0';

    /* trim leading whitespace */
    char *start = line;
    while (*start && isspace((unsigned char)*start)) start++;
    return start;
}

static void trim_inplace(char *s)
{
    /* leading */
    char *start = s;
    while (*start && isspace((unsigned char)*start)) start++;
    if (start != s) memmove(s, start, strlen(start) + 1);
    /* trailing */
    size_t len = strlen(s);
    while (len > 0 && isspace((unsigned char)s[len - 1])) s[--len] = '\0';
}

/* Parse a comma-separated list of doubles from 'value' into out[], up to
 * max_count entries. Returns the number parsed. */
static int parse_double_list(const char *value, double *out, int max_count)
{
    char buf[1024];
    strncpy(buf, value, sizeof(buf) - 1);
    buf[sizeof(buf) - 1] = '\0';

    int count = 0;
    char *tok = strtok(buf, ",");
    while (tok && count < max_count) {
        trim_inplace(tok);
        out[count++] = atof(tok);
        tok = strtok(NULL, ",");
    }
    return count;
}

/* DE population/generation counts must be whole numbers representable by
 * the int indices used in the optimizer. Unlike atoi(), do not silently
 * truncate a fractional count or treat a malformed value as zero. */
static int parse_count(const char *text, int minimum, int *out)
{
    char *end;
    errno = 0;
    long value = strtol(text, &end, 10);
    if (end == text || *end != '\0' || errno == ERANGE ||
        value < minimum || value > INT_MAX) return -1;
    *out = (int)value;
    return 0;
}

/* Field-presence tracking, purely to warn the user about anything they
 * forgot to set. */
typedef struct {
    int filename, append, offset_0, ap_h, ap_xm, fCMP, lCMP, L;
    int vs, vg, K1, K2, K3, K4, K5, Np, CR, F, iter_max;
} SeenFlags;

int config_load(const char *path, Config *cfg)
{
    FILE *f = fopen(path, "r");
    if (!f) {
        fprintf(stderr, "[ERROR] Could not open configuration file '%s'.\n", path);
        return -1;
    }

    memset(cfg, 0, sizeof(*cfg));
    cfg->seed = 0; /* 0 => seed from time(NULL) at run time */

    SeenFlags seen;
    memset(&seen, 0, sizeof(seen));

    char raw_line[2048];
    int lineno = 0;

    while (fgets(raw_line, sizeof(raw_line), f)) {
        lineno++;
        char *line = clean_line(raw_line);
        if (*line == '\0') continue;

        char *eq = strchr(line, '=');
        if (!eq) {
            fprintf(stderr, "[WARN] config: ignoring malformed line %d (no '='): \"%s\"\n",
                    lineno, line);
            continue;
        }
        *eq = '\0';
        char *key = line;
        char *value = eq + 1;
        trim_inplace(key);
        trim_inplace(value);

        if (strcmp(key, "filename") == 0) {
            snprintf(cfg->filename, sizeof(cfg->filename), "%s", value);
            seen.filename = 1;
        } else if (strcmp(key, "append") == 0) {
            snprintf(cfg->append, sizeof(cfg->append), "%s", value);
            seen.append = 1;
        } else if (strcmp(key, "offset_0") == 0) {
            cfg->n_offsets = parse_double_list(value, cfg->offsets, 256);
            seen.offset_0 = 1;
        } else if (strcmp(key, "ap_h") == 0) {
            cfg->ap_h = atof(value); seen.ap_h = 1;
        } else if (strcmp(key, "ap_xm") == 0) {
            cfg->ap_xm = atof(value); seen.ap_xm = 1;
        } else if (strcmp(key, "fCMP") == 0) {
            cfg->fCMP = atoi(value); seen.fCMP = 1;
        } else if (strcmp(key, "lCMP") == 0) {
            cfg->lCMP = atoi(value); seen.lCMP = 1;
        } else if (strcmp(key, "L") == 0) {
            cfg->L = atoi(value); seen.L = 1;
        } else if (strcmp(key, "vs") == 0) {
            cfg->vs = atof(value); seen.vs = 1;
        } else if (strcmp(key, "vg") == 0) {
            cfg->vg = atof(value); seen.vg = 1;
        } else if (strcmp(key, "K1Lim") == 0) {
            parse_double_list(value, cfg->K1Lim, 2); seen.K1 = 1;
        } else if (strcmp(key, "K2Lim") == 0) {
            parse_double_list(value, cfg->K2Lim, 2); seen.K2 = 1;
        } else if (strcmp(key, "K3Lim") == 0) {
            parse_double_list(value, cfg->K3Lim, 2); seen.K3 = 1;
        } else if (strcmp(key, "K4Lim") == 0) {
            parse_double_list(value, cfg->K4Lim, 2); seen.K4 = 1;
        } else if (strcmp(key, "K5Lim") == 0) {
            parse_double_list(value, cfg->K5Lim, 2); seen.K5 = 1;
        } else if (strcmp(key, "Np") == 0) {
            if (parse_count(value, 1, &cfg->Np) != 0) {
                fprintf(stderr, "[ERROR] config: 'Np' must be a positive integer (line %d).\n", lineno);
                fclose(f);
                return -1;
            }
            seen.Np = 1;
        } else if (strcmp(key, "CR") == 0) {
            cfg->CR = atof(value); seen.CR = 1;
        } else if (strcmp(key, "F") == 0) {
            cfg->F = atof(value); seen.F = 1;
        } else if (strcmp(key, "iter_max") == 0) {
            if (parse_count(value, 0, &cfg->iter_max) != 0) {
                fprintf(stderr, "[ERROR] config: 'iter_max' must be a nonnegative integer (line %d).\n", lineno);
                fclose(f);
                return -1;
            }
            seen.iter_max = 1;
        } else if (strcmp(key, "seed") == 0) {
            cfg->seed = (unsigned int)strtoul(value, NULL, 10);
        } else {
            fprintf(stderr, "[WARN] config: unknown key '%s' at line %d (ignored)\n", key, lineno);
        }
    }
    fclose(f);

    int ok = 1;
    #define REQUIRE(flag, name) do { if (!(flag)) { \
        fprintf(stderr, "[ERROR] config: required key '%s' is missing.\n", name); ok = 0; } } while (0)
    REQUIRE(seen.filename, "filename");
    REQUIRE(seen.append,   "append");
    REQUIRE(seen.offset_0, "offset_0");
    REQUIRE(seen.ap_h,     "ap_h");
    REQUIRE(seen.ap_xm,    "ap_xm");
    REQUIRE(seen.fCMP,     "fCMP");
    REQUIRE(seen.lCMP,     "lCMP");
    REQUIRE(seen.L,        "L");
    REQUIRE(seen.vs,       "vs");
    REQUIRE(seen.vg,       "vg");
    REQUIRE(seen.K1,       "K1Lim");
    REQUIRE(seen.K2,       "K2Lim");
    REQUIRE(seen.K3,       "K3Lim");
    REQUIRE(seen.K4,       "K4Lim");
    REQUIRE(seen.K5,       "K5Lim");
    REQUIRE(seen.Np,       "Np");
    REQUIRE(seen.CR,       "CR");
    REQUIRE(seen.F,        "F");
    REQUIRE(seen.iter_max, "iter_max");
    #undef REQUIRE

    if (cfg->n_offsets < 1) {
        fprintf(stderr, "[ERROR] config: 'offset_0' must list at least one value.\n");
        ok = 0;
    }

    /* DE/rand/1 needs three distinct donors, all different from the
     * current individual. A zero-generation run never selects donors. */
    if (seen.Np && seen.iter_max && cfg->iter_max > 0 && cfg->Np < 4) {
        fprintf(stderr, "[ERROR] config: 'Np' must be at least 4 when iter_max is positive.\n");
        ok = 0;
    }

    return ok ? 0 : -1;
}

void config_print(const Config *cfg)
{
    printf("---------------------------------------------------------------\n");
    printf("[CONFIG] Input SU file       : %s\n", cfg->filename);
    printf("[CONFIG] Output prefix       : %s\n", cfg->append);
    printf("[CONFIG] Offsets (n=%d)      : ", cfg->n_offsets);
    for (int i = 0; i < cfg->n_offsets; i++) printf("%g%s", cfg->offsets[i], (i + 1 < cfg->n_offsets) ? ", " : "");
    printf("\n");
    printf("[CONFIG] Apertures (h, xm)   : %g, %g\n", cfg->ap_h, cfg->ap_xm);
    printf("[CONFIG] CMP range [fCMP,lCMP]: [%d, %d]\n", cfg->fCMP, cfg->lCMP);
    printf("[CONFIG] Half-window length L : %d (window size = %d samples)\n", cfg->L, 2 * cfg->L + 1);
    printf("[CONFIG] Velocities (vs, vg)  : %g, %g\n", cfg->vs, cfg->vg);
    printf("[CONFIG] K1Lim                : [%g, %g]\n", cfg->K1Lim[0], cfg->K1Lim[1]);
    printf("[CONFIG] K2Lim                : [%g, %g]\n", cfg->K2Lim[0], cfg->K2Lim[1]);
    printf("[CONFIG] K3Lim                : [%g, %g]\n", cfg->K3Lim[0], cfg->K3Lim[1]);
    printf("[CONFIG] K4Lim                : [%g, %g]\n", cfg->K4Lim[0], cfg->K4Lim[1]);
    printf("[CONFIG] K5Lim                : [%g, %g]\n", cfg->K5Lim[0], cfg->K5Lim[1]);
    printf("[CONFIG] DE population Np     : %d\n", cfg->Np);
    printf("[CONFIG] DE crossover CR      : %g\n", cfg->CR);
    printf("[CONFIG] DE mutation F        : %g\n", cfg->F);
    printf("[CONFIG] DE max iterations    : %d\n", cfg->iter_max);
    printf("[CONFIG] PRNG seed            : %u%s\n", cfg->seed, cfg->seed == 0 ? " (0 => derived from current time)" : "");
    printf("---------------------------------------------------------------\n");
}
