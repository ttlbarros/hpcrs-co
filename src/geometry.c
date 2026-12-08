/*==============================================================================
 * geometry.c
 *
 * Common-offset (CO) geometry. For every trace, computes
 *   - x        : signed source-receiver distance (recomputed from the
 *                coordinates rather than taken from the 'offset' header);
 *   - delta_h  : half-offset difference to the reference half-offset h_x0;
 *   - delta_xm : signed midpoint distance to the reference CMP.
 * These quantities enter the CO-CRS traveltime used in kernel.c.
 *============================================================================*/

#include <math.h>
#include <stdlib.h>
#include "co_crs.h"

/* sign of v: -1, 0 or +1. */
static double dsign(double v)
{
    if (v > 0.0) return 1.0;
    if (v < 0.0) return -1.0;
    return 0.0;
}

void get_header_info_co(const SUHeader *headers, int n_headers,
                         double h_x0, double h_y0, int32_t cdp0,
                         double cdpx_binning, double cdpy_binning,
                         double *delta_h_out, double *delta_xm_out,
                         double *x_out, double *dt_out,
                         double *cdp_x0_out, double *cdp_y0_out)
{
    (void)h_y0; /* reserved for 3D geometries; not used in 2D */

    *dt_out = headers[0].dt * 1e-6;

    /* Coordinate scaling (scalco). As in the original MATLAB code, the
     * direction of the correction (divide if negative, multiply if
     * positive) is decided once for the whole trace set from the sum of
     * the scalco values, not trace by trace. */
    double sum_scalco = 0.0;
    for (int i = 0; i < n_headers; i++) sum_scalco += headers[i].scalco;

    double *sx = (double *)malloc(sizeof(double) * n_headers);
    double *gx = (double *)malloc(sizeof(double) * n_headers);
    double *sy = (double *)malloc(sizeof(double) * n_headers);
    double *gy = (double *)malloc(sizeof(double) * n_headers);
    double *cdp_x = (double *)malloc(sizeof(double) * n_headers);
    double *cdp_y = (double *)malloc(sizeof(double) * n_headers);

    for (int i = 0; i < n_headers; i++) {
        double s = headers[i].sx, g = headers[i].gx;
        double sya = headers[i].sy, gya = headers[i].gy;
        double abs_scalco = fabs((double)headers[i].scalco);

        if (sum_scalco < 0.0 && abs_scalco != 0.0) {
            s /= abs_scalco; g /= abs_scalco; sya /= abs_scalco; gya /= abs_scalco;
        } else if (sum_scalco > 0.0) {
            s *= abs_scalco; g *= abs_scalco; sya *= abs_scalco; gya *= abs_scalco;
        }
        sx[i] = s; gx[i] = g; sy[i] = sya; gy[i] = gya;

        double dx = g - s;
        double dy = gya - sya;
        x_out[i] = round(sqrt(dx * dx + dy * dy)) * dsign(dx);
        /* delta_h needs h_x0 subtracted; computed below once x is known */

        cdp_x[i] = (s + g) / 2.0;
        cdp_y[i] = (sya + gya) / 2.0;
    }

    double cdp_x0, cdp_y0;
    if (cdpx_binning == -1.0) {
        double sum_x = 0.0, sum_y = 0.0;
        int count = 0;
        for (int i = 0; i < n_headers; i++) {
            if (headers[i].cdp == cdp0) {
                sum_x += cdp_x[i];
                sum_y += cdp_y[i];
                count++;
            }
        }
        cdp_x0 = (count > 0) ? sum_x / count : 0.0;
        cdp_y0 = (count > 0) ? sum_y / count : 0.0;
    } else {
        cdp_x0 = cdpx_binning;
        cdp_y0 = cdpy_binning;
    }

    for (int i = 0; i < n_headers; i++) {
        double dxc = cdp_x[i] - cdp_x0;
        double dyc = cdp_y[i] - cdp_y0;
        delta_xm_out[i] = sqrt(dxc * dxc + dyc * dyc) * dsign(dxc);
        delta_h_out[i]  = (x_out[i] / 2.0) - h_x0;
    }

    *cdp_x0_out = cdp_x0;
    *cdp_y0_out = cdp_y0;

    free(sx); free(gx); free(sy); free(gy); free(cdp_x); free(cdp_y);
}
