/**
 * QC thresholds of a kinetics fit. Each one flags a fit whose numbers a reviewer should not take at
 * face value; none of them changes the fit itself.
 */

/**
 * Least fraction of the bound response that must have dissociated by the end of the data for kd
 * (and so KD) to be read from it: 1 − exp(−kd·t_diss). Below 5 % the decay is a slope a drift
 * of a fraction of an RU could make, the common SPR guideline for a usable dissociation. Under it,
 * kd and KD are left empty and the status is `koff_unidentifiable`.
 */
export const MIN_DISSOCIATED_FRACTION = 0.05;

/**
 * When the association reaches 95 % of its plateau (t95 = 3 / k_obs) within this fraction of the
 * injection even at the lowest concentration, the curvature that separates ka from Rmax is all in
 * the first few samples: ka (and KD) are left empty and the status is `kon_unidentifiable`.
 */
export const MIN_RISING_FRACTION = 0.15;

/**
 * Baseline drift above this many RU per minute before the injection flags the cycle: the fit
 * assumes a flat baseline, and 0.3 RU/min over a 10-minute cycle is 3 RU, the size of a small
 * analyte's whole response.
 */
export const MAX_BASELINE_DRIFT_RU_PER_MIN = 0.3;

/**
 * Residual RMS of the fit above this fraction of the largest response marks the fit `poor_fit`:
 * the model does not describe the curves (a wrong model, a mis-set injection window, an artefact).
 */
export const MAX_RELATIVE_RESIDUAL = 0.05;

/**
 * A KD above this multiple of the highest concentration tested is beyond what the series can
 * measure: even the top cycle binds under a tenth of its sites, so the curves show no binding to
 * fit. ka, kd and KD are left empty and the status is `no_binding`.
 */
export const MAX_KD_OVER_TOP_CONCENTRATION = 10;

/**
 * A fitted Rmax under this multiple of the fit's residual RMS is binding the fit cannot tell from
 * its own misfit (the 3σ detection limit): a series of bulk shifts that return to baseline at once
 * is fitted as a sub-nanomolar KD with an Rmax of a few RU. ka, kd and KD are left empty and the
 * status is `no_binding`.
 */
export const MIN_RMAX_OVER_RESIDUAL = 3;
