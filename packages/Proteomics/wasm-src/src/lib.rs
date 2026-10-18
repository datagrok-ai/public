//! The Proteomics plugin's statistics: limma and DEqMS differential expression, vsn
//! normalization and the Student t tail, from Crux's clean-room MIT crates. Matrices are
//! row-major (proteins × samples) with NaN for a missing value.

use moderated::dist::pt_upper;
use moderated::{ebayes, lm_fit, p_adjust, Adjust, EBayesOpts, Matrix, Weights};
use wasm_bindgen::prelude::*;

fn js<E: std::fmt::Display>(e: E) -> JsError {
    JsError::new(&e.to_string())
}

/// Group 2 vs group 1, the first `n_group1` samples: limma's `lmFit` + `eBayes`, or DEqMS's
/// `spectraCounteBayes` when `counts` (one peptide count per protein) is not empty. Returns
/// logFC, p-values and BH-adjusted p-values, concatenated; NaN where a protein is untested.
#[wasm_bindgen(js_name = twoGroupDE)]
pub fn two_group_de(expr: &[f64], n_samples: usize, n_group1: usize, counts: &[f64]) -> Result<Vec<f64>, JsError> {
    let n = expr.len() / n_samples;
    let y = Matrix::new(n, n_samples, expr.to_vec()).map_err(js)?;
    let design = Matrix::new(n_samples, 2, (0..n_samples).flat_map(|s| [1.0, if s < n_group1 { 0.0 } else { 1.0 }]).collect())
        .map_err(js)?;
    let fit = lm_fit(&y, &design, &Weights::None, None).map_err(js)?;
    let p = if counts.is_empty() {
        ebayes(&fit, &EBayesOpts::default()).map_err(js)?.p_value.col(1)
    } else {
        // Each protein gets its own trend value; DEqMS 1.30 recycles them by position when some
        // protein has no residual df, which pairs most proteins with another protein's prior.
        let opts = deqms::DeqmsOpts { recycle_fitted: false };
        deqms::spectra_count_ebayes(&fit, counts, &opts).map_err(js)?.sca_p.col(1)
    };
    let adj = p_adjust(&p, Adjust::Bh);
    let mut out = fit.coefficients.col(1);
    out.extend_from_slice(&p);
    out.extend_from_slice(&adj);
    Ok(out)
}

/// vsn's `justvsn`: glog2 values of raw (linear) intensities, `n_samples` per row.
#[wasm_bindgen]
pub fn vsn(x: &[f64], n_samples: usize) -> Result<Vec<f64>, JsError> {
    let m = vsn::Matrix::new(x, x.len() / n_samples, n_samples).map_err(js)?;
    Ok(vsn::justvsn(&m, None, &vsn::VsnOptions::default()).map_err(js)?.0)
}

/// Two-sided Student t p-values, `2 * pt(-abs(t), df)`, elementwise; NaN where t or df is.
#[wasm_bindgen(js_name = studentTTwoSided)]
pub fn student_t_two_sided(t: &[f64], df: &[f64]) -> Vec<f64> {
    t.iter()
        .zip(df)
        .map(|(&t, &d)| if t.is_nan() || d.is_nan() { f64::NAN } else { (2.0 * pt_upper(t.abs(), d)).min(1.0) })
        .collect()
}
