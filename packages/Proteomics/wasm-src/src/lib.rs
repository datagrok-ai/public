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

/// ComBat (neuroCombat's empirical Bayes, parametric or not) on log2 intensities, row-major
/// proteins × samples with NaN for missing: one `batch` label per sample, and `group` (one label
/// per sample, or empty) protected as a categorical covariate. A protein with no value in some
/// batch is returned unchanged. neuroCombat needs complete rows, so a missing value is filled
/// for the fit with its batch × group mean (else its batch mean) and is missing again in the
/// result.
#[wasm_bindgen]
pub fn combat(expr: &[f64], n_samples: usize, batch: Vec<String>, group: Vec<String>, parametric: bool) -> Result<Vec<f64>, JsError> {
    let n = expr.len() / n_samples;
    let mut levels = batch.clone();
    levels.sort();
    levels.dedup();
    let code: Vec<usize> = batch.iter().map(|b| levels.binary_search(b).unwrap()).collect();
    let cell = |s: usize| (code[s], group.get(s));
    let mut rows = Vec::new();
    let mut filled = Vec::new();
    for r in 0..n {
        let row = &expr[r * n_samples..(r + 1) * n_samples];
        let mean_where = |keep: &dyn Fn(usize) -> bool| {
            let v: Vec<f64> = (0..n_samples).filter(|&s| keep(s) && row[s].is_finite()).map(|s| row[s]).collect();
            if v.is_empty() { None } else { Some(v.iter().sum::<f64>() / v.len() as f64) }
        };
        let batch_means: Vec<Option<f64>> = (0..levels.len()).map(|b| mean_where(&|s| code[s] == b)).collect();
        if batch_means.iter().any(Option::is_none) {
            continue;
        }
        rows.push(r);
        filled.extend((0..n_samples).map(|s| {
            if row[s].is_finite() {
                row[s]
            } else {
                mean_where(&|t| cell(t) == cell(s)).or(batch_means[code[s]]).unwrap()
            }
        }));
    }
    let mut out = expr.to_vec();
    if rows.is_empty() {
        return Ok(out);
    }
    let dat = pycompat::np_array::Array2::new(rows.len(), n_samples, filled);
    let categorical = if group.is_empty() { vec![] } else { vec![group.clone()] };
    let opts = neurocombat::Options { parametric, ..Default::default() };
    let fit = neurocombat::neuro_combat(&dat, &batch, &categorical, &[], &opts).map_err(js)?;
    for (i, &r) in rows.iter().enumerate() {
        for s in 0..n_samples {
            if expr[r * n_samples + s].is_finite() {
                out[r * n_samples + s] = fit.data.get(i, s);
            }
        }
    }
    Ok(out)
}

/// Nelson's eight run rules on standardized points z = (x − center) / σ: rule k's signal at
/// point i is element `k * z.len() + i` (1 = signals).
#[wasm_bindgen(js_name = nelsonRules)]
pub fn nelson_rules(z: &[f64]) -> Vec<u8> {
    spc::rules::nelson(z).iter().flat_map(|rule| rule.iter().map(|&b| b as u8)).collect()
}

/// directLFQ protein intensities of a search engine's long-form report.
#[wasm_bindgen]
pub struct Lfq {
    input_type: String,
    samples: Vec<String>,
    sample_conditions: Vec<String>,
    sample_replicates: Vec<String>,
    proteins: Vec<String>,
    intensities: Vec<f64>,
    annotation_names: Vec<String>,
    annotations: Vec<String>,
}

#[wasm_bindgen]
impl Lfq {
    /// The report format directLFQ recognized (its `intable_config.yaml` name).
    #[wasm_bindgen(getter, js_name = inputType)]
    pub fn input_type(&self) -> String {
        self.input_type.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn samples(&self) -> Vec<String> {
        self.samples.clone()
    }
    /// Each sample's R.Condition / R.Replicate (Spectronaut), else empty.
    #[wasm_bindgen(getter, js_name = sampleConditions)]
    pub fn sample_conditions(&self) -> Vec<String> {
        self.sample_conditions.clone()
    }
    #[wasm_bindgen(getter, js_name = sampleReplicates)]
    pub fn sample_replicates(&self) -> Vec<String> {
        self.sample_replicates.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn proteins(&self) -> Vec<String> {
        self.proteins.clone()
    }
    /// proteins × samples, row-major, linear scale, NaN for no value.
    #[wasm_bindgen(getter)]
    pub fn intensities(&self) -> Vec<f64> {
        self.intensities.clone()
    }
    /// The report's per-protein annotation columns found (gene names, organisms).
    #[wasm_bindgen(getter, js_name = annotationNames)]
    pub fn annotation_names(&self) -> Vec<String> {
        self.annotation_names.clone()
    }
    /// Each annotation's first value per protein, annotation after annotation.
    #[wasm_bindgen(getter)]
    pub fn annotations(&self) -> Vec<String> {
        self.annotations.clone()
    }
}

const ANNOTATION_COLUMNS: [&str; 5] = ["PG.Genes", "PG.Organisms", "Genes", "Gene names", "Organism"];

fn cell_text(c: &directlfq::table::Cell) -> String {
    if c.is_na() { String::new() } else { c.py_str() }
}

/// directLFQ (`run_lfq` with its defaults) on a delimited report (`sep`: a tab or a comma),
/// its format recognized from its columns.
#[wasm_bindgen(js_name = directLfq)]
pub fn direct_lfq(text: &str, sep: char) -> Result<Lfq, JsError> {
    use std::collections::HashMap;
    let table = directlfq::table::Table::read_delimited(text, sep as u8).map_err(js)?;
    let config = directlfq::utils::get_input_type_and_config_dict(&table.names(), None).map_err(js)?;
    let opts = directlfq::LfqOptions { compile_normalized_ion_table: false, ..Default::default() };
    let r = directlfq::run_lfq(&table, &directlfq::InputType::Auto, &opts).map_err(js)?;

    let mut runs: HashMap<String, (String, String)> = HashMap::new();
    if let (Some(sample), Ok(cond), Ok(rep)) = (config.sample_col(), table.col("R.Condition"), table.col("R.Replicate")) {
        if let Ok(sample) = table.col(sample) {
            for i in 0..table.nrows() {
                runs.entry(cell_text(&sample.cells[i])).or_insert_with(|| (cell_text(&cond.cells[i]), cell_text(&rep.cells[i])));
            }
        }
    }
    let run = |s: &String| runs.get(s).cloned().unwrap_or_default();

    let t = r.tables;
    let mut annotation_names = Vec::new();
    let mut annotations = Vec::new();
    if let [protein_col] = config.protein_cols.as_slice() {
        if let Ok(protein) = table.col(protein_col) {
            for name in ANNOTATION_COLUMNS.iter().filter(|n| table.has(n)) {
                let col = table.col(name).map_err(js)?;
                let mut first: HashMap<String, String> = HashMap::new();
                for i in 0..table.nrows() {
                    let v = cell_text(&col.cells[i]);
                    if !v.is_empty() {
                        first.entry(cell_text(&protein.cells[i])).or_insert(v);
                    }
                }
                annotation_names.push(name.to_string());
                annotations.extend(t.proteins.iter().map(|p| first.get(p).cloned().unwrap_or_default()));
            }
        }
    }
    let intensities = t.protein_intensities.data.iter().map(|&v| if v > 0.0 { v } else { f64::NAN }).collect();
    Ok(Lfq {
        input_type: r.input_type,
        sample_conditions: r.samples.iter().map(|s| run(s).0).collect(),
        sample_replicates: r.samples.iter().map(|s| run(s).1).collect(),
        samples: r.samples,
        proteins: t.proteins,
        intensities,
        annotation_names,
        annotations,
    })
}
