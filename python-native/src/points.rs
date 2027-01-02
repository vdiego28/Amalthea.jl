use amalthea::points::{PointBatch, PointConfig};
use numpy::{PyArray1, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rustfft::num_complex::Complex64;

#[pyclass(unsendable, module = "amalthea_native._native")]
pub struct ModalPoints {
    inner: PointBatch,
    frequencies: usize,
    components: usize,
}

#[pymethods]
impl ModalPoints {
    #[new]
    #[pyo3(signature=(n_time, components, is_real, time_window, prefactor, kerr, dt, raman=None))]
    fn new(
        n_time: usize,
        components: usize,
        is_real: bool,
        time_window: Vec<f64>,
        prefactor: Vec<Complex64>,
        kerr: f64,
        dt: f64,
        raman: Option<Vec<f64>>,
    ) -> PyResult<Self> {
        let frequencies = prefactor.len();
        let inner = PointBatch::new(PointConfig {
            n_time,
            components,
            is_real,
            time_window,
            prefactor,
            kerr,
            raman,
            dt,
        })
        .map_err(PyValueError::new_err)?;
        Ok(Self {
            inner,
            frequencies,
            components,
        })
    }

    fn evaluate<'py>(
        &mut self,
        py: Python<'py>,
        fields: PyReadonlyArray1<'py, Complex64>,
        points: usize,
    ) -> PyResult<Bound<'py, PyArray1<Complex64>>> {
        let input = fields
            .as_slice()
            .map_err(|_| PyValueError::new_err("native point input must be contiguous"))?;
        let result = self
            .inner
            .evaluate(input, points)
            .map_err(PyValueError::new_err)?;
        Ok(PyArray1::from_vec(py, result))
    }

    /// Synthesize and project a radial batch without materializing intermediate
    /// Python spectra. With signed GK21 weights, return only the estimate
    /// and componentwise error, flattened in that order.
    #[pyo3(signature=(field, matrix, jacobian, weights=None))]
    fn project_radial<'py>(
        &mut self,
        py: Python<'py>,
        field: PyReadonlyArray2<'py, Complex64>,
        matrix: PyReadonlyArray3<'py, f64>,
        jacobian: PyReadonlyArray1<'py, f64>,
        weights: Option<PyReadonlyArray1<'py, f64>>,
    ) -> PyResult<Bound<'py, PyArray1<Complex64>>> {
        let field = field.as_array();
        let matrix = matrix.as_array();
        let jacobian = jacobian.as_array();
        let (points, modes, components) = matrix.dim();
        let n = self.frequencies;
        if !(1..=32).contains(&points)
            || modes == 0
            || components != self.components
            || field.dim() != (n, modes)
            || jacobian.len() != points
            || !matrix.iter().chain(jacobian.iter()).all(|x| x.is_finite())
        {
            return Err(PyValueError::new_err("invalid radial projection batch"));
        }
        let weights = weights.as_ref().map(|w| w.as_array());
        if let Some(w) = &weights {
            if points != 31 || w.len() != points || !w.iter().all(|x| x.is_finite()) {
                return Err(PyValueError::new_err("invalid radial GK21 weights"));
            }
        }
        let count = field
            .len()
            .checked_mul(points)
            .filter(|&len| len <= isize::MAX as usize / size_of::<Complex64>())
            .ok_or_else(|| PyValueError::new_err("radial projection size overflow"))?;
        let width = n * components;
        if points * width > 1 << 24 {
            return Err(PyValueError::new_err(
                "invalid native point batch shape or values",
            ));
        }

        // Nested rules can request a radius twice. Preserve independently
        // rounded nodes and the original order of both quadrature sums.
        let mut first = [0usize; 32];
        let mut unique = 0;
        let mut spectra = vec![Complex64::default(); points * width];
        for p in 0..points {
            let row = matrix.index_axis(numpy::ndarray::Axis(0), p);
            first[p] = (0..p)
                .find(|&q| {
                    jacobian[p].to_bits() == jacobian[q].to_bits()
                        && row
                            .iter()
                            .zip(matrix.index_axis(numpy::ndarray::Axis(0), q))
                            .all(|(a, b)| a.to_bits() == b.to_bits())
                })
                .unwrap_or(p);
            if first[p] != p {
                continue;
            }
            let start = unique * width;
            unique += 1;
            for c in 0..components {
                let offset = start + c * n;
                let spectrum = &mut spectra[offset..offset + n];
                for m in 0..modes {
                    let weight = row[[m, c]];
                    if weight == 0.0 {
                        continue;
                    }
                    for i in 0..n {
                        spectrum[i] += field[[i, m]] * weight;
                    }
                }
            }
        }
        let polarized = self
            .inner
            .evaluate(&spectra[..unique * width], unique)
            .map_err(PyValueError::new_err)?;
        let mut projected = vec![Complex64::default(); count];
        let mut responses = polarized.chunks_exact(width);
        for p in 0..points {
            let start = p * field.len();
            if first[p] != p {
                let source = first[p] * field.len();
                if weights.is_none() {
                    projected.copy_within(source..source + field.len(), start);
                }
                continue;
            }
            let (x, y) = responses
                .next()
                .expect("one response per unique point")
                .split_at(n);
            let output = &mut projected[start..start + field.len()];
            let scale = jacobian[p];
            for m in 0..modes {
                let wx = matrix[[p, m, 0]];
                let column = output[m..].iter_mut().step_by(modes);
                if components == 1 {
                    for (out, &vx) in column.zip(x) {
                        *out = (vx * wx) * scale;
                    }
                } else {
                    let wy = matrix[[p, m, 1]];
                    for ((out, &vx), &vy) in column.zip(x).zip(y) {
                        *out = (vx * wx + vy * wy) * scale;
                    }
                }
            }
        }
        if let Some(weights) = weights {
            // The signed rule starts with the 21 Kronrod terms. Snapshot
            // their sum before adding the ten negative Gauss terms.
            let mut sums = vec![Complex64::default(); 2 * field.len()];
            let (estimate, error) = sums.split_at_mut(field.len());
            for (p, &weight) in weights.iter().enumerate() {
                let start = first[p] * field.len();
                let row = &projected[start..start + field.len()];
                for (sum, &value) in error.iter_mut().zip(row) {
                    *sum += value * weight;
                }
                if p == 20 {
                    estimate.copy_from_slice(error);
                }
            }
            // A nonfinite projected value also propagates through a zero weight.
            if !sums.iter().all(|v| v.re.is_finite() && v.im.is_finite()) {
                return Err(PyValueError::new_err("nonfinite radial quadrature result"));
            }
            for value in &mut sums[field.len()..] {
                value.re = value.re.abs();
                value.im = value.im.abs();
            }
            return Ok(PyArray1::from_vec(py, sums));
        }
        if !projected
            .iter()
            .all(|v| v.re.is_finite() && v.im.is_finite())
        {
            return Err(PyValueError::new_err("nonfinite radial projection result"));
        }
        Ok(PyArray1::from_vec(py, projected))
    }
}
