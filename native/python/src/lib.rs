// SPDX-License-Identifier: GPL-3.0-only
use lisa_noise_kernels::{self as kernels, Band, NoiseLevel};
use pyo3::{exceptions::PyValueError, prelude::*};

fn levels(asds: [[f64; 2]; 6]) -> [NoiseLevel; 6] {
    asds.map(|[acceleration_asd, displacement_asd]| NoiseLevel {
        acceleration_asd, displacement_asd,
    })
}

#[pyfunction]
fn driver_psds(py: Python<'_>, frequencies: Vec<f64>, asds: [[f64; 2]; 6],
               low_hz: f64, high_hz: f64, workers: usize) -> PyResult<Vec<[f64; 12]>> {
    py.allow_threads(move || kernels::driver_psds(
        &frequencies, &levels(asds), Band { low_hz, high_hz }, workers))
        .map_err(|e| PyValueError::new_err(format!("native secondary PSD: {e:?}")))
}

#[pyfunction]
fn static_covariance(py: Python<'_>, frequencies: Vec<f64>, asds: [[f64; 2]; 6],
                     light_times_s: [f64; 6], low_hz: f64, high_hz: f64,
                     workers: usize) -> PyResult<Vec<[f64; 12]>> {
    py.allow_threads(move || kernels::static_covariance(
        &frequencies, &levels(asds), &light_times_s, Band { low_hz, high_hz }, workers))
        .map_err(|e| PyValueError::new_err(format!("native secondary CSD: {e:?}")))
}

#[pymodule]
fn lisa_noise_native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(driver_psds, m)?)?;
    m.add_function(wrap_pyfunction!(static_covariance, m)?)?;
    m.add("LINKS", kernels::LINKS.to_vec())?;
    Ok(())
}
