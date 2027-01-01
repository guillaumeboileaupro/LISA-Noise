// SPDX-License-Identifier: GPL-3.0-only
use lisa_noise_kernels::{self as kernels, Band, NoiseLevel};
use pyo3::{exceptions::{PyValueError,PyMemoryError}, prelude::*,types::PyBytes};
use kernels::{carrier,correlated,sideband};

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


fn carrier_error(e:kernels::Error)->PyErr{
    match e{
        kernels::Error::Allocation=>PyMemoryError::new_err("native carrier numeric budget exceeded"),
        _=>PyValueError::new_err(format!("native carrier model: {e:?}")),
    }
}

#[pyfunction]
fn carrier_terms(gains:[f64;18],optical:[f64;6])->PyResult<Vec<(usize,usize,Option<usize>,f64)>>{
    Ok(carrier::carrier_terms(&gains,&optical).map_err(carrier_error)?.into_iter()
        .map(|t|(t.measurement,t.primitive,t.reception,t.coefficient)).collect())
}

#[pyfunction]
fn sideband_terms(gains:[f64;30],optical:[f64;6],modulation:[f64;6])->PyResult<Vec<(usize,usize,Option<usize>,f64)>>{
    Ok(sideband::terms(&gains,&optical,&modulation).map_err(carrier_error)?.into_iter()
        .map(|t|(t.measurement,t.primitive,t.reception,t.coefficient)).collect())
}

#[pyfunction]
fn compose_carriers(py:Python<'_>,local:Vec<[f64;39]>,incoming:Vec<[f64;6]>,
    gains:Vec<[f64;18]>,optical:Vec<[f64;6]>,max_working_bytes:usize)->PyResult<Vec<[f64;18]>>{
    let bytes=local.len().checked_mul(39).and_then(|v|incoming.len().checked_mul(6)
        .and_then(|w|v.checked_add(w))).and_then(|v|gains.len().checked_mul(18)
        .and_then(|w|v.checked_add(w))).and_then(|v|optical.len().checked_mul(6)
        .and_then(|w|v.checked_add(w))).and_then(|v|v.checked_mul(8))
        .ok_or_else(||PyMemoryError::new_err("carrier input size overflow"))?;
    let budget=max_working_bytes.checked_sub(bytes)
        .ok_or_else(||PyMemoryError::new_err("carrier input numeric budget exceeded"))?;
    py.allow_threads(move ||carrier::compose(&local,&incoming,&gains,&optical,budget)).map_err(carrier_error)
}

fn decode(data:&[u8])->PyResult<Vec<f64>>{
    let mut out=Vec::new();
    out.try_reserve_exact(data.len()/8).map_err(|_|PyMemoryError::new_err("factor allocation failed"))?;
    for chunk in data.chunks_exact(8){out.push(f64::from_le_bytes(chunk.try_into().unwrap()));}
    Ok(out)
}

#[pyfunction]
fn project_carrier_factors<'py>(py:Python<'py>,local:&[u8],incoming:&[u8],nodes:usize,rank:usize,
    gains:[f64;18],optical:[f64;6],max_working_bytes:usize,max_terms:usize)->PyResult<Bound<'py,PyBytes>>{
    if nodes==0 || rank==0{return Err(PyValueError::new_err("positive node and mode counts required"));}
    let stride=nodes.checked_mul(rank).and_then(|v|v.checked_mul(16))
        .ok_or_else(||PyMemoryError::new_err("carrier factor size overflow"))?;
    let local_len=stride.checked_mul(39).ok_or_else(||PyMemoryError::new_err("input size overflow"))?;
    let incoming_len=stride.checked_mul(6).ok_or_else(||PyMemoryError::new_err("input size overflow"))?;
    if local.len()!=local_len || incoming.len()!=incoming_len{
        return Err(PyValueError::new_err("invalid complex factor byte length"));
    }
    let inputs=local_len.checked_add(incoming_len).and_then(|v|v.checked_mul(2))
        .and_then(|v|v.checked_add(24*8)).ok_or_else(||PyMemoryError::new_err("input size overflow"))?;
    let output=stride.checked_mul(18).ok_or_else(||PyMemoryError::new_err("output size overflow"))?;
    // Borrowed bytes and decoded buffers coexist. Reserve both the returned
    // factor and its simultaneous packed output before decoding inputs.
    let budget=max_working_bytes.checked_sub(inputs).and_then(|v|v.checked_sub(output))
        .ok_or_else(||PyMemoryError::new_err("carrier factor input/packing budget exceeded"))?;
    if output>budget{return Err(PyMemoryError::new_err("carrier factor output budget exceeded"));}
    let x=decode(local)?;let y=decode(incoming)?;
    let values=py.allow_threads(move ||carrier::project_factors(&x,&y,nodes,rank,&gains,&optical,budget,max_terms))
        .map_err(carrier_error)?;
    PyBytes::new_with(py,output,|buf|{
        for (dst,v) in buf.chunks_exact_mut(8).zip(values){dst.copy_from_slice(&v.to_le_bytes());}
        Ok(())
    })
}

/// One block of a correlated CSD. Inputs are little-endian binary64 bytes; the
/// result is (frequency, measurement, measurement) complex128.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn correlated_covariance<'py>(py:Python<'py>,frequencies:&[u8],psd:&[u8],measurements:usize,
    primitives:usize,modes:usize,terms:Vec<(usize,usize,Option<usize>,f64)>,light_times_s:[f64;6],
    weights:Vec<f64>,delays_s:Vec<f64>,workers:usize)->PyResult<Bound<'py,PyBytes>>{
    if frequencies.len()%8!=0 || psd.len()%8!=0{
        return Err(PyValueError::new_err("invalid binary64 byte length"));
    }
    let error=|e:kernels::Error|PyValueError::new_err(format!("native correlated CSD: {e:?}"));
    let terms:Vec<carrier::Term>=terms.into_iter().map(|(measurement,primitive,reception,coefficient)|
        carrier::Term{measurement,primitive,reception,coefficient}).collect();
    let model=correlated::Model::new(measurements,primitives,modes,&terms,light_times_s,weights,delays_s)
        .map_err(error)?;
    let (f,s)=(decode(frequencies)?,decode(psd)?);
    let size=f.len().checked_mul(model.row_len())
        .ok_or_else(||PyMemoryError::new_err("correlated output size overflow"))?;
    let mut out=Vec::new();
    out.try_reserve_exact(size).map_err(|_|PyMemoryError::new_err("correlated output allocation failed"))?;
    out.resize(size,0.);
    let out=py.allow_threads(move ||model.covariance_into(&f,&s,workers,&mut out).map(|_|out)).map_err(error)?;
    PyBytes::new_with(py,size*8,|buf|{
        for (dst,v) in buf.chunks_exact_mut(8).zip(&out){dst.copy_from_slice(&v.to_le_bytes());}
        Ok(())
    })
}

#[pymodule]
fn lisa_noise_native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(driver_psds, m)?)?;
    m.add_function(wrap_pyfunction!(static_covariance, m)?)?;
    m.add("LINKS", kernels::LINKS.to_vec())?;
    m.add("MOSAS", carrier::MOSAS.to_vec())?;
    m.add("CARRIER_LABELS", carrier::CARRIER_LABELS.to_vec())?;
    m.add("CARRIER_PRIMITIVES", carrier::DRIVER_LABELS.to_vec())?;
    m.add_function(wrap_pyfunction!(carrier_terms,m)?)?;
    m.add("SIDEBAND_MEASUREMENTS",sideband::measurement_labels())?;
    m.add("SIDEBAND_PRIMITIVES",sideband::driver_labels())?;
    m.add_function(wrap_pyfunction!(sideband_terms,m)?)?;
    m.add_function(wrap_pyfunction!(compose_carriers,m)?)?;
    m.add_function(wrap_pyfunction!(project_carrier_factors,m)?)?;
    m.add_function(wrap_pyfunction!(correlated_covariance,m)?)?;
    Ok(())
}
