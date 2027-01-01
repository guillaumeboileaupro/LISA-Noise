// SPDX-License-Identifier: GPL-3.0-only
//! Static, directed secondary fractional-frequency noise, one-sided PSD.
//! Hartwig et al. arXiv:2303.15929 Eqs. 2.18-2.22. No moving-arm model.
pub mod carrier;
pub mod correlated;
pub mod sideband;
use gw_constants::C_M_S;
use std::{f64::consts::TAU, thread};

pub const LINKS: [&str; 6] = ["12", "21", "13", "31", "23", "32"];

#[derive(Clone, Copy, Debug)]
pub struct NoiseLevel {
    pub acceleration_asd: f64, // m/s^2/sqrt(Hz)
    pub displacement_asd: f64, // m/sqrt(Hz)
}

#[derive(Clone, Copy, Debug)]
pub struct Band {
    pub low_hz: f64,
    pub high_hz: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    InvalidInput,
    NonFinite,
    Allocation,
    Worker,
}

/// Row layout: 6 TM autos followed by 6 OMS autos in LINKS order.
pub type DriverRow = [f64; 12];
/// Row layout: 6 autos, then Re(C_12), Re(C_34), Re(C_56) in index-pair
/// notation (one-based), then the corresponding imaginary entries.
/// Specifically C[0,1], C[2,3], C[4,5] = E[eta_i eta_j*] per Hz.
/// Other off-diagonals vanish; the lower triangle is the conjugate.
pub type CompactCovarianceRow = [f64; 12];

fn validate(frequencies: &[f64], levels: &[NoiseLevel; 6], band: Band,
            workers: usize) -> Result<(), Error> {
    if frequencies.is_empty()
        || frequencies.iter().any(|f| !f.is_finite() || *f < 0.)
        || frequencies.windows(2).any(|p| p[0] >= p[1])
        || levels.iter().any(|l| !l.acceleration_asd.is_finite()
            || !l.displacement_asd.is_finite() || l.acceleration_asd < 0.
            || l.displacement_asd < 0.)
        || !band.low_hz.is_finite() || !band.high_hz.is_finite()
        || band.low_hz <= 0. || band.high_hz < band.low_hz
        || !frequencies.iter().any(|&f| f >= band.low_hz && f <= band.high_hz)
        || workers == 0
    {
        return Err(Error::InvalidInput);
    }
    Ok(())
}

fn component(f: f64, level: NoiseLevel) -> Result<(f64, f64), Error> {
    // The three knee frequencies belong to this particular instrument
    // reference model, not to the catalog of universal physical constants.
    // Evaluate the shaping terms at ASD level (hypot avoids squaring large
    // values prematurely). A zero-amplitude driver is identically zero.
    let omega = TAU * f;
    let tm = if level.acceleration_asd == 0. { 0. } else {
        ((level.acceleration_asd / C_M_S / omega)
            * (4e-4 / f).hypot(1.)
            * (f / 8e-3).powi(2).hypot(1.)).powi(2)
    };
    let oms = if level.displacement_asd == 0. { 0. } else {
        ((level.displacement_asd / C_M_S * omega)
            * (2e-3 / f).powi(2).hypot(1.)).powi(2)
    };
    if !tm.is_finite() || !oms.is_finite() {
        return Err(Error::NonFinite);
    }
    Ok((tm, oms))
}

fn components(f: f64, levels: &[NoiseLevel; 6]) -> Result<DriverRow, Error> {
    let mut row = [0.; 12];
    for (i, &level) in levels.iter().enumerate() {
        let (tm, oms) = component(f, level)?;
        row[i] = tm;
        row[6 + i] = oms;
    }
    Ok(row)
}

fn parallel_rows<F>(frequencies: &[f64], workers: usize, band: Band, calculate: F)
    -> Result<Vec<[f64; 12]>, Error>
where F: Fn(f64) -> Result<[f64; 12], Error> + Sync {
    let mut output = Vec::new();
    output.try_reserve_exact(frequencies.len()).map_err(|_| Error::Allocation)?;
    output.resize(frequencies.len(), [0.; 12]);
    if workers == 1 || frequencies.len() == 1 {
        for (&f, row) in frequencies.iter().zip(output.iter_mut()) {
            if f >= band.low_hz && f <= band.high_hz {
                *row = calculate(f)?;
            }
        }
        return Ok(output);
    }
    let chunk = frequencies.len().div_ceil(workers.min(frequencies.len()));
    let calculate = &calculate;
    thread::scope(|scope| {
        let mut jobs = Vec::new();
        for (src, dst) in frequencies.chunks(chunk).zip(output.chunks_mut(chunk)) {
            let job = thread::Builder::new().spawn_scoped(scope, move || {
                for (&f, row) in src.iter().zip(dst.iter_mut()) {
                    if f >= band.low_hz && f <= band.high_hz {
                        *row = calculate(f)?;
                    }
                }
                Ok::<_, Error>(())
            }).map_err(|_| Error::Worker)?;
            jobs.push(job);
        }
        // Join every worker, including when another reports an invalid bin.
        let mut result = Ok(());
        for job in jobs {
            match job.join() {
                Ok(Ok(())) => {}
                Ok(Err(e)) => result = Err(e),
                Err(_) => result = Err(Error::Worker),
            }
        }
        result
    })?;
    Ok(output)
}

pub fn driver_psds(frequencies: &[f64], levels: &[NoiseLevel; 6], band: Band,
                   workers: usize) -> Result<Vec<DriverRow>, Error> {
    validate(frequencies, levels, band, workers)?;
    parallel_rows(frequencies, workers, band, |f| components(f, levels))
}

/// eta_i = OMS_i + TM_i + D_i TM_reverse(i), D_i = exp(-i*2*pi*f*tau_i).
/// Compact output avoids constructing any dense 6x6 or 6x12 native array.
pub fn static_covariance(frequencies: &[f64], levels: &[NoiseLevel; 6],
                         light_times_s: &[f64; 6], band: Band, workers: usize)
    -> Result<Vec<CompactCovarianceRow>, Error> {
    validate(frequencies, levels, band, workers)?;
    if light_times_s.iter().any(|t| !t.is_finite() || *t <= 0.) {
        return Err(Error::InvalidInput);
    }
    parallel_rows(frequencies, workers, band, |f| {
        let psd = components(f, levels)?;
        let mut row = [0.; 12];
        for pair in 0..3 {
            let i = 2 * pair;
            let j = i + 1;
            row[i] = psd[6+i] + psd[i] + psd[j];
            row[j] = psd[6+j] + psd[i] + psd[j];
            let phi_i = TAU * f * light_times_s[i];
            let phi_j = TAU * f * light_times_s[j];
            if !phi_i.is_finite() || !phi_j.is_finite() {
                return Err(Error::NonFinite);
            }
            let (sin_i, cos_i) = phi_i.sin_cos();
            let (sin_j, cos_j) = phi_j.sin_cos();
            row[6+pair] = psd[i]*cos_j + psd[j]*cos_i;
            row[9+pair] = psd[i]*sin_j - psd[j]*sin_i;
        }
        if row.iter().any(|x| !x.is_finite()) { Err(Error::NonFinite) } else { Ok(row) }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    const LEVEL: NoiseLevel = NoiseLevel {
        acceleration_asd: 3e-15, displacement_asd: 15e-12,
    };
    const BAND: Band = Band { low_hz: 0.0001, high_hz: 0.1 };

    fn close(actual: f64, expected: f64) {
        assert!((actual-expected).abs() <= 2e-14*expected.abs().max(1e-50),
                "{actual:e} != {expected:e}");
    }

    #[test]
    fn units_and_transfer_phase() {
        let f = 0.002;
        let mut levels = [LEVEL;6];
        levels[1].acceleration_asd *= 2.;
        let times = [8.1, 8.5, 8.2, 8.6, 8.3, 8.7];
        let drivers = driver_psds(&[f], &levels, BAND, 1).unwrap()[0];
        // Independent direct PSD-level formula and independent speed-of-light
        // reference for the fixture.
        let omega = 2.*std::f64::consts::PI*f;
        let c = 299792458.;
        let tm = (3e-15_f64).powi(2)*(1.+(4e-4/f).powi(2))
            *(1.+(f/8e-3).powi(4))/(omega*c).powi(2);
        let oms = (15e-12_f64).powi(2)*(1.+(2e-3/f).powi(4))*(omega/c).powi(2);
        close(drivers[0], tm);
        close(drivers[1], 4.*tm);
        close(drivers[6], oms);
        let row = static_covariance(&[f], &levels, &times, BAND, 1).unwrap()[0];
        close(row[0], oms+5.*tm);
        close(row[6], tm*(omega*times[1]).cos()+4.*tm*(omega*times[0]).cos());
        close(row[9], tm*(omega*times[1]).sin()-4.*tm*(omega*times[0]).sin());
        assert_ne!(row[9], 0.);
    }

    #[test]
    fn band_and_workers() {
        let f = [0., 0.0001, 0.003, 0.1, 0.2];
        let levels = [LEVEL;6];
        let times = [8.1;6];
        let one = static_covariance(&f, &levels, &times, BAND, 1).unwrap();
        let four = static_covariance(&f, &levels, &times, BAND, 4).unwrap();
        assert_eq!(one, four);
        assert_eq!(one[0], [0.;12]);
        assert_eq!(one[4], [0.;12]);
        assert!(one[1][0] > 0. && one[3][0] > 0.);
        assert_eq!(one[2][9], 0.);
        assert!(matches!(driver_psds(&[0.], &levels, BAND, 1), Err(Error::InvalidInput)));
        assert!(matches!(driver_psds(&f, &levels, BAND, 0), Err(Error::InvalidInput)));
        assert!(matches!(driver_psds(&[0.1, 0.1], &levels, BAND, 1), Err(Error::InvalidInput)));
        assert!(matches!(static_covariance(&f, &levels, &[0.;6], BAND, 1), Err(Error::InvalidInput)));
    }
}
