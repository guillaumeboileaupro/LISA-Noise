// SPDX-License-Identifier: GPL-3.0-only
//! Static CSD of any sparse measurement graph with correlated primitives.
//!
//! Primitive a has one-sided PSD S_a(f) and the amplitude
//! sqrt(S_a) [ sqrt(1 - sum_r w_ar^2) n_a + sum_r w_ar exp(-i w d_ar) s_r ],
//! with independent unit drivers n_a and s_r. Every auto PSD is kept and the
//! CSD is positive semidefinite by construction. Light times are constant:
//! this is not a moving-arm model.
use crate::{carrier::Term, Error};
use std::{f64::consts::TAU, thread};

pub struct Model {
    measurements: usize,
    primitives: usize,
    modes: usize,
    light_times_s: [f64; 6],
    /// Terms grouped by primitive.
    terms: Vec<Vec<Term>>,
    weights: Vec<f64>,
    delays_s: Vec<f64>,
    residual: Vec<f64>,
}

impl Model {
    /// weights and delays_s are row-major (primitive, mode). A term with a
    /// reception k is delayed by light_times_s[k].
    pub fn new(measurements: usize, primitives: usize, modes: usize, terms: &[Term],
               light_times_s: [f64; 6], weights: Vec<f64>, delays_s: Vec<f64>)
        -> Result<Self, Error> {
        let cells = primitives.checked_mul(modes).ok_or(Error::InvalidInput)?;
        if measurements == 0 || primitives == 0 || terms.is_empty()
            || weights.len() != cells || delays_s.len() != cells
            || weights.iter().chain(&delays_s).any(|v| !v.is_finite())
            || light_times_s.iter().any(|t| !t.is_finite() || *t <= 0.)
            || terms.iter().any(|t| t.measurement >= measurements || t.primitive >= primitives
                || !t.coefficient.is_finite() || t.reception.is_some_and(|k| k >= 6))
        {
            return Err(Error::InvalidInput);
        }
        let mut grouped = vec![Vec::new(); primitives];
        for &t in terms { grouped[t.primitive].push(t); }
        let mut residual = Vec::with_capacity(primitives);
        for a in 0..primitives {
            let shared: f64 = weights[a*modes..(a+1)*modes].iter().map(|w| w*w).sum();
            // Rounding of a fully shared primitive is accepted, nothing more.
            if shared > 1. + 1e-14 { return Err(Error::InvalidInput); }
            residual.push((1. - shared).max(0.));
        }
        Ok(Self { measurements, primitives, modes, light_times_s, terms: grouped,
                  weights, delays_s, residual })
    }

    /// Output values per frequency: complex dense matrix, row-major.
    pub fn row_len(&self) -> usize { 2*self.measurements*self.measurements }

    fn row(&self, f: f64, psd: &[f64], modes: &mut [[f64; 2]], out: &mut [f64])
        -> Result<(), Error> {
        let n = self.measurements;
        out.fill(0.);
        modes.fill([0.; 2]);
        let phase = |t: f64| -> Result<[f64; 2], Error> {
            let p = TAU*f*t;
            if !p.is_finite() { return Err(Error::NonFinite); }
            let (s, c) = p.sin_cos();
            Ok([c, -s])
        };
        let mut delay = [[1., 0.]; 6];
        for (d, &t) in delay.iter_mut().zip(&self.light_times_s) { *d = phase(t)?; }
        let add = |out: &mut [f64], i: usize, j: usize, a: [f64; 2], b: [f64; 2], s: f64| {
            // a conj(b) s, upper triangle only.
            let k = 2*(i*n+j);
            out[k] += s*(a[0]*b[0]+a[1]*b[1]);
            if i != j { out[k+1] += s*(a[1]*b[0]-a[0]*b[1]); }
        };
        for (a, terms) in self.terms.iter().enumerate() {
            if psd[a] == 0. { continue; }
            let scaled = |t: &Term| {
                let d = t.reception.map_or([1., 0.], |k| delay[k]);
                [t.coefficient*d[0], t.coefficient*d[1]]
            };
            let own = psd[a]*self.residual[a];
            if own > 0. {
                for x in terms {
                    for y in terms {
                        if x.measurement <= y.measurement {
                            add(out, x.measurement, y.measurement, scaled(x), scaled(y), own);
                        }
                    }
                }
            }
            let asd = psd[a].sqrt();
            for r in 0..self.modes {
                let w = self.weights[a*self.modes+r];
                if w == 0. { continue; }
                let d = self.delays_s[a*self.modes+r];
                let p = if d == 0. { [1., 0.] } else { phase(d)? };
                for x in terms {
                    let c = scaled(x);
                    let m = &mut modes[x.measurement*self.modes+r];
                    m[0] += asd*w*(c[0]*p[0]-c[1]*p[1]);
                    m[1] += asd*w*(c[0]*p[1]+c[1]*p[0]);
                }
            }
        }
        for i in 0..n {
            for j in i..n {
                for r in 0..self.modes {
                    add(out, i, j, modes[i*self.modes+r], modes[j*self.modes+r], 1.);
                }
            }
        }
        if out.iter().any(|v| !v.is_finite()) { return Err(Error::NonFinite); }
        for i in 0..n {
            for j in 0..i {
                out[2*(i*n+j)] = out[2*(j*n+i)];
                out[2*(i*n+j)+1] = -out[2*(j*n+i)+1];
            }
        }
        Ok(())
    }

    /// Fill one caller-owned block. psd is row-major (frequency, primitive).
    /// Any split into blocks or workers gives the same bits.
    pub fn covariance_into(&self, frequencies: &[f64], psd: &[f64], workers: usize,
                           out: &mut [f64]) -> Result<(), Error> {
        let n = frequencies.len();
        if n == 0 || workers == 0
            || n.checked_mul(self.primitives) != Some(psd.len())
            || n.checked_mul(self.row_len()) != Some(out.len())
            || frequencies.iter().any(|f| !f.is_finite() || *f <= 0.)
            || frequencies.windows(2).any(|p| p[0] >= p[1])
            || psd.iter().any(|v| !v.is_finite() || *v < 0.)
        {
            return Err(Error::InvalidInput);
        }
        let chunk = n.div_ceil(workers.min(n));
        let work = |f: &[f64], s: &[f64], o: &mut [f64]| {
            let mut modes = vec![[0.; 2]; self.measurements*self.modes];
            for ((&f, s), o) in f.iter().zip(s.chunks_exact(self.primitives))
                .zip(o.chunks_exact_mut(self.row_len())) {
                self.row(f, s, &mut modes, o)?;
            }
            Ok::<_, Error>(())
        };
        if chunk == n { return work(frequencies, psd, out); }
        let work = &work;
        thread::scope(|scope| {
            let mut jobs = Vec::new();
            for ((f, s), o) in frequencies.chunks(chunk).zip(psd.chunks(chunk*self.primitives))
                .zip(out.chunks_mut(chunk*self.row_len())) {
                jobs.push(thread::Builder::new().spawn_scoped(scope, move || work(f, s, o))
                    .map_err(|_| Error::Worker)?);
            }
            let mut result = Ok(());
            for job in jobs {
                match job.join() {
                    Ok(Ok(())) => {}
                    Ok(Err(e)) => result = Err(e),
                    Err(_) => result = Err(Error::Worker),
                }
            }
            result
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn term(measurement: usize, primitive: usize, reception: Option<usize>, coefficient: f64) -> Term {
        Term { measurement, primitive, reception, coefficient }
    }
    fn two(w: [f64; 2]) -> Model {
        // y0 = a + D b, y1 = b.
        Model::new(2, 2, 1, &[term(0, 0, None, 1.), term(0, 1, Some(2), 1.), term(1, 1, None, 1.)],
                   [1., 1., 2., 1., 1., 1.], w.to_vec(), vec![0., 0.25]).unwrap()
    }

    #[test]
    fn hand_written_two_by_two() {
        let (f, sa, sb, w) = (0.03_f64, 2.0_f64, 3.0_f64, [0.6, 0.8]);
        let mut out = [0.; 8];
        two(w).covariance_into(&[f], &[sa, sb], 1, &mut out).unwrap();
        let (d, e) = (TAU*f*2., TAU*f*0.25);
        let c = (sa*sb).sqrt()*w[0]*w[1]; // <a b*> = c exp(+i e)
        let close = |x: f64, y: f64| assert!((x-y).abs() < 1e-14, "{x} {y}");
        close(out[0], sa+sb+2.*c*(d+e).cos());
        close(out[6], sb);
        close(out[2], c*e.cos()+sb*d.cos());
        close(out[3], c*e.sin()-sb*d.sin());
        assert_eq!((out[1], out[7], out[4], out[5]), (0., 0., out[2], -out[3]));
    }

    #[test]
    fn blocks_workers_and_refusals() {
        let m = two([0.6, 1.]);
        let f: Vec<f64> = (1..=11).map(|i| i as f64*1e-3).collect();
        let s: Vec<f64> = (0..22).map(|i| 1.+i as f64).collect();
        let (mut a, mut b) = (vec![0.; 88], vec![0.; 88]);
        m.covariance_into(&f, &s, 1, &mut a).unwrap();
        m.covariance_into(&f[..4], &s[..8], 3, &mut b[..32]).unwrap();
        m.covariance_into(&f[4..], &s[8..], 20, &mut b[32..]).unwrap();
        assert_eq!(a, b);
        assert_eq!(m.covariance_into(&f, &s[1..], 1, &mut a), Err(Error::InvalidInput));
        assert_eq!(m.covariance_into(&f, &s, 0, &mut a), Err(Error::InvalidInput));
        assert_eq!(m.covariance_into(&[1.], &[-1., 0.], 1, &mut a[..8]), Err(Error::InvalidInput));
        assert_eq!(m.covariance_into(&[1.], &[1e308, 1e308], 1, &mut a[..8]), Err(Error::NonFinite));
        let bad = |w: f64, p: usize| Model::new(2, 2, 1, &[term(0, p, None, 1.)], [1.; 6],
                                                vec![w, 0.], vec![0.; 2]).is_err();
        assert!(bad(1.01, 0) && bad(0.5, 2) && !bad(1., 0));
    }
}
