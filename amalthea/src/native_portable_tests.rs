use super::*;
use crate::transforms::tests::{close, dft};

const POISON: Complex<f64> = Complex::new(f64::NAN, f64::NAN);

#[test]
fn portable_real_mode_average_resolves_kerr_harmonics() {
    let n = 16;
    let no = 32;
    let ns = n / 2 + 1;
    let mut sim =
        CpuNativeSim::new_portable(&vec![Complex::new(0.0, 0.0); ns], n, no, true).unwrap();
    let ones = vec![1.0; no];
    let zeros = vec![0.0; ns];
    let active = vec![1u8; ns];
    assert_eq!(
        unsafe {
            sim.set_mode_avg_params(
                n,
                no,
                ones.as_ptr(),
                ones.as_ptr(),
                active.as_ptr(),
                zeros.as_ptr(),
                ones.as_ptr(),
                ones.as_ptr(),
                0.2,
                1.0,
                1.0,
            )
        },
        0
    );
    let mut field = vec![Complex::new(0.0, 0.0); ns];
    field[1] = Complex::new(n as f64 / 2.0, 0.0);
    sim.ks[0].fill(POISON);
    sim.rhs_mode_avg_real(0, &field);
    let mut expected = vec![Complex::new(0.0, 0.0); ns];
    expected[1] = Complex::new(0.0, 0.2 * 3.0 * n as f64 / 8.0);
    expected[3] = Complex::new(0.0, 0.2 * n as f64 / 8.0);
    assert_eq!(sim.ks[0].len(), ns);
    let err = sim.ks[0]
        .iter()
        .zip(&expected)
        .map(|(a, b)| (*a - *b).norm_sqr())
        .sum::<f64>()
        .sqrt();
    assert!(err < 1e-13, "Kerr harmonic error {err:e}");
    assert!(sim.ks[0][3].norm() > 0.1);
    for v in &mut field {
        *v *= -0.5;
    }
    sim.rhs_mode_avg_real(0, &field);
    for v in &mut expected {
        *v *= -0.125;
    }
    close(&sim.ks[0], &expected);
    assert!(sim.fftw_api.is_none());
}

#[test]
fn portable_envelope_points_match_isotropic_kerr() {
    use crate::points::{PointBatch, PointConfig};
    use num_complex::Complex64 as C;
    use std::f64::consts::TAU;

    let n = 8;
    let kerr = 0.4;
    let prefactor: Vec<_> = (0..n).map(|i| C::new(0.2, 0.15 * i as f64)).collect();
    for no in [n, 12] {
        let window: Vec<_> = (0..no).map(|t| t as f64 / (no - 1) as f64).collect();
        for components in [1, 2] {
            let mut batch = PointBatch::new(PointConfig {
                n_time: n,
                components,
                is_real: false,
                time_window: window.clone(),
                prefactor: prefactor.clone(),
                kerr,
                raman: None,
                dt: 1.0,
            })
            .unwrap();
            let field: Vec<_> = (0..components * n)
                .map(|j| C::new((j as f64 * 0.7).sin(), (j as f64 * 0.3).cos()))
                .collect();
            // Sum signed harmonics directly, including the negative Nyquist
            // bin. The inverse series is normalized by the input length.
            let frequency = |i: usize| {
                if i < n / 2 {
                    i as isize
                } else {
                    i as isize - n as isize
                }
            };
            let mut response = vec![vec![C::default(); no]; components];
            for (t, &w) in window.iter().enumerate() {
                let phase = TAU * t as f64 / no as f64;
                let e: Vec<C> = field
                    .chunks_exact(n)
                    .map(|col| {
                        col.iter()
                            .enumerate()
                            .map(|(i, &v)| v * C::from_polar(1., phase * frequency(i) as f64))
                            .sum::<C>()
                            / n as f64
                    })
                    .collect();
                // Rotationally invariant form, independent of the two
                // expanded cross-polarization expressions in the kernel.
                let intensity: f64 = e.iter().map(C::norm_sqr).sum();
                let dot: C = e.iter().map(|&v| v * v).sum();
                for (out, &v) in response.iter_mut().zip(&e) {
                    out[t] = kerr * w * (2. * intensity * v + dot * v.conj()) / 4.;
                }
            }
            let mut expected = Vec::new();
            for column in response {
                let spectrum = dft(&column, false);
                for (i, &factor) in prefactor.iter().enumerate() {
                    let k = frequency(i).rem_euclid(no as isize) as usize;
                    expected.push(factor * spectrum[k] * (n as f64 / no as f64));
                }
            }
            assert!(expected.iter().any(|v| v.norm() > 0.01));
            let zero = vec![C::default(); field.len()];
            let inputs = [field.as_slice(), &zero, &field].concat();
            let actual = batch.evaluate(&inputs, 3).unwrap();
            assert_eq!(actual.len(), 3 * field.len());
            let mut columns = actual.chunks_exact(field.len());
            close(columns.next().unwrap(), &expected);
            assert_eq!(columns.next().unwrap(), zero);
            close(columns.next().unwrap(), &expected);
        }
    }
}

#[test]
fn odd_envelope_retains_the_two_outer_halves() {
    // Equal lengths alone do not permit a direct copy. The two floor(n/2)
    // halves omit one bin on an odd grid, in both transform directions.
    let fft = ComplexFft1d::portable(5);
    let mut scratch = FftScratch::default();
    let mut buffer = [POISON; 5];
    let mut result = [POISON; 5];
    let mut input = [1., 2., 3., 4., 5.].map(Complex::from);
    let mut kept = input;
    kept[2] = Complex::default();
    inverse_envelope(&fft, &input, &mut buffer, &mut result, &mut scratch);
    close(&result, &dft(&kept, true));

    let mut expected = dft(&input, false);
    expected[2] = Complex::default();
    result.fill(POISON);
    forward_envelope(&fft, &mut input, &mut buffer, &mut result, &mut scratch);
    close(&result, &expected);
}

#[test]
fn portable_hilbert_retains_nyquist_and_highest_odd_frequency() {
    for n in [8, 9] {
        let fft = ComplexFft1d::portable(n);
        let mut scratch = FftScratch::default();
        fft.prepare(&mut scratch);
        let mut a = vec![POISON; n];
        let mut b = a.clone();
        let mut out = vec![f64::NAN; n];
        for k in [4, 0, 3, 4] {
            let field: Vec<_> = (0..n)
                .map(|j| (std::f64::consts::TAU * (j * k) as f64 / n as f64).cos())
                .collect();
            out.fill(f64::NAN);
            hilbert_intensity(
                &fft,
                &mut scratch,
                &mut a,
                &mut b,
                &field,
                &mut out,
                1.0 / n as f64,
            );
            for (j, &value) in out.iter().enumerate() {
                assert!(
                    (value - 0.5).abs() < 1e-14,
                    "n={n}, k={k}, sample {j}: {value}"
                );
            }
        }
    }
}

#[test]
fn portable_hilbert_has_correct_intensity_and_reuses_inputs() {
    let n = 64;
    let fft = ComplexFft1d::portable(n);
    let mut scratch = FftScratch::default();
    fft.prepare(&mut scratch);
    let mut a = vec![POISON; n];
    let mut b = a.clone();
    let mut out = vec![f64::NAN; n];
    for (phase, upper) in [(0., 0.), (0.4, 0.3), (-0.3, 0.), (0., 0.)] {
        let angle = |j| std::f64::consts::TAU * j as f64 / n as f64 + phase;
        // Include the highest positive bin strictly below Nyquist.
        let k = (n / 2 - 1) as f64;
        let base = |x: f64| 0.3 + x.cos() + 0.2 * (3.0 * x).sin() + upper * (k * x).cos();
        let field: Vec<_> = (0..n).map(|j| base(angle(j))).collect();
        out.fill(f64::NAN);
        hilbert_intensity(
            &fft,
            &mut scratch,
            &mut a,
            &mut b,
            &field,
            &mut out,
            1.0 / n as f64,
        );
        for (j, &actual) in out.iter().enumerate() {
            let x = angle(j);
            let imaginary = x.sin() - 0.2 * (3.0 * x).cos() + upper * (k * x).sin();
            let expected = 0.5 * (base(x).powi(2) + imaginary * imaginary);
            assert!((actual - expected).abs() < 1e-13, "phase {phase}, bin {j}");
        }
    }
}

#[test]
fn portable_modal_worker_scratch_is_independent() {
    for is_real in [false, true] {
        let n = 32;
        let no = 64;
        let nm = 2;
        let ns = if is_real { n / 2 + 1 } else { n };
        let mut sim =
            CpuNativeSim::new_portable(&vec![Complex::new(0.0, 0.0); ns * nm], n, no, is_real)
                .unwrap();
        // Fixed-node evaluation does not load or call libcubature.
        sim.n_modes = nm;
        sim.npol = 2;
        sim.n_spec = ns;
        sim.n_time = n;
        sim.n_time_over = no;
        sim.n_spec_over = if is_real { no / 2 + 1 } else { no };
        sim.modal_a = 1.0;
        sim.modal_full = true;
        sim.modal_unm = vec![2.404825557695773, 5.520078110286311];
        sim.modal_order = vec![0, 0];
        sim.modal_kind = vec![0, 0];
        sim.modal_phi = vec![0.2, 1.1];
        sim.modal_inv_sqrt_n = vec![1.0, 0.7];
        sim.modal_pol_select = vec![0, 1];
        sim.modal_nlfac = vec![Complex::new(0.0, 0.4); ns];
        sim.modal_kerr_fac = 0.2;
        sim.towin = (0..no)
            .map(|j| 0.8 + 0.2 * (j as f64 * 0.17).cos())
            .collect();
        sim.modal_emega = (0..ns * nm)
            .map(|j| Complex::new((j as f64 * 0.21).sin(), (j as f64 * 0.13).cos()))
            .collect();
        let mut coords: Vec<_> = (0..17)
            .map(|j| (0.1 + 0.8 * j as f64 / 17.0, 0.1 * j as f64))
            .collect();
        let fdim = 2 * ns * nm;
        if is_real {
            let mut kerr = vec![f64::NAN; fdim * coords.len()];
            sim.modal_eval_pairs(&coords, &mut kerr, fdim);
            let omega = [1.2];
            let gamma = [2.1];
            let amp = [0.3];
            assert_eq!(
                unsafe {
                    sim.set_raman_params(
                        omega.as_ptr(),
                        gamma.as_ptr(),
                        amp.as_ptr(),
                        1,
                        0.1,
                        1.0,
                        0,
                    )
                },
                0
            );
            let mut combined = vec![f64::NAN; kerr.len()];
            sim.modal_eval_pairs(&coords, &mut combined, fdim);
            let difference = kerr
                .iter()
                .zip(&combined)
                .map(|(x, y)| (x - y).powi(2))
                .sum::<f64>();
            assert!(difference > 1e-12, "Raman inactive: {difference}");
        }
        let mut serial = vec![f64::NAN; fdim * coords.len()];
        sim.modal_eval_pairs(&coords, &mut serial, fdim);
        assert_eq!(sim.modal_scratch_pool.len(), 1);
        assert!(serial.iter().all(|v| v.is_finite()));
        assert!(serial.iter().map(|v| v * v).sum::<f64>() > 1e-8);
        sim.n_threads = 4;
        for _ in 0..5 {
            let mut parallel = vec![f64::NAN; serial.len()];
            sim.modal_eval_pairs(&coords, &mut parallel, fdim);
            assert_eq!(parallel, serial);
            assert_eq!(sim.modal_scratch_pool.len(), 4);
            assert_eq!(sim.thread_pool.as_ref().unwrap().current_num_threads(), 4);
            coords.rotate_left(3);
            serial.rotate_left(3 * fdim);
        }
        assert!(sim.fftw_api.is_none());
    }
}

#[test]
fn portable_real_raman_matches_direct_causal_sum_and_resets_tail() {
    let n = 32;
    let ns = n / 2 + 1;
    let dt = 0.03;
    let mut sim = CpuNativeSim::new_portable(&vec![Complex::new(0., 0.); ns], n, n, true).unwrap();
    let ones = vec![1.; n];
    let zeros = vec![0.; ns];
    let active = vec![1u8; ns];
    unsafe {
        assert_eq!(
            sim.set_mode_avg_params(
                n,
                n,
                ones.as_ptr(),
                ones.as_ptr(),
                active.as_ptr(),
                ones.as_ptr(),
                zeros.as_ptr(),
                ones.as_ptr(),
                0.,
                1.,
                1.
            ),
            0
        );
    }
    let samples: Vec<_> = (0..n)
        .map(|i| (i as f64 * dt * 2.1).sin() * (-(i as f64) * dt * 0.7).exp())
        .collect();
    let mut padded = samples.clone();
    padded.resize(2 * n, 0.);
    sim.configure_raman_samples(padded, dt, 1.7);
    let spectrum = |time: &[f64]| {
        let data: Vec<_> = time.iter().copied().map(Complex::from).collect();
        dft(&data, false)[..ns].to_vec()
    };
    for phase in [0., 0.4, 0., 0.9] {
        let time: Vec<_> = (0..n)
            .map(|i| 0.4 + (std::f64::consts::TAU * i as f64 / n as f64 + phase).cos())
            .collect();
        sim.ks[0].fill(POISON);
        sim.rhs_mode_avg_real(0, &spectrum(&time));
        let mut response = vec![0.; n];
        for i in 0..n {
            let sum: f64 = (0..=i).map(|j| samples[i - j] * time[j] * time[j]).sum();
            response[i] = 1.7 * time[i] * sum * dt;
        }
        let expected = spectrum(&response);
        assert!(expected[0].norm() > 0.1);
        close(&sim.ks[0], &expected);
    }
    // No drive may inherit a delayed response from the preceding call.
    sim.rhs_mode_avg_real(0, &vec![Complex::default(); ns]);
    assert!(sim.ks[0].iter().all(|&v| v == Complex::default()));
    assert!(sim.raman_fft_e2.iter().all(|&v| v == 0.));
}
