// FFI entry points mirror C function signatures 1:1 (see `ffi.rs`, `native.rs`);
// splitting them into config structs would break the `ccall` ABI Julia depends on.
#![allow(clippy::too_many_arguments)]

pub mod blas;
pub mod cubature;
pub mod cuda;
pub mod cuda_native;
pub mod diffraction;
pub mod dispatch;
pub mod dispersion;
pub mod ffi;
pub mod fftw;
pub mod grid;
pub mod integrator;
pub mod io;
pub mod ionization;
pub mod native;
pub mod points;
pub mod raman;
pub mod resident;
pub mod scans;
pub mod spline;
pub mod stepper;
pub mod transforms;

#[cfg(test)]
mod test_directory;

#[cfg(test)]
mod tests {
    use super::diffraction::Qdht;
    use super::dispatch::{HardwarePath, SimulationEngine};
    use super::dispersion::{ChebyshevDispersion, ZeisbergerNeff};
    use super::ffi::process_field_inplace;
    use super::integrator::integrate_integrating_factor;
    use super::io::{H5P_DEFAULT, H5S_ALL, Hdf5Api, Hdf5Writer, get_hdf5_api};
    use super::ionization::PptIonizationRate;
    use super::raman::{RamanOscillator, TimeDomainRamanSolver};
    use super::scans::ScanQueue;
    use super::stepper::Dopri5Stepper;
    use super::test_directory::TestDirectory;
    use num_complex::Complex;

    // A discovered HDF5 library need not have been built with thread safety.
    static HDF5_TEST_LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());

    fn hdf5_api_or_skip(test_name: &str) -> Option<&'static Hdf5Api> {
        match get_hdf5_api() {
            Ok(api) => Some(api),
            Err(err) => {
                assert!(
                    !std::env::var("AMALTHEA_REQUIRE_HDF5_TESTS").is_ok_and(|value| value == "1"),
                    "{test_name}: HDF5 is required but unavailable: {err}"
                );
                println!("Skipping {test_name}: HDF5 library unavailable: {err}");
                None
            }
        }
    }

    #[test]
    fn test_inplace_processing() {
        let mut data = [1., 2., 3., -4., 99., -79.];
        unsafe {
            process_field_inplace(data.as_mut_ptr(), 0, 2.0);
            assert_eq!(data, [1., 2., 3., -4., 99., -79.]);
            process_field_inplace(data.as_mut_ptr(), 2, -2.0);
            process_field_inplace(std::ptr::null_mut(), 2, -2.0);
        }
        assert_eq!(data, [-2., -4., -6., 8., 99., -79.]);
    }

    #[test]
    fn test_chebyshev_dispersion() {
        // Fit f(ω) = 3ω^2 - 4ω + 5 on [1.0, 10.0]
        // Analytical derivatives:
        // f'(ω) = 6ω - 4
        // f''(ω) = 6
        let ω_min = 1.0;
        let ω_max = 10.0;
        let degree = 8;

        let cheb =
            ChebyshevDispersion::fit(ω_min, ω_max, degree, |ω| 3.0 * ω * ω - 4.0 * ω + 5.0);

        for x in [ω_min, 2.25, 5.5, 8.75, ω_max] {
            let (value, first, second) = cheb.evaluate_derivatives(x);
            assert!(
                (value - (3. * x * x - 4. * x + 5.)).abs() < 1e-12,
                "value at {x}: {value}"
            );
            assert!(
                (first - (6. * x - 4.)).abs() < 1e-12,
                "first at {x}: {first}"
            );
            assert!((second - 6.).abs() < 1e-12, "second at {x}: {second}");
        }
    }

    fn check_projection(qdht: &Qdht, input: &[Complex<f64>], actual: &[Complex<f64>]) {
        assert_eq!(input.len(), qdht.n_r);
        assert_eq!(actual.len(), qdht.n_r);
        assert_eq!(qdht.t_matrix.len(), qdht.n_r * qdht.n_r);
        for (i, row) in qdht.t_matrix.chunks_exact(qdht.n_r).enumerate() {
            let expected: Complex<f64> = row.iter().zip(input).map(|(a, x)| x * a).sum();
            assert!((actual[i] - expected).norm() < 1e-12, "projection at {i}");
        }
        assert!(actual.iter().zip(input).any(|(a, b)| (a - b).norm() > 0.1));
    }

    #[test]
    fn test_qdht_self_inverse() {
        let n_zeros = 64;
        let radius = 10.0;
        let qdht = Qdht::new(n_zeros, radius);

        let n_grid = qdht.n_r;

        assert_eq!(n_grid, 63);
        assert_eq!(qdht.r.len(), n_grid);
        assert_eq!(qdht.k.len(), n_grid);
        let input: Vec<_> = qdht
            .r
            .iter()
            .map(|&r| Complex::new((-r * r).exp(), 0.0))
            .collect();

        let mut forward = vec![Complex::new(0.0, 0.0); n_grid];
        let mut backward = vec![Complex::new(0.0, 0.0); n_grid];

        // Run forward transform
        qdht.transform(&input, &mut forward);

        // Run backward transform
        qdht.transform(&forward, &mut backward);

        assert!((qdht.k[0] * radius - 2.4048255576957724).abs() < 1e-13);
        assert!(qdht.r.windows(2).all(|pair| pair[1] > pair[0]));
        assert!(qdht.r[0] > 0. && qdht.r[n_grid - 1] < radius);
        check_projection(&qdht, &input, &forward);
        // Higher roots and the corresponding radial weights affect both
        // passes. Check every element, including the dark outer rings.
        let worst = backward
            .iter()
            .zip(&input)
            .map(|(actual, expected)| (actual.re - expected.re).abs())
            .fold(0.0, f64::max);
        println!("QDHT maximum reconstruction error {worst:e}");
        for (i, (actual, expected)) in backward.iter().zip(&input).enumerate() {
            assert!(
                (actual.re - expected.re).abs() < 1e-12,
                "reconstruction at {i}"
            );
            assert!(actual.im.abs() < 1e-12);
        }
    }

    /// Verify that `PptIonizationRate::from_samples` + `rate_vector` round-trips
    /// correctly and that the FFI-level functions behave identically to the
    /// closure-based `new` constructor for the same underlying data.
    #[test]
    fn test_ppt_from_samples_ffi() {
        use super::ffi::{
            free_ppt_ionization_lut, init_ppt_ionization_lut, ppt_ionization_rate_vector,
        };

        let (lo, hi) = (1.0e8_f64, 5.0e9_f64);
        // A log-linear rate has an analytic interpolant on both regular and
        // irregular grids. Vary the sampling independently of the probes.
        let rate = |e: f64| 1.2 * (e / 1.0e9).exp();
        let mut fields: Vec<_> = (0..20)
            .map(|i| lo + (i as f64 + 0.5) * (hi - lo) / 20.)
            .collect();
        fields.extend([
            0.,
            lo * 0.1,
            5e7,
            lo.next_down(),
            lo,
            -lo,
            2.5e9,
            -2.5e9,
            hi,
            6e9,
            -6e9,
        ]);
        for count in [64, 128] {
            let reference = PptIonizationRate::new(lo, hi, count, rate);
            let knots: Vec<_> = (0..count)
                .map(|i| {
                    let t = i as f64 / (count - 1) as f64;
                    lo + (hi - lo) * if count == 64 { t } else { t * t }
                })
                .collect();
            let values: Vec<_> = knots.iter().copied().map(rate).collect();
            let lut = PptIonizationRate::from_samples(lo, hi, &knots, &values);
            let mut output = vec![f64::NAN; fields.len()];
            unsafe {
                use std::ptr::{null, null_mut};
                let init = |x, y, n| init_ppt_ionization_lut(lo, hi, n, x, y);
                let x = knots.as_ptr();
                let y = values.as_ptr();
                assert!(init(x, y, 2).is_null());
                assert!(init(null(), y, count).is_null());
                assert!(init(x, null(), count).is_null());
                let handle = init(x, y, count);
                assert!(!handle.is_null());
                let eval = |h, f, out| ppt_ionization_rate_vector(h, f, out, fields.len());
                let input = fields.as_ptr();
                let out = output.as_mut_ptr();
                let statuses = [
                    eval(null(), input, out),
                    eval(handle, null(), out),
                    eval(handle, input, null_mut()),
                    eval(handle, input, out),
                ];
                free_ppt_ionization_lut(handle);
                free_ppt_ionization_lut(null_mut());
                assert_eq!(statuses, [-1, -1, -1, 0]);
            }
            for (&field, ffi) in fields.iter().zip(output) {
                for actual in [
                    ffi,
                    lut.rate(field).unwrap(),
                    reference.rate(field).unwrap(),
                ] {
                    if field.abs() < lo {
                        assert_eq!(actual, 0.);
                    } else {
                        let expected = rate(field.abs().min(hi));
                        assert!(
                            (actual / expected - 1.).abs() < 1e-12,
                            "{count} knots, E={field}, rate={actual}"
                        );
                    }
                }
            }
            assert_eq!(reference.rate(6e9).unwrap(), reference.rate(hi).unwrap());
            assert!(reference.strict(true).rate(6e9).is_err());
        }
    }

    #[test]
    fn test_raman_ade_solver() {
        let osc = RamanOscillator {
            omega: 1e12,
            gamma: 2e11,
            coupling: 0.1,
        };
        let dt = 1e-14;
        let mut solver = TimeDomainRamanSolver::new(vec![osc], dt);
        let mut intensity = [0.; 100];
        intensity[10..].fill(1e15);
        let mut output = [f64::NAN; 100];
        solver.solve(&intensity, &mut output);
        assert_eq!(output[..10], [0.; 10]);
        // Exact convolution with a one-sample ramp from sample 9 to
        // sample 10 and constant drive thereafter, in units of dt.
        let k = Complex::new(-osc.gamma, osc.omega) * dt;
        for (i, &value) in output[10..].iter().enumerate() {
            let integral = ((k.exp() - 1.) * (k * i as f64).exp() / k - 1.) / k;
            let expected = osc.coupling * intensity[10] * dt * integral.im;
            assert!(
                expected > 1e-5 && (value - expected).abs() < 1e-12,
                "sample {}: {value} vs {expected}",
                i + 10
            );
        }
        // Previous nonzero state must not contaminate an inactive drive.
        solver.solve(&[0.; 100], &mut output);
        assert_eq!(output, [0.; 100]);
    }

    #[test]
    fn test_raman_solver_ffi() {
        use super::ffi::{free_raman_solver, init_raman_solver, raman_solve};
        use std::ptr::{null, null_mut};

        let (omega, gamma, coupling, dt) = (1e13, 1e12, 1., 1e-14);
        let input = [1e14; 256];
        let mut actual = [f64::NAN; 256];
        let mut off = [9.9; 256];
        unsafe {
            let init = |w, g, c, n| init_raman_solver(w, g, c, n, dt);
            assert!(init(&omega, &gamma, &coupling, 0).is_null());
            assert!(init(null(), &gamma, &coupling, 1).is_null());
            assert!(init(&omega, null(), &coupling, 1).is_null());
            assert!(init(&omega, &gamma, null(), 1).is_null());
            let handle = init(&omega, &gamma, &coupling, 1);
            assert!(!handle.is_null());
            let solve = |h, src, dst| raman_solve(h, src, dst, input.len());
            let statuses = [
                solve(null_mut(), input.as_ptr(), actual.as_mut_ptr()),
                solve(handle, null(), actual.as_mut_ptr()),
                solve(handle, input.as_ptr(), null_mut()),
                solve(handle, input.as_ptr(), actual.as_mut_ptr()),
                solve(handle, [0.; 256].as_ptr(), off.as_mut_ptr()),
            ];
            free_raman_solver(handle);
            free_raman_solver(null_mut());
            assert_eq!(statuses, [-1, -1, -1, 0, 0]);
        }
        assert_eq!(off, [0.; 256]);
        assert_eq!(actual[0], 0.);
        let osc = RamanOscillator {
            omega,
            gamma,
            coupling,
        };
        let mut solver = TimeDomainRamanSolver::new(vec![osc], dt);
        let mut direct = [f64::NAN; 256];
        solver.solve(&input, &mut direct);
        // Another test may initialize CUDA between these two calls.
        // Both paths must independently follow the damped step response.
        for (i, (&ffi, &native)) in actual.iter().zip(&direct).enumerate() {
            let t = i as f64 * dt;
            let (sin, cos) = (omega * t).sin_cos();
            let expected =
                input[i] * coupling * (omega - (-gamma * t).exp() * (omega * cos + gamma * sin))
                    / (omega * omega + gamma * gamma);
            assert!((ffi - native).abs() < 2e-13, "ABI difference at {i}");
            assert!(
                (ffi - expected).abs() < 2e-12,
                "sample {i}: {ffi} vs {expected}"
            );
        }
        assert!(actual[255] > 1.);
    }

    #[test]
    fn test_integrating_factor_quadrature() {
        let omega = [1.0, 2.0, 3.0];
        for (a, b, degree) in [
            (0.0, 2.0, 2),
            (0.25, 1.25, 7),
            (1.25, 0.25, 7),
            (0.5, 0.5, 7),
        ] {
            let factors = integrate_integrating_factor(a, b - a, &omega, |z, w| {
                Complex::new(if degree == 2 { 0. } else { -0.2 * z }, -w * z.powi(degree))
            });
            assert_eq!(factors.len(), omega.len());
            let integral = (b.powi(degree + 1) - a.powi(degree + 1)) / f64::from(degree + 1);
            let loss = if degree == 2 {
                0.
            } else {
                -0.1 * (b * b - a * a)
            };
            for (actual, w) in factors.iter().zip(omega) {
                let expected = Complex::new(loss, -w * integral).exp();
                assert!(
                    (actual - expected).norm() < 1e-12,
                    "interval {a}..{b}, w={w}"
                );
            }
        }
    }

    #[test]
    fn test_dopri5_stepper_basic() {
        let initial = [
            Complex::new(1., 0.),
            Complex::new(0., -1.),
            Complex::new(-1., 2.),
            Complex::new(3., -0.7),
        ];
        let mut y = initial;
        let mut stepper = Dopri5Stepper::new(y.len(), 1e-4, 1e-6);
        let mut fsal = false;
        for (z, calls) in [(0., 7), (0.1, 6)] {
            let mut evaluations = 0;
            let (next, accepted) = stepper
                .step(
                    &mut y,
                    z,
                    0.1,
                    |_, _, input, output| output.copy_from_slice(input),
                    |_, input, output| {
                        evaluations += 1;
                        for (dy, x) in output.iter_mut().zip(input) {
                            *dy = -0.5 * x;
                        }
                    },
                    &mut fsal,
                )
                .unwrap();
            assert!(accepted && fsal);
            assert!(next > 0.1 && next <= 0.5);
            assert_eq!(evaluations, calls);
            let decay = (-0.5 * (z + 0.1)).exp();
            for (actual, start) in y.iter().zip(initial) {
                assert!((actual - start * decay).norm() < 1e-11 * start.norm());
            }
        }
    }

    #[test]
    fn test_cuda_native_sim_basic() {
        use crate::cuda_native::CudaNativeSim;
        use crate::native::NativeBackend;

        let Some(_) = crate::cuda::test_gpu_context("CUDA native simulation") else {
            return;
        };
        let n = 256;
        let input: Vec<_> = (0..n)
            .map(|i| Complex::new(i as f64 / n as f64, -0.25))
            .collect();
        for linear in [Complex::new(0., 0.), Complex::new(-0.3, 0.6)] {
            let mut sim = CudaNativeSim::new(n, &vec![linear; n]).unwrap();
            let mut output = vec![Complex::new(f64::NAN, f64::NAN); n];
            let mut result = crate::native::NativeStepResult {
                ok: 0,
                dt: f64::NAN,
                t: f64::NAN,
                tn: f64::NAN,
                dtn: f64::NAN,
                err: f64::NAN,
                errlast: f64::NAN,
            };
            unsafe {
                assert_eq!(sim.set_field(input.as_ptr().cast(), n), 0);
                assert_eq!(
                    sim.step(
                        output.as_mut_ptr(),
                        0.,
                        0.,
                        1.,
                        1e-4,
                        1e-4,
                        0.9,
                        1.,
                        1e-3,
                        0.,
                        0,
                        &mut result
                    ),
                    0
                );
            }
            assert_eq!(result.ok, 1);
            assert_eq!(
                [result.t, result.dt, result.tn, result.dtn],
                [0., 1., 1., 1.]
            );
            assert_eq!([result.err, result.errlast], [0., 0.]);
            for (i, (y, x)) in output.iter().zip(&input).enumerate() {
                assert!(
                    (y - x * linear.exp()).norm() < 1e-13,
                    "linear propagation at {i}"
                );
            }
        }
    }

    #[test]
    fn test_cuda_native_sim_ffi_gated_by_env_var() {
        use std::process::Command;
        const CHILD: &str = "AMALTHEA_TEST_CUDA_OPT_IN_CHILD";
        const OPT_IN: &str = "AMALTHEA_USE_RUST_CUDA_NATIVE";
        if std::env::var_os(CHILD).is_some() {
            use crate::native::{free_native_sim, init_cuda_native_sim};
            let opt_in = std::env::var(OPT_IN).ok();
            let linop = [Complex::new(0_f64, 0.); 256];
            let ptr = linop.as_ptr().cast();
            let handle = unsafe { init_cuda_native_sim(ptr, linop.len()) };
            let allocated = !handle.is_null();
            unsafe {
                free_native_sim(handle);
                assert!(init_cuda_native_sim(std::ptr::null(), linop.len()).is_null());
                assert!(init_cuda_native_sim(ptr, 0).is_null());
            }
            if opt_in.as_deref() == Some("1") {
                let ready = crate::cuda::test_gpu_context("CUDA opt-in").is_some();
                assert_eq!(allocated, ready);
            } else {
                assert!(!allocated);
                assert!(crate::cuda::GPU_CONTEXT.get().is_none());
            }
            println!("verified opt-in {opt_in:?}");
            return;
        }

        // Only child environments change. A test-local mutex cannot
        // protect unrelated Rust and C readers of the process environment.
        let original = std::env::var_os(OPT_IN);
        for value in [None, Some("0"), Some("true"), Some("1")] {
            let mut child = Command::new(std::env::current_exe().unwrap());
            child
                .args([
                    "--exact",
                    "tests::test_cuda_native_sim_ffi_gated_by_env_var",
                    "--nocapture",
                ])
                .env(CHILD, "1")
                .env_remove(OPT_IN);
            if let Some(v) = value {
                child.env(OPT_IN, v);
            }
            let result = child.output().unwrap();
            let stdout = String::from_utf8_lossy(&result.stdout);
            assert!(
                result.status.success() && stdout.contains(&format!("verified opt-in {value:?}")),
                "child {value:?}: {stdout}\n{}",
                String::from_utf8_lossy(&result.stderr)
            );
        }
        assert_eq!(std::env::var_os(OPT_IN), original);
    }

    #[test]
    fn test_simulation_engine_dispatch() {
        use super::dispatch::{
            free_simulation_engine, get_active_hardware_path, init_simulation_engine,
        };
        use HardwarePath::*;
        let supports = |path| match path {
            GpuCuda => SimulationEngine::try_init_cuda().is_ok(),
            GpuVulkan => SimulationEngine::try_init_vulkan().is_ok(),
            CpuArmAMX => cfg!(all(target_arch = "aarch64", target_vendor = "apple")),
            CpuArmNeon => cfg!(target_arch = "aarch64"),
            #[cfg(target_arch = "x86_64")]
            CpuX86AVX512 => is_x86_feature_detected!("avx512f"),
            #[cfg(target_arch = "x86_64")]
            CpuX86AVX2 => is_x86_feature_detected!("avx2"),
            #[cfg(not(target_arch = "x86_64"))]
            CpuX86AVX512 | CpuX86AVX2 => false,
            CpuPortable => true,
            Auto => unreachable!(),
        };
        if crate::cuda::tests_require_cuda() {
            assert!(supports(GpuCuda));
        }
        let priority = [
            GpuCuda,
            GpuVulkan,
            CpuArmAMX,
            CpuX86AVX512,
            CpuX86AVX2,
            CpuArmNeon,
            CpuPortable,
        ];
        for (code, request, candidates) in [
            (0, Auto, &priority[..]),
            (
                1,
                CpuX86AVX512,
                &[CpuX86AVX512, CpuX86AVX2, CpuPortable][..],
            ),
            (2, CpuX86AVX2, &[CpuX86AVX2, CpuPortable][..]),
            (3, CpuArmNeon, &[CpuArmNeon, CpuPortable][..]),
            (4, CpuArmAMX, &[CpuArmAMX, CpuArmNeon, CpuPortable][..]),
            (5, GpuCuda, &priority[..]),
            (6, GpuVulkan, &priority[1..]),
            (7, CpuPortable, &[CpuPortable][..]),
            (-1, CpuPortable, &[CpuPortable][..]),
            (99, CpuPortable, &[CpuPortable][..]),
        ] {
            let expected = candidates.iter().copied().find(|&p| supports(p)).unwrap();
            let engine = SimulationEngine::initialize(request);
            assert_eq!(engine.active_path, expected, "preference {request:?}");
            match expected {
                CpuPortable | GpuCuda | GpuVulkan => assert_eq!(engine.thread_pool_size, 1),
                CpuArmAMX => assert_eq!(engine.thread_pool_size, 4),
                _ => assert!(engine.thread_pool_size >= 1),
            }
            unsafe {
                let handle = init_simulation_engine(code);
                assert!(!handle.is_null());
                let actual = get_active_hardware_path(handle);
                free_simulation_engine(handle);
                assert_eq!(actual, expected as i32, "hardware code {code}");
            }
        }
        unsafe {
            assert_eq!(get_active_hardware_path(std::ptr::null()), -1);
            free_simulation_engine(std::ptr::null_mut());
        }
    }

    #[test]
    fn test_hdf5_close_errors() {
        use super::io::FAIL_NEXT_FILE_CLOSE;
        use super::scans::{checkout_next_index, free_scan_queue, init_scan_queue, mark_completed};
        let _guard = HDF5_TEST_LOCK.lock().unwrap_or_else(|err| err.into_inner());
        let Some(_) = hdf5_api_or_skip("HDF5 close errors") else {
            return;
        };
        let directory = TestDirectory::new();
        let path = directory.0.join("point.h5");
        let writer = Hdf5Writer::open_or_create(path.to_str().unwrap()).unwrap();
        assert!(writer.close_dataset(-1).is_err());
        assert!(writer.close_group(-1).is_err());
        writer.close().unwrap();

        // Simulate an error reported only when flushing the file. The test
        // still closes each real HDF5 handle and leaves other threads alone.
        let point = std::ffi::CString::new(path.to_str().unwrap()).unwrap();
        let path = directory.0.join("queue.h5");
        let queue = std::ffi::CString::new(path.to_str().unwrap()).unwrap();
        let write_point = || unsafe {
            super::ffi::scan_write_point_ffi(
                point.as_ptr(),
                c"field".as_ptr(),
                [Complex::new(1., 2.)].as_ptr(),
                [1].as_ptr(),
                1,
                c"z".as_ptr(),
                [0.].as_ptr(),
                1,
                std::ptr::null(),
            )
        };
        assert_eq!(write_point(), 0);
        FAIL_NEXT_FILE_CLOSE.set(true);
        assert_eq!(write_point(), -2);
        assert!(!FAIL_NEXT_FILE_CLOSE.get());
        assert_eq!(write_point(), 0);

        struct Queue(*mut ScanQueue);
        impl Drop for Queue {
            fn drop(&mut self) {
                unsafe { free_scan_queue(self.0) };
            }
        }
        let open = || Queue(unsafe { init_scan_queue(queue.as_ptr(), 2) });
        FAIL_NEXT_FILE_CLOSE.set(true);
        assert!(open().0.is_null());
        assert!(!FAIL_NEXT_FILE_CLOSE.get());
        let q = open();
        assert!(!q.0.is_null());
        unsafe {
            FAIL_NEXT_FILE_CLOSE.set(true);
            assert_eq!(checkout_next_index(q.0), -2);
            assert!(!FAIL_NEXT_FILE_CLOSE.get());
            // The injected error follows a real flush. The first claim persists.
            assert_eq!(checkout_next_index(q.0), 1);
            FAIL_NEXT_FILE_CLOSE.set(true);
            assert_eq!(mark_completed(q.0, 0, 1), -2);
            assert!(!FAIL_NEXT_FILE_CLOSE.get());
            assert_eq!(mark_completed(q.0, 1, 0), 0);
            assert_eq!(checkout_next_index(q.0), -1);
        }
        let reader = Hdf5Writer::open_existing(path.to_str().unwrap()).unwrap();
        let mut progress = [-1; 2];
        reader
            .with_existing_int_dataset_2d("qdata", &mut progress, |r, id, data| {
                r.read_dataset_int(id, data)
            })
            .unwrap();
        reader.close().unwrap();
        assert_eq!(progress, [2, 3]);
    }

    #[test]
    fn test_hdf5_independent_files() {
        let _guard = HDF5_TEST_LOCK.lock().unwrap_or_else(|err| err.into_inner());
        let Some(api) = hdf5_api_or_skip("HDF5 independent files") else {
            return;
        };
        let directory = TestDirectory::new();
        let start = std::sync::Barrier::new(4);
        std::thread::scope(|scope| {
            for worker in 0..4 {
                let path = directory.0.join(format!("worker-{worker}.h5"));
                let start = &start;
                scope.spawn(move || {
                    let path = path.to_str().unwrap();
                    start.wait();
                    for round in 0..8 {
                        let data = [worker, round, worker * 10 + round];
                        let writer = Hdf5Writer::open_or_create(path).unwrap();
                        let id = writer
                            .create_dataset_2d(
                                writer.file_id,
                                "values",
                                api.h5t_native_int,
                                &[3],
                                &[3],
                            )
                            .unwrap();
                        writer.write_dataset_int(id, &data).unwrap();
                        writer.close_dataset(id).unwrap();
                        writer.close().unwrap();
                        let reader = Hdf5Writer::open_existing(path).unwrap();
                        let mut actual = [-1; 3];
                        reader
                            .with_existing_int_dataset_2d("values", &mut actual, |w, id, buf| {
                                w.read_dataset_int(id, buf)
                            })
                            .unwrap();
                        reader.close().unwrap();
                        assert_eq!(actual, data);
                    }
                });
            }
        });
    }

    // Independent reference read. Limit the memory extent even if a
    // writer regression accidentally changes the file dimensions.
    // Safety: dtype must describe T and id must be an open dataset.
    unsafe fn read_persisted<T>(api: &Hdf5Api, id: i64, dtype: i64, destination: &mut [T]) {
        let dims = [destination.len() as u64];
        unsafe {
            let memory = (api.H5Screate_simple)(1, dims.as_ptr(), std::ptr::null());
            assert!(memory >= 0);
            let status = (api.H5Dread)(
                id,
                dtype,
                memory,
                H5S_ALL,
                H5P_DEFAULT,
                destination.as_mut_ptr().cast(),
            );
            assert!((api.H5Sclose)(memory) >= 0);
            assert!(
                status >= 0,
                "Could not read {} elements from dataset {id}",
                dims[0]
            );
        }
    }

    #[test]
    fn test_hdf5_io_basic() {
        let _guard = HDF5_TEST_LOCK.lock().unwrap_or_else(|err| err.into_inner());
        let Some(api) = hdf5_api_or_skip("HDF5 IO test") else {
            return;
        };
        let directory = TestDirectory::new();
        let path = directory.0.join("test_io_out.h5");
        let test_file = path.to_str().unwrap();
        let energy = [1.0, 2.0, 3.0, 4.0, 5.0];
        let field = [Complex::new(1.1, 2.2), Complex::new(3.3, 4.4)];

        let writer = Hdf5Writer::open_or_create(test_file).unwrap();
        let group_id = writer.create_group("stats").unwrap();

        let dset_id = writer
            .create_dataset_2d(group_id, "energy", api.h5t_native_double, &[5], &[5])
            .unwrap();
        writer.write_dataset_f64(dset_id, &energy).unwrap();
        writer.close_dataset(dset_id).unwrap();

        let dset_c_id = writer
            .create_dataset_2d(group_id, "field", api.h5t_complex, &[2], &[2])
            .unwrap();
        writer.write_dataset_complex(dset_c_id, &field).unwrap();
        writer.close_dataset(dset_c_id).unwrap();

        writer.close_group(group_id).unwrap();
        writer.close().unwrap();

        // Reopen the file to check persisted real and compound-complex values.
        let reader = Hdf5Writer::open_existing(test_file).unwrap();
        let dset_id = reader
            .open_dataset_2d(reader.file_id, "stats/energy")
            .unwrap();
        let mut energy_read = [0.0; 5];
        unsafe { read_persisted(api, dset_id, api.h5t_native_double, &mut energy_read) };
        reader.close_dataset(dset_id).unwrap();
        assert_eq!(energy_read, energy);

        let dset_id = reader
            .open_dataset_2d(reader.file_id, "stats/field")
            .unwrap();
        let mut field_read = [Complex::new(0.0, 0.0); 2];
        unsafe { read_persisted(api, dset_id, api.h5t_complex, &mut field_read) };
        reader.close_dataset(dset_id).unwrap();
        assert_eq!(field_read, field);
        reader.close().unwrap();
    }

    #[test]
    fn test_hdf5_buffer_bounds() {
        let _guard = HDF5_TEST_LOCK.lock().unwrap_or_else(|err| err.into_inner());
        let Some(api) = hdf5_api_or_skip("HDF5 buffer bounds test") else {
            return;
        };
        let directory = TestDirectory::new();
        let path = directory.0.join("buffer_bounds.h5");
        let writer = Hdf5Writer::open_or_create(path.to_str().unwrap()).unwrap();
        let double_id = writer
            .create_dataset_2d(
                writer.file_id,
                "double",
                api.h5t_native_double,
                &[2, 2],
                &[2, 2],
            )
            .unwrap();
        let complex_id = writer
            .create_dataset_2d(writer.file_id, "complex", api.h5t_complex, &[2, 2], &[2, 2])
            .unwrap();
        let int_id = writer
            .create_dataset_2d(writer.file_id, "int", api.h5t_native_int, &[2, 2], &[2, 2])
            .unwrap();
        let doubles = [1.0, 2.0, 3.0, 4.0];
        let complexes = [
            Complex::new(1.0, -1.0),
            Complex::new(2.0, -2.0),
            Complex::new(3.0, -3.0),
            Complex::new(4.0, -4.0),
        ];
        let ints = [11, 22, 33, 44];
        writer.write_dataset_f64(double_id, &doubles).unwrap();
        writer
            .write_dataset_complex(complex_id, &complexes)
            .unwrap();
        writer.write_dataset_int(int_id, &ints).unwrap();

        // Full initialized backing arrays keep this regression safe even when
        // probing the old implementation, which ignored the supplied length.
        let double_source = [99.0; 5];
        let complex_source = [Complex::new(99.0, -99.0); 5];
        let int_source = [99; 5];
        for len in [0, 2, 3, 5] {
            let mut destination = [-101, -202, -303, -404, -505];
            let sentinels = destination;
            for result in [
                writer.write_dataset_f64(double_id, &double_source[..len]),
                writer.write_dataset_complex(complex_id, &complex_source[..len]),
                writer.write_dataset_int(int_id, &int_source[..len]),
                writer.read_dataset_int(int_id, &mut destination[..len]),
            ] {
                assert_eq!(
                    result.unwrap_err(),
                    format!("Dataset has 4 elements but buffer has {len}")
                );
            }
            assert_eq!(
                destination, sentinels,
                "Rejected reads must not change any element"
            );
        }

        let mut doubles_read = [0.0; 4];
        let mut complexes_read = [Complex::new(0.0, 0.0); 4];
        unsafe {
            read_persisted(api, double_id, api.h5t_native_double, &mut doubles_read);
            read_persisted(api, complex_id, api.h5t_complex, &mut complexes_read);
        }
        assert_eq!(doubles_read, doubles);
        assert_eq!(complexes_read, complexes);
        let mut ints_read = [0; 4];
        writer.read_dataset_int(int_id, &mut ints_read).unwrap();
        assert_eq!(ints_read, ints);
        for dset_id in [double_id, complex_id, int_id] {
            writer.close_dataset(dset_id).unwrap();
        }

        // An empty slice is valid when the dataset itself has no elements.
        for (name, dtype) in [
            ("empty_double", api.h5t_native_double),
            ("empty_complex", api.h5t_complex),
            ("empty_int", api.h5t_native_int),
        ] {
            let dset_id = writer
                .create_dataset_2d(writer.file_id, name, dtype, &[0], &[0])
                .unwrap();
            match name {
                "empty_double" => writer.write_dataset_f64(dset_id, &[]).unwrap(),
                "empty_complex" => writer.write_dataset_complex(dset_id, &[]).unwrap(),
                _ => {
                    writer.write_dataset_int(dset_id, &[]).unwrap();
                    writer.read_dataset_int(dset_id, &mut []).unwrap();
                }
            }
            writer.close_dataset(dset_id).unwrap();
        }
        writer.close().unwrap();
    }

    #[test]
    fn test_hdf5_dataset_extent_validation() {
        let _guard = HDF5_TEST_LOCK.lock().unwrap_or_else(|err| err.into_inner());
        let Some(api) = hdf5_api_or_skip("HDF5 dataset extent validation test") else {
            return;
        };
        let directory = TestDirectory::new();
        let path = directory.0.join("dataset_extents.h5");
        let writer = Hdf5Writer::open_or_create(path.to_str().unwrap()).unwrap();
        let dims = [2, 2];
        for (name, shape, maxdims) in [
            ("short_maxdims", &dims[..], &dims[..1]),
            ("long_maxdims", &dims[..1], &dims[..]),
            ("excessive_rank", &[1; 33][..], &[1; 33][..]),
        ] {
            assert_eq!(
                writer
                    .create_dataset_2d(writer.file_id, name, api.h5t_native_int, shape, maxdims)
                    .unwrap_err(),
                "Invalid dataspace dimension-array lengths"
            );
            assert!(!writer.dataset_exists(name).unwrap());
        }

        let scalar_id = writer
            .create_dataset_2d(writer.file_id, "scalar", api.h5t_native_int, &[], &[])
            .unwrap();
        writer.write_dataset_int(scalar_id, &[77]).unwrap();
        let mut scalar_read = [-1];
        writer
            .read_dataset_int(scalar_id, &mut scalar_read)
            .unwrap();
        assert_eq!(scalar_read, [77]);
        let scalar_source = [99];
        assert!(
            writer
                .write_dataset_int(scalar_id, &scalar_source[..0])
                .is_err()
        );
        assert!(
            writer
                .read_dataset_int(scalar_id, &mut scalar_read[..0])
                .is_err()
        );
        assert_eq!(scalar_read, [77]);
        assert!(
            writer
                .create_dataset_2d(writer.file_id, "scalar", api.h5t_native_int, &[1], &[1])
                .is_err(),
            "A scalar and a one-element vector have different shapes"
        );
        writer.close_dataset(scalar_id).unwrap();

        let dset_id = writer
            .create_dataset_2d(writer.file_id, "matrix", api.h5t_native_int, &dims, &dims)
            .unwrap();
        writer
            .write_dataset_int(dset_id, &[11, 22, 33, 44])
            .unwrap();
        for requested in [&[4][..], &[1, 4][..], &[2, 3][..]] {
            assert!(
                writer
                    .create_dataset_2d(
                        writer.file_id,
                        "matrix",
                        api.h5t_native_int,
                        requested,
                        requested
                    )
                    .is_err(),
                "Existing dataset must match the exact dimensions"
            );
        }
        let reopened = writer
            .create_dataset_2d(writer.file_id, "matrix", api.h5t_native_int, &dims, &dims)
            .unwrap();
        writer.close_dataset(reopened).unwrap();
        let extent_backing = [2, 2, 1];
        for invalid_rank in [
            &extent_backing[..0],
            &extent_backing[..1],
            &extent_backing[..3],
        ] {
            assert_eq!(
                writer
                    .set_dataset_extent(dset_id, invalid_rank)
                    .unwrap_err(),
                "Dataset resize dimensions have the wrong rank"
            );
        }
        let mut persisted = [0; 4];
        writer.read_dataset_int(dset_id, &mut persisted).unwrap();
        assert_eq!(persisted, [11, 22, 33, 44]);
        writer.close_dataset(dset_id).unwrap();

        writer.close().unwrap();
        let output = directory.0.join("invalid_output.h5");
        let lock = directory.0.join("invalid_output.lock");
        let original = b"Existing output must survive invalid dimensions";
        for preexisting in [false, true] {
            if preexisting {
                std::fs::write(&output, original).unwrap();
            }
            for (shape, reason) in [
                (&[u64::MAX, u64::MAX, 1][..], "dimension product overflow"),
                (&[2, 1][..], "y length 1 != product of dims"),
                (&[1, 1][..], "last y dim 1 != z length 2"),
            ] {
                let z = if shape == [1, 1] {
                    &[0.0, 0.5][..]
                } else {
                    &[0.0][..]
                };
                let err = super::io::scan_write_point(
                    output.to_str().unwrap(),
                    "field",
                    &[Complex::new(1.0, 0.0)],
                    shape,
                    "z",
                    z,
                    Some(lock.to_str().unwrap()),
                )
                .unwrap_err();
                assert!(err.contains(reason), "{err}");
                assert!(!lock.exists());
                if preexisting {
                    assert_eq!(std::fs::read(&output).unwrap(), original);
                } else {
                    assert!(!output.exists());
                }
            }
        }
    }

    #[test]
    fn test_hdf5_queue_extent_validation() {
        let _guard = HDF5_TEST_LOCK.lock().unwrap_or_else(|err| err.into_inner());
        let Some(api) = hdf5_api_or_skip("HDF5 queue extent validation test") else {
            return;
        };
        let directory = TestDirectory::new();
        let existing_states = [2, 3, 1, 0];
        for (name, dims, total_points) in [
            ("wrong_length.h5", &[4][..], 5),
            ("wrong_rank.h5", &[2, 2][..], 4),
        ] {
            let path = directory.0.join(name);
            let qfile = path.to_str().unwrap();
            {
                let writer = Hdf5Writer::open_or_create(qfile).unwrap();
                let dset_id = writer
                    .create_dataset_2d(writer.file_id, "qdata", api.h5t_native_int, dims, dims)
                    .unwrap();
                writer.write_dataset_int(dset_id, &existing_states).unwrap();
                writer.close_dataset(dset_id).unwrap();
                writer.close().unwrap();
            }
            let queue = ScanQueue::new(qfile, total_points);
            assert!(queue.checkout_next_index().is_err());
            assert!(queue.mark_completed(0, true).is_err());
            let c_path = std::ffi::CString::new(qfile).unwrap();
            let queue_ptr = unsafe { super::scans::init_scan_queue(c_path.as_ptr(), total_points) };
            unsafe { super::scans::free_scan_queue(queue_ptr) };
            assert!(
                queue_ptr.is_null(),
                "A mismatched existing queue must fail initialization"
            );
            let reader = Hdf5Writer::open_existing(qfile).unwrap();
            let dset_id = reader.open_dataset_2d(reader.file_id, "qdata").unwrap();
            let mut persisted = [0; 4];
            reader.read_dataset_int(dset_id, &mut persisted).unwrap();
            reader.close_dataset(dset_id).unwrap();
            reader.close().unwrap();
            assert_eq!(persisted, existing_states);
        }

        let path = directory.0.join("new_queue.h5");
        let qfile = path.to_str().unwrap();
        let c_path = std::ffi::CString::new(qfile).unwrap();
        let queue_ptr = unsafe { super::scans::init_scan_queue(c_path.as_ptr(), 4) };
        assert!(!queue_ptr.is_null(), "A new valid queue must initialize");
        unsafe { super::scans::free_scan_queue(queue_ptr) };
        {
            let writer = Hdf5Writer::open_existing(qfile).unwrap();
            let dset_id = writer.open_dataset_2d(writer.file_id, "qdata").unwrap();
            let mut initialized = [-1; 4];
            writer.read_dataset_int(dset_id, &mut initialized).unwrap();
            assert_eq!(initialized, [0; 4]);
            writer.write_dataset_int(dset_id, &existing_states).unwrap();
            writer.close_dataset(dset_id).unwrap();
            writer.close().unwrap();
        }
        let queue_ptr = unsafe { super::scans::init_scan_queue(c_path.as_ptr(), 4) };
        assert!(!queue_ptr.is_null(), "A matching queue must reopen");
        unsafe { super::scans::free_scan_queue(queue_ptr) };
        {
            let reader = Hdf5Writer::open_existing(qfile).unwrap();
            let dset_id = reader.open_dataset_2d(reader.file_id, "qdata").unwrap();
            let mut persisted = [0; 4];
            reader.read_dataset_int(dset_id, &mut persisted).unwrap();
            reader.close_dataset(dset_id).unwrap();
            reader.close().unwrap();
            assert_eq!(
                persisted, existing_states,
                "Reopening must preserve progress"
            );
        }
        assert_eq!(
            ScanQueue::new(qfile, 4).checkout_next_index().unwrap(),
            Some(3)
        );

        let missing_parent = directory.0.join("missing").join("queue.h5");
        let c_path = std::ffi::CString::new(missing_parent.to_str().unwrap()).unwrap();
        let queue_ptr = unsafe { super::scans::init_scan_queue(c_path.as_ptr(), 4) };
        unsafe { super::scans::free_scan_queue(queue_ptr) };
        assert!(
            queue_ptr.is_null(),
            "I/O failure must fail queue initialization"
        );

        let non_hdf5_path = directory.0.join("existing_text.h5");
        let original = b"Preserve this existing non-HDF5 file";
        std::fs::write(&non_hdf5_path, original).unwrap();
        assert!(Hdf5Writer::open_or_create(non_hdf5_path.to_str().unwrap()).is_err());
        assert_eq!(std::fs::read(&non_hdf5_path).unwrap(), original);
        let c_path = std::ffi::CString::new(non_hdf5_path.to_str().unwrap()).unwrap();
        let queue_ptr = unsafe { super::scans::init_scan_queue(c_path.as_ptr(), 4) };
        unsafe { super::scans::free_scan_queue(queue_ptr) };
        assert!(
            queue_ptr.is_null(),
            "A non-HDF5 queue file must fail initialization"
        );
        assert_eq!(std::fs::read(&non_hdf5_path).unwrap(), original);
    }

    #[test]
    fn test_hdf5_scan_queue_flock() {
        let _guard = HDF5_TEST_LOCK.lock().unwrap_or_else(|err| err.into_inner());
        let Some(api) = hdf5_api_or_skip("HDF5 ScanQueue flock test") else {
            return;
        };
        let directory = TestDirectory::new();
        let path = directory.0.join("test_queue.h5");
        let qfile = path.to_str().unwrap();
        // ScanQueue operates on an existing queue; its caller owns creation.
        {
            let writer = Hdf5Writer::open_or_create(qfile).unwrap();
            let dset_id = writer
                .create_dataset_2d(writer.file_id, "qdata", api.h5t_native_int, &[4], &[4])
                .unwrap();
            writer.write_dataset_int(dset_id, &[0; 4]).unwrap();
            writer.close_dataset(dset_id).unwrap();
            writer.close().unwrap();
        }
        let queue = ScanQueue::new(qfile, 4);

        let idx0 = queue.checkout_next_index().unwrap();
        assert_eq!(idx0, Some(0));

        let idx1 = queue.checkout_next_index().unwrap();
        assert_eq!(idx1, Some(1));

        queue.mark_completed(0, true).unwrap();
        queue.mark_completed(1, false).unwrap();

        let idx2 = queue.checkout_next_index().unwrap();
        assert_eq!(idx2, Some(2));
        let idx3 = queue.checkout_next_index().unwrap();
        assert_eq!(idx3, Some(3));

        let idx4 = queue.checkout_next_index().unwrap();
        assert_eq!(idx4, None);

        queue.mark_completed(2, true).unwrap();
        queue.mark_completed(3, true).unwrap();

        let idx5 = queue.checkout_next_index().unwrap();
        assert_eq!(idx5, None);
        // Completion persists the state; queue-file removal belongs to the caller.
        assert!(path.is_file());
        let reader = Hdf5Writer::open_existing(qfile).unwrap();
        let mut qdata = [0; 4];
        reader
            .with_existing_int_dataset_2d("qdata", &mut qdata, |reader, dset_id, qdata| {
                reader.read_dataset_int(dset_id, qdata)
            })
            .unwrap();
        reader.close().unwrap();
        assert_eq!(qdata, [2, 3, 2, 2]);
        unsafe {
            use super::scans::{
                checkout_next_index, free_scan_queue, init_scan_queue, mark_completed,
            };
            let null = std::ptr::null_mut();
            assert!(init_scan_queue(std::ptr::null(), 4).is_null());
            assert_eq!(checkout_next_index(null), -1);
            assert_eq!(mark_completed(null, 0, 1), -1);
            free_scan_queue(null);
        }
    }

    #[test]
    fn test_gpu_qdht_numerical_equivalence() {
        let Some(_) = crate::cuda::test_gpu_context("GPU QDHT test") else {
            return;
        };
        let qdht = Qdht::new(64, 10.);
        let input: Vec<_> = qdht
            .r
            .iter()
            .map(|&r| Complex::new((-r * r).exp(), r.sin()))
            .collect();
        let mut output = vec![Complex::new(f64::NAN, f64::NAN); qdht.n_r];
        qdht.transform(&input, &mut output);
        check_projection(&qdht, &input, &output);

        // Read the actual cuBLAS destinations. An automatic Rayon fallback
        // could otherwise pass for GPU execution.
        let buffers = qdht.gpu_buffers.get().unwrap().as_ref().unwrap();
        let mut re = vec![f64::NAN; qdht.n_r];
        let mut im = re.clone();
        buffers.d_output_re.copy_to_host(&mut re).unwrap();
        buffers.d_output_im.copy_to_host(&mut im).unwrap();
        for (i, &value) in output.iter().enumerate() {
            assert_eq!(Complex::new(re[i], im[i]), value, "device output {i}");
        }
    }

    #[test]
    fn test_zeisberger_neff_ffi() {
        use super::ffi::{free_zeisberger_neff, init_zeisberger_neff, zeisberger_neff_vector};
        let radius = 150e-6;
        let wall = 550e-9;
        let frequencies = [2e15, 2.35e15, 2.7e15, 3e15];
        let core = [1.000035, 1.000040, 1.000048, 1.00005];
        let core_im = [0., 0., 2e-8, 1e-8];
        let clad = [1.453, 1.454, 1.456, 1.459];
        let clad_im = [0., 0., 1e-5, 3e-5];
        let calculate = |kind: u32, root: f64, enabled: u32, scale: f64| {
            let m = if kind < 2 { 1. } else { 0. };
            let mut re = [f64::NAN; 4];
            let mut im = re;
            unsafe {
                let h = init_zeisberger_neff(root, m, kind, wall, enabled, scale);
                assert!(!h.is_null());
                let eval = |handle, out_re, out_im| {
                    zeisberger_neff_vector(
                        handle,
                        frequencies.as_ptr(),
                        core.as_ptr(),
                        core_im.as_ptr(),
                        clad.as_ptr(),
                        clad_im.as_ptr(),
                        radius,
                        out_re,
                        out_im,
                        frequencies.len(),
                    )
                };
                let codes = [
                    eval(std::ptr::null(), re.as_mut_ptr(), im.as_mut_ptr()),
                    eval(h, std::ptr::null_mut(), im.as_mut_ptr()),
                    eval(h, re.as_mut_ptr(), std::ptr::null_mut()),
                    eval(h, re.as_mut_ptr(), im.as_mut_ptr()),
                ];
                free_zeisberger_neff(h);
                assert_eq!(codes, [-1, -1, -1, 0]);
            }
            let direct = ZeisbergerNeff::new(root, m, kind as u8, wall, enabled != 0, scale);
            for i in 0..frequencies.len() {
                let expected = direct.neff_one(
                    frequencies[i],
                    Complex::new(core[i], core_im[i]),
                    Complex::new(clad[i], clad_im[i]),
                    radius,
                );
                assert!((re[i] - expected.re).abs() < 1e-13, "kind {kind}, real {i}");
                assert!((im[i] - expected.im).abs() < 1e-20, "kind {kind}, imag {i}");
                if enabled == 0 {
                    assert_eq!(im[i], 0.);
                }
            }
            Complex::new(re[0], im[0])
        };
        // Amalthea.Antiresonant._neff at the first sample. The synthetic
        // EH branch accepts the supplied root directly, as does Rust.
        let j0 = 2.40482556;
        let j1 = 3.83170597;
        for (kind, root, index, loss) in [
            (0, j0, 1.0000320933153133, 7.723904980074767e-11),
            (1, j1, 1.0000276206120233, 3.124371817168593e-10),
            (2, j1, 1.0000276615383985, 1.1451759565333586e-10),
            (3, j1, 1.0000276527275624, 5.103567677803825e-10),
        ] {
            let full = calculate(kind, root, 1, 1.);
            let half = calculate(kind, root, 1, 0.5);
            let off = calculate(kind, root, 0, 0.);
            assert!((full.re - index).abs() < 1e-13);
            assert!((full.im / loss - 1.).abs() < 1e-12);
            assert_eq!(half.im, 0.5 * full.im);
            assert_eq!(full.re, off.re);
        }
        let he = calculate(0, j1, 1, 1.);
        let eh = calculate(1, j1, 1, 1.);
        assert!(he.re - eh.re > 1e-13);
        assert_eq!(he.im, eh.im);
        unsafe { free_zeisberger_neff(std::ptr::null_mut()) };
    }

    #[test]
    fn test_marcatili_neff_ffi() {
        use super::ffi::{free_marcatili_neff, init_marcatili_neff, marcatili_neff_vector};
        use std::ptr::{null, null_mut};
        let nwg_re = [1.2e-5, 1.3e-5, 1.4e-5, 1.5e-5];
        let nwg_im = [2.0e-9, 2.1e-9, 2.2e-9, 2.3e-9];
        let nco_re = [1.000035, 1.000038, 1.000043, 1.000051];
        let nco_im = [0., 0., 7e-9, 1e-8];
        let n = nwg_re.len();
        let init = |x, y, len, model, loss| unsafe { init_marcatili_neff(x, y, len, model, loss) };
        let x = nwg_re.as_ptr();
        let y = nwg_im.as_ptr();
        assert!(init(null(), y, n, 0, 1).is_null());
        assert!(init(x, null(), n, 0, 1).is_null());
        assert!(init(x, y, 0, 0, 1).is_null());
        unsafe { free_marcatili_neff(null_mut()) };
        for model in [0, 1] {
            let mut full = [Complex::new(0., 0.); 4];
            for loss in [1, 0] {
                let h = init(x, y, n, model, loss);
                assert!(!h.is_null());
                let mut re = [f64::NAN; 4];
                let mut im = re;
                unsafe {
                    let eval = |handle, a, b| {
                        marcatili_neff_vector(handle, nco_re.as_ptr(), nco_im.as_ptr(), a, b, n)
                    };
                    let codes = [
                        eval(null(), re.as_mut_ptr(), im.as_mut_ptr()),
                        eval(h, null_mut(), im.as_mut_ptr()),
                        eval(h, re.as_mut_ptr(), null_mut()),
                        eval(h, re.as_mut_ptr(), im.as_mut_ptr()),
                    ];
                    free_marcatili_neff(h);
                    assert_eq!(codes, [-1, -1, -1, 0]);
                }
                for i in 0..n {
                    if loss == 0 {
                        assert_eq!(im[i], 0.);
                        assert_eq!(re[i], full[i].re);
                        continue;
                    }
                    let core = Complex::new(nco_re[i], nco_im[i]);
                    let guide = Complex::new(nwg_re[i], nwg_im[i]);
                    let value = Complex::new(re[i], im[i]);
                    // Check the equation for the supplied waveguide term.
                    // The sign convention used to construct it is separate.
                    let residual = if model == 0 {
                        value * value + guide - core * core
                    } else {
                        value + guide - (core * core + 1.) / 2.
                    };
                    assert!(re[i] > 0. && im[i].abs() > 1e-11);
                    assert!(
                        residual.norm() < 1e-15,
                        "model {model}, sample {i}: {residual}"
                    );
                    full[i] = value;
                }
            }
        }
    }

    #[test]
    fn test_qdht_ffi() {
        use super::ffi::{
            free_qdht_ffi, init_qdht_ffi, qdht_ffi_ldiv_cplx, qdht_ffi_ldiv_real,
            qdht_ffi_mul_cplx, qdht_ffi_mul_real, qdht_ffi_set_blas_mode,
            qdht_ffi_set_deterministic,
        };
        use std::ptr::{null, null_mut};
        const R: usize = 8;
        let forward = 2.5;
        let inverse = 1. / forward;
        // Julia supplies column-major data. A symmetric matrix would
        // conceal a transposed coefficient read in any of the four paths.
        let coeff = |r: usize, s: usize| (1. + r as f64 - 0.25 * s as f64) / 32.;
        let matrix: Vec<_> = (0..R * R).map(|i| coeff(i % R, i / R)).collect();
        let init = |ptr, n| unsafe { init_qdht_ffi(ptr, n, forward, inverse, 2) };
        assert!(init(null(), R).is_null());
        assert!(init(matrix.as_ptr(), 0).is_null());
        let handle = init(matrix.as_ptr(), R);
        assert!(!handle.is_null());
        unsafe {
            assert_eq!(qdht_ffi_set_blas_mode(null_mut(), 1), -1);
            assert_eq!(qdht_ffi_set_deterministic(null_mut(), 1), -1);
            for invalid in [-1, 3] {
                assert_eq!(qdht_ffi_set_blas_mode(handle, invalid), -1);
            }
        }
        // Request each policy, including a deterministic override, and
        // grow then reuse the same scratch allocation at a smaller size.
        for (mode, deterministic, times) in [(0, 0, 16), (1, 0, 65), (2, 0, 16), (2, 1, 3)] {
            assert_eq!(unsafe { qdht_ffi_set_blas_mode(handle, mode) }, 0);
            assert_eq!(
                unsafe { qdht_ffi_set_deterministic(handle, deterministic) },
                0
            );
            for (apply, width, scale) in [
                (
                    qdht_ffi_mul_real as unsafe extern "C" fn(_, _, _, _) -> _,
                    1,
                    forward,
                ),
                (qdht_ffi_ldiv_real, 1, inverse),
                (qdht_ffi_mul_cplx, 2, forward),
                (qdht_ffi_ldiv_cplx, 2, inverse),
            ] {
                let initial: Vec<_> = (0..width * times * (R + 1))
                    .map(|i| {
                        if i % width == 0 {
                            (i as f64).sin()
                        } else {
                            (0.3 * i as f64).cos()
                        }
                    })
                    .collect();
                let mut data = initial.clone();
                unsafe {
                    assert_eq!(apply(null_mut(), data.as_mut_ptr(), times, R), -1);
                    assert_eq!(apply(handle, null_mut(), times, R), -1);
                    assert_eq!(apply(handle, data.as_mut_ptr(), times, R + 1), -1);
                    assert_eq!(data, initial);
                    assert_eq!(apply(handle, data.as_mut_ptr(), times, R), 0);
                }
                let stride = width * times;
                for (i, value) in data[..stride * R].iter().enumerate() {
                    let expected = scale
                        * (0..R)
                            .map(|s| coeff(i / stride, s) * initial[i % stride + s * stride])
                            .sum::<f64>();
                    assert!(
                        (value - expected).abs() < 1e-14,
                        "mode={mode} width={width} scale={scale} sample={i}"
                    );
                }
                assert_eq!(data[stride * R..], initial[stride * R..]);
            }
        }
        unsafe {
            free_qdht_ffi(handle);
            free_qdht_ffi(null_mut());
        }
    }
}
