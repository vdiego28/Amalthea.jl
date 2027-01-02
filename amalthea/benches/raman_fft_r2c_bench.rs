// docs/dev/BACKLOG.md Phase J.3 / native-port/MATH.md §8.4 — timeboxed
// measure-first spike, Criterion-only, no production code touched by this
// file itself.
//
// Both resident FFT-convolution Raman kernels (native `rhs_mode_avg_env`
// Step 3c / `:SiO2`, and Julia's `RamanPolarEnv` fallback) pad the
// intensity `0.5·|E|²` and the impulse response `h` to a doubled grid and
// run a full complex-to-complex FFT convolution, even though both operands
// are mathematically real. This bench isolates the per-RHS-call hot
// path — forward transform, elementwise multiply by the (precomputed)
// response spectrum, inverse transform — and compares:
//   - "c2c": today's approach, `ComplexFft1d` on an `n_over`-length
//     `Complex<f64>` buffer with a zero imaginary part.
//   - "r2c": a `RealFft1d` pair on the same `n_over`-length real buffer,
//     spectrum length `n_over/2+1`.
// Response-spectrum setup (once per `solve`, not per RHS call) is
// deliberately excluded from the timed region.
//
// Decision rule (S1.6/S5.1 add/measure/revert discipline): only wire this
// into `native.rs`/`Nonlinear.jl` production code if r2c clears a
// meaningful speedup (>1.3x, matching the S1 item 6 SoA-spike bar) at the
// grid sizes real configs actually hit.
use amalthea::fftw::{ComplexFft1d, FftwApi, RealFft1d};
use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use num_complex::Complex;
use std::hint::black_box;

const FFTW_ESTIMATE: u32 = 1 << 6;

fn load_api() -> FftwApi {
    let path = std::env::var("AMALTHEA_FFTW_LIB").ok();
    FftwApi::load(path.as_deref()).expect(
        "libfftw3 not found — set AMALTHEA_FFTW_LIB or install libfftw3-dev \
         (this bench needs the same FFTW native.rs dlopens at runtime)",
    )
}

fn bench_raman_fft_conv(c: &mut Criterion) {
    let api = load_api();
    let mut group = c.benchmark_group("raman_fft_conv_step3c");

    // n_time_over candidates spanning the range real EnvGrid configs land
    // in (power-of-two oversampled grids, MATH.md §5.3/§8.4); n_over is the
    // doubled padding length actually FFT'd in Step 3c / RamanPolarEnv.
    for &n_time_over in &[1024usize, 2048, 4096, 8192, 16384, 32768, 65536] {
        let n_over = 2 * n_time_over;

        // The two paths must see the same zero padding on every call.
        // FFTW's inverse is unnormalized. Feeding it back into the next
        // forward transform would turn this into an overflowing recurrence.
        let mut response = vec![0.0; n_over];
        let mut intensity = vec![0.0; n_over];
        for i in 0..n_time_over {
            let t = i as f64;
            response[i] = (-t / 50.0).exp() * (t / 10.0).sin();
            intensity[i] = 1.0 + (t * 0.001).sin().abs();
        }
        let complex = |data: &[f64]| {
            data.iter()
                .map(|&x| Complex::new(x, 0.0))
                .collect::<Vec<_>>()
        };
        let c2c = ComplexFft1d::new(&api, n_over, FFTW_ESTIMATE);
        let r2c = RealFft1d::new(&api, n_over, FFTW_ESTIMATE);
        let mut hw_complex = vec![Complex::default(); n_over];
        let mut hw_real = vec![Complex::default(); r2c.nspec()];
        c2c.forward(&mut complex(&response), &mut hw_complex);
        r2c.forward(&mut response, &mut hw_real);

        let mut ew_complex = vec![Complex::default(); n_over];
        let mut ew_real = vec![Complex::default(); r2c.nspec()];
        let mut input_complex = complex(&intensity);
        let mut input_real = intensity.clone();
        let mut convolve_complex = |output: &mut [Complex<f64>]| {
            c2c.forward(&mut input_complex, &mut ew_complex);
            for (e, h) in ew_complex.iter_mut().zip(&hw_complex) {
                *e *= h;
            }
            c2c.inverse(&mut ew_complex, output);
        };
        let mut convolve_real = |output: &mut [f64]| {
            r2c.forward(&mut input_real, &mut ew_real);
            for (e, h) in ew_real.iter_mut().zip(&hw_real) {
                *e *= h;
            }
            r2c.inverse(&mut ew_real, output);
        };

        let mut out_complex = vec![Complex::default(); n_over];
        let mut out_real = vec![0.0; n_over];
        convolve_complex(&mut out_complex);
        convolve_real(&mut out_real);
        // At t=1 only h[1] * intensity[0] contributes. Include the
        // imaginary residual in the full-field comparison.
        assert!((out_real[1] / n_over as f64 - response[1]).abs() < 1e-12);
        let delta: f64 = out_complex
            .iter()
            .zip(&out_real)
            .map(|(a, b)| (*a - *b).norm_sqr())
            .sum();
        let energy: f64 = out_real.iter().map(|y| y * y).sum();
        assert!((delta / energy).sqrt() < 1e-12);

        group.bench_with_input(
            BenchmarkId::new("c2c", n_time_over),
            &n_time_over,
            |b, _| {
                b.iter(|| {
                    convolve_complex(black_box(&mut out_complex));
                    black_box(&out_complex);
                });
            },
        );
        group.bench_with_input(
            BenchmarkId::new("r2c", n_time_over),
            &n_time_over,
            |b, _| {
                b.iter(|| {
                    convolve_real(black_box(&mut out_real));
                    black_box(&out_real);
                });
            },
        );
        assert_eq!(input_real, intensity);
        assert_eq!(input_complex, complex(&intensity));
    }
    group.finish();
}

criterion_group!(benches, bench_raman_fft_conv);
criterion_main!(benches);
