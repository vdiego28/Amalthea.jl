use amalthea::stepper::Dopri5Stepper;
use criterion::{BatchSize, BenchmarkId, Criterion, criterion_group, criterion_main};
use num_complex::Complex;
use std::hint::black_box;

fn bench_stepper(c: &mut Criterion) {
    let mut group = c.benchmark_group("Dopri5 Stepper Step");
    let lin_op = |_z1: f64, _z2: f64, y_in: &[Complex<f64>], y_out: &mut [Complex<f64>]| {
        y_out.copy_from_slice(y_in);
    };
    let rhs = |_z: f64, y_in: &[Complex<f64>], dy_out: &mut [Complex<f64>]| {
        for i in 0..y_in.len() {
            dy_out[i] = -0.5 * y_in[i];
        }
    };

    for &size in &[512, 2048] {
        // Prime FSAL outside the timed region. Reusing a decaying state
        // indefinitely would eventually time subnormals or a zero field.
        let prepared = || {
            let mut stepper = Dopri5Stepper::new(size, 1e-4, 1e-6);
            let mut y = vec![Complex::new(1.0, 0.0); size];
            let mut fsal = false;
            let (_, ok) = stepper
                .step(&mut y, 0.0, 0.1, lin_op, rhs, &mut fsal)
                .unwrap();
            assert!(ok && fsal);
            (stepper, y, fsal)
        };
        let advance = |(s, y, fsal): &mut (Dopri5Stepper, Vec<Complex<f64>>, bool)| {
            let (next, ok) = s.step(y, 0.1, 0.1, lin_op, rhs, fsal).unwrap();
            assert!(ok && next.is_finite() && next > 0.0);
            black_box(y);
        };
        let mut check = prepared();
        advance(&mut check);
        assert!(
            check
                .1
                .iter()
                .all(|v| (*v - (-0.1_f64).exp()).norm() < 1e-10)
        );

        group.bench_with_input(BenchmarkId::from_parameter(size), &size, |b, _| {
            b.iter_batched_ref(prepared, advance, BatchSize::PerIteration);
        });
    }
    group.finish();
}

criterion_group!(benches, bench_stepper);
criterion_main!(benches);
