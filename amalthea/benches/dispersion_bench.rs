use amalthea::dispersion::ChebyshevDispersion;
use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use std::hint::black_box;

fn bench_dispersion(c: &mut Criterion) {
    let mut group = c.benchmark_group("Chebyshev Dispersion Evaluation");
    let ω_min = 1.0;
    let ω_max = 10.0;
    let degree = 8;

    let cheb = ChebyshevDispersion::fit(ω_min, ω_max, degree, |ω| 3.0 * ω * ω - 4.0 * ω + 5.0);

    for &n_omega in &[512, 2048] {
        let grid: Vec<f64> = (0..n_omega)
            .map(|i| ω_min + (i as f64) * (ω_max - ω_min) / (n_omega as f64))
            .collect();

        for &ω in &grid {
            let (value, first, second) = cheb.evaluate_derivatives(ω);
            assert!((value - (3.0 * ω * ω - 4.0 * ω + 5.0)).abs() < 1e-10);
            assert!((first - (6.0 * ω - 4.0)).abs() < 1e-10);
            assert!((second - 6.0).abs() < 1e-10);
        }
        group.bench_with_input(BenchmarkId::from_parameter(n_omega), &n_omega, |b, _| {
            b.iter(|| {
                for &ω in &grid {
                    black_box(cheb.evaluate_derivatives(black_box(ω)));
                }
            });
        });
    }
    group.finish();
}

criterion_group!(benches, bench_dispersion);
criterion_main!(benches);
