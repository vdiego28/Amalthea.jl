use amalthea::raman::{RamanOscillator, TimeDomainRamanSolver};
use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};

use std::hint::black_box;

fn bench_raman(c: &mut Criterion) {
    let mut group = c.benchmark_group("Raman ADE Solver");
    let osc = RamanOscillator {
        omega: 1e12,
        gamma: 2e11,
        coupling: 0.1,
    };
    let dt = 1e-14;

    for &nt in &[1000, 4000, 16000] {
        let mut solver = TimeDomainRamanSolver::new(vec![osc], dt);
        let intensity = vec![1e15; nt];
        let mut raman_pol = vec![0.0; nt];

        // Analytic damped oscillator driven by a constant intensity.
        let scale =
            intensity[0] * osc.coupling * osc.omega / (osc.omega.powi(2) + osc.gamma.powi(2));
        solver.solve(&intensity, &mut raman_pol);
        for (i, &value) in raman_pol.iter().enumerate() {
            let t = i as f64 * dt;
            let (sin, cos) = (osc.omega * t).sin_cos();
            let expected = 1.0 - (-osc.gamma * t).exp() * (cos + osc.gamma / osc.omega * sin);
            assert!((value / scale - expected).abs() < 1e-11);
        }
        group.bench_with_input(BenchmarkId::from_parameter(nt), &nt, |b, _| {
            b.iter(|| {
                solver.solve(black_box(&intensity), &mut raman_pol);
                black_box(&raman_pol);
            });
        });
    }
    group.finish();
}

criterion_group!(benches, bench_raman);
criterion_main!(benches);
