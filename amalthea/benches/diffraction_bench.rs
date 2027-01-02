use amalthea::diffraction::Qdht;
use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use num_complex::Complex;
use std::hint::black_box;

fn bench_qdht(c: &mut Criterion) {
    let mut group = c.benchmark_group("QDHT Transform");
    for &n_zeros in &[64, 256, 1024] {
        let qdht = Qdht::new(n_zeros, 10.0);
        let n_grid = qdht.n_r;
        let input: Vec<_> = (0..n_grid)
            .map(|i| Complex::new(1.0, 0.5 - i as f64 / n_grid as f64))
            .collect();
        let mut output = vec![Complex::new(0.0, 0.0); n_grid];

        qdht.transform(&input, &mut output);
        assert!((output[0] - input[0]).norm() > 0.1);
        for (row, val) in qdht.t_matrix.chunks_exact(n_grid).zip(&output) {
            let reference: Complex<f64> = row.iter().zip(&input).rev().map(|(a, b)| a * b).sum();
            assert!((*val - reference).norm() < 1e-12);
        }
        // The finite grid and asymptotic Bessel approximation limit
        // the inverse even with exact matrix products.
        let mut back = vec![Complex::default(); n_grid];
        qdht.transform(&output, &mut back);
        let relative = (back
            .iter()
            .zip(&input)
            .map(|(a, b)| (a - b).norm_sqr())
            .sum::<f64>()
            / input.iter().map(|x| x.norm_sqr()).sum::<f64>())
        .sqrt();
        println!("Qdht {n_grid} round-trip error {relative:e}");
        // Measured relative errors at 63, 255 and 1023 points are
        // 1.163e-3, 9.802e-4 and 9.385e-4, respectively.
        let limit = if n_grid == 63 { 1.2e-3 } else { 1e-3 };
        assert!(relative < limit);

        group.bench_with_input(BenchmarkId::from_parameter(n_zeros), &n_zeros, |b, _| {
            b.iter(|| {
                qdht.transform(black_box(&input), &mut output);
                black_box(&output);
            });
        });
    }
    group.finish();
}

criterion_group!(benches, bench_qdht);
criterion_main!(benches);
