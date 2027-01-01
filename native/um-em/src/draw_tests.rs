use super::*;
use crate::kernel::tests::{classes, params};
use crate::rng::{stream, REALIZATION};

fn draws(list: &[(&[u32], u64)], targets: usize, m: u64) -> Vec<Vec<f64>> {
    let (c, n) = classes(targets, list);
    let plan = Plan::new(&c, &n);
    (0..m).map(|r| {
        let mut v = vec![0.0; targets];
        plan.draw(&mut stream(&[42], REALIZATION, 0, r), &params()).iter().for_each(|&(t, x)| v[t as usize] = x as f64);
        v
    }).collect()
}

fn moments(x: &[Vec<f64>], t: usize) -> (f64, f64) {
    let m = x.iter().map(|v| v[t]).sum::<f64>() / x.len() as f64;
    (m, x.iter().map(|v| (v[t] - m) * (v[t] - m)).sum::<f64>() / (x.len() - 1) as f64)
}

#[test]
fn every_realization_keeps_every_read_and_singles_stay() {
    let list: &[(&[u32], u64)] = &[(&[0], 200), (&[1], 5), (&[0, 1], 100), (&[2], 50), (&[1, 3], 40), (&[0, 3], 20),
                                   (&[4], 9), (&[5, 6], 30), (&[5], 3)];
    for v in draws(list, 7, 50) {
        assert_eq!(v.iter().sum::<f64>(), 457.0);
        assert!(v[0] >= 200.0 && v[1] >= 5.0 && v[2] == 50.0 && v[4] == 9.0 && v[5] >= 3.0);
    }
}

#[test]
fn a_realization_is_reproducible_from_its_stream() {
    let list: &[(&[u32], u64)] = &[(&[0], 20), (&[0, 1], 100), (&[1, 2], 40), (&[0, 2], 20)];
    assert_eq!(draws(list, 3, 5), draws(list, 3, 5));
    let d = draws(list, 3, 5);
    assert!(d.iter().any(|v| v != &d[0]));
}

#[test]
fn one_shared_class_follows_its_beta_binomial_posterior() {
    // shares ~ Dirichlet(0.5 + 30, 0.5 + 10); the 40 shared reads are binomial given the share
    let d = draws(&[(&[0], 30), (&[1], 10), (&[0, 1], 40)], 2, 20000);
    let (a, b, n) = (30.5, 10.5, 40.0);
    let mean = 30.0 + n * a / (a + b);
    let var = n * a * b * (a + b + n) / ((a + b) * (a + b) * (a + b + 1.0));
    let (m, v) = moments(&d, 0);
    assert!((m - mean).abs() < 5.0 * (var / 20000.0).sqrt(), "mean {m} vs {mean}");
    assert!((v / var - 1.0).abs() < 0.08, "variance {v} vs {var}");
}

#[test]
fn a_shared_class_without_unique_reads_is_symmetric_and_overdispersed() {
    // Dirichlet(0.5, 0.5) shares: mean 50, variance n * a * b * (a + b + n) / ((a + b)^2 (a + b + 1)) = 1262.5
    let d = draws(&[(&[0, 1], 100)], 2, 20000);
    let (m, v) = moments(&d, 0);
    assert!((m - 50.0).abs() < 5.0 * (1262.5f64 / 20000.0).sqrt(), "mean {m}");
    assert!((v / 1262.5 - 1.0).abs() < 0.08, "variance {v}");
}

#[test]
fn crossing_classes_are_drawn_around_the_expected_counts() {
    let list: &[(&[u32], u64)] = &[(&[0], 2000), (&[1], 500), (&[2], 300), (&[0, 1], 400), (&[1, 2], 300), (&[0, 2], 200)];
    let (c, n) = classes(3, list);
    let fit = crate::kernel::fit(&c, &n, &params());
    let d = draws(list, 3, 400);
    for &(t, expected) in &fit.counts {
        let (m, v) = moments(&d, t as usize);
        assert!(v > 0.0);
        assert!((m - expected).abs() < 0.02 * expected, "target {t}: mean {m} vs expected {expected}");
    }
}

#[test]
fn small_and_large_classes_use_the_same_distribution() {
    // the same shares with 16 reads (read by read) and with 17 (one multinomial): mean reads / n must agree
    let small = draws(&[(&[0], 300), (&[1], 100), (&[0, 1], 16), (&[1, 2], 16), (&[0, 2], 16), (&[2], 50)], 3, 6000);
    let large = draws(&[(&[0], 300), (&[1], 100), (&[0, 1], 17), (&[1, 2], 17), (&[0, 2], 17), (&[2], 50)], 3, 6000);
    for (t, own) in [(0usize, 300.0), (1, 100.0), (2, 50.0)] {
        let (a, b) = ((moments(&small, t).0 - own) / 16.0, (moments(&large, t).0 - own) / 17.0);
        assert!((a - b).abs() < 0.02, "target {t}: {a} vs {b}");
    }
}

#[test]
fn the_laminar_part_keeps_the_classes_with_the_most_reads() {
    let (c, n) = classes(4, &[(&[0, 1], 100), (&[1, 2], 40), (&[0, 1, 2], 30), (&[2, 3], 5), (&[0], 1)]);
    let g = &crate::kernel::groups(&c, &n)[0];
    assert_eq!(laminar_part(g), vec![true, false, true, false]);
}
