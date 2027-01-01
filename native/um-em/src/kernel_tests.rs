use super::*;

pub fn params() -> Params {
    Params { gap_tol: 0.5, dual_tol: Some(1e-4), max_iter: 200_000, prior: 0.5, sweeps: 500, expand: 16, sir: 256 }
}

pub fn classes(targets: usize, list: &[(&[u32], u64)]) -> (Classes, Vec<u64>) {
    let mut c = Classes { targets, start: vec![0], tgt: Vec::new() };
    for (k, _) in list {
        c.tgt.extend_from_slice(k);
        c.start.push(c.tgt.len());
    }
    (c, list.iter().map(|x| x.1).collect())
}

fn dense(fit: &Fit, targets: usize) -> Vec<f64> {
    let mut v = vec![0.0; targets];
    fit.counts.iter().for_each(|&(t, x)| v[t as usize] = x);
    v
}

/// Plain EM from the even split, run far past any tolerance: the reference maximum.
fn plain_em(c: &Classes, n: &[u64], rounds: usize) -> Vec<f64> {
    let total: f64 = n.iter().sum::<u64>() as f64;
    let mut theta = vec![1.0 / c.targets as f64; c.targets];
    for _ in 0..rounds {
        let mut next = vec![0.0; c.targets];
        for k in 0..c.len() {
            let s: f64 = c.class(k).iter().map(|&t| theta[t as usize]).sum();
            for &t in c.class(k) {
                next[t as usize] += n[k] as f64 * theta[t as usize] / s / total;
            }
        }
        theta = next;
    }
    theta.iter().map(|x| x * total).collect()
}

#[test]
fn singles_are_counted_as_they_are() {
    let (c, n) = classes(3, &[(&[0], 7), (&[2], 5)]);
    let fit = fit(&c, &n, &params());
    assert_eq!(fit.counts, vec![(0, 7.0), (2, 5.0)]);
    assert!(fit.converged && fit.iterations == 0);
}

#[test]
fn one_shared_class_is_split_in_proportion_to_the_unique_reads() {
    let (c, n) = classes(2, &[(&[0], 30), (&[1], 10), (&[0, 1], 40)]);
    assert_eq!(dense(&fit(&c, &n, &params()), 2), vec![60.0, 20.0]);
}

#[test]
fn a_shared_class_without_unique_reads_is_split_evenly() {
    let (c, n) = classes(3, &[(&[0, 1, 2], 9)]);
    assert_eq!(dense(&fit(&c, &n, &params()), 3), vec![3.0, 3.0, 3.0]);
}

#[test]
fn nested_classes_flow_down_the_tree() {
    // {0,1,2} holds {0,1}: the 12 outer reads follow the subtree reads (0,1: 20 + 10 + 30 = 60; 2: 20)
    let (c, n) = classes(3, &[(&[0], 20), (&[1], 10), (&[2], 20), (&[0, 1], 30), (&[0, 1, 2], 12)]);
    let got = dense(&fit(&c, &n, &params()), 3);
    let inner = 30.0 + 12.0 * 60.0 / 80.0;
    assert!((got[0] - (20.0 + inner * 20.0 / 30.0)).abs() < 1e-12);
    assert!((got[1] - (10.0 + inner * 10.0 / 30.0)).abs() < 1e-12);
    assert!((got[2] - (20.0 + 12.0 * 20.0 / 80.0)).abs() < 1e-12);
}

#[test]
fn crossing_classes_reach_the_maximum_within_the_certified_tolerance() {
    let (c, n) = classes(4, &[(&[0], 200), (&[1], 5), (&[0, 1], 100), (&[2], 50), (&[1, 3], 40), (&[0, 3], 20), (&[2, 3], 7)]);
    let fit = fit(&c, &n, &params());
    assert!(fit.converged && fit.iterations > 0);
    let got = dense(&fit, 4);
    let best = plain_em(&c, &n, 200_000);
    assert!((got.iter().sum::<f64>() - 422.0).abs() < 1e-9);
    assert!(loglik(&c, &n, &got) >= loglik(&c, &n, &best) - 1e-4);
    for t in 0..4 {
        assert!((got[t] - best[t]).abs() < 0.05, "{t}: {} vs {}", got[t], best[t]);
    }
}

#[test]
fn a_dominated_target_gets_no_reads() {
    // 1 is only ever seen together with 0, and 0 is also in other classes
    let (c, n) = classes(3, &[(&[0], 10), (&[0, 1], 30), (&[0, 2], 5), (&[1, 2, 0], 4), (&[2], 3)]);
    let g = &groups(&c, &n)[0];
    assert_eq!(dominated(g), vec![false, true, false]);
    let got = dense(&fit(&c, &n, &params()), 3);
    assert_eq!(got[1], 0.0);
    assert!((got.iter().sum::<f64>() - 52.0).abs() < 1e-9);
}

#[test]
fn targets_with_the_same_classes_keep_an_even_split() {
    let (c, n) = classes(4, &[(&[0, 1], 50), (&[0, 1, 2], 30), (&[2], 10), (&[2, 3], 8), (&[1, 0, 3], 6), (&[3], 2)]);
    let got = dense(&fit(&c, &n, &params()), 4);
    assert!((got[0] - got[1]).abs() < 1e-9 * got[0]);
}

#[test]
fn independent_groups_do_not_change_each_other() {
    let a: &[(&[u32], u64)] = &[(&[0], 9), (&[0, 1], 30), (&[1, 2], 12), (&[0, 2], 5), (&[2], 1)];
    let (c1, n1) = classes(3, a);
    let mut both = a.to_vec();
    both.extend_from_slice(&[(&[3], 1000), (&[4], 3), (&[3, 4], 500)]);
    let (c2, n2) = classes(5, &both);
    let (alone, together) = (dense(&fit(&c1, &n1, &params()), 3), dense(&fit(&c2, &n2, &params()), 5));
    assert_eq!(alone[..], together[..3]);
}

#[test]
fn classes_without_reads_are_ignored_and_their_targets_left_out() {
    let (c, n) = classes(3, &[(&[0], 4), (&[0, 1], 0), (&[2], 0)]);
    assert_eq!(fit(&c, &n, &params()).counts, vec![(0, 4.0)]);
    let (c, n) = classes(2, &[(&[0, 1], 0)]);
    assert!(fit(&c, &n, &params()).counts.is_empty());
}

#[test]
fn the_dual_bound_is_a_certificate_and_never_looser_than_the_tangent_bound() {
    let (c, n) = classes(4, &[(&[0], 100000), (&[1], 1), (&[0, 1], 50000), (&[1, 2], 300), (&[0, 2], 200), (&[2, 3], 40),
                              (&[1, 3], 10), (&[3], 2)]);
    let g = &groups(&c, &n)[0];
    let flat = Flat::new(g);
    let best = plain_em(&c, &n, 400_000);
    let top = loglik(&c, &n, &best);
    let mut theta = vec![0.25; 4];
    for _ in 0..40 {
        let s = flat.sums(&theta);
        let grad = flat.grad(&theta, &s);
        let plain = grad.iter().copied().fold(f64::MIN, f64::max) - flat.total;
        let dual = flat.dual_gap(&theta, &s, &grad, 1e-4);
        let reads: Vec<f64> = theta.iter().map(|x| x * flat.total).collect();
        assert!(dual <= plain + 1e-9);
        assert!(dual >= top - loglik(&c, &n, &reads) - 1e-7, "bound {dual} below the true gap");
        theta = flat.estep(&theta, &s).iter().map(|x| x / flat.total).collect();
    }
}

#[test]
fn least_squares_solves_regular_systems_and_gives_the_minimum_norm_for_singular_ones() {
    let x = least_squares(vec![vec![4.0, 1.0], vec![1.0, 3.0]], &[1.0, 2.0]).unwrap();
    assert!((x[0] - 1.0 / 11.0).abs() < 1e-12 && (x[1] - 7.0 / 11.0).abs() < 1e-12);
    let x = least_squares(vec![vec![1.0, 1.0], vec![1.0, 1.0]], &[2.0, 2.0]).unwrap();
    assert!((x[0] - 1.0).abs() < 1e-12 && (x[1] - 1.0).abs() < 1e-12);
    assert!(least_squares(vec![vec![f64::NAN]], &[1.0]).is_none());
}

#[test]
fn a_slow_high_depth_fit_is_certified() {
    // two nearly exchangeable targets under a billion shared reads: the case the Newton polish was added for
    let (c, n) = classes(3, &[(&[0, 1], 1_000_000_000), (&[1, 2], 1_000_000_000), (&[0, 2], 1_000_000_000),
                              (&[0], 1000), (&[1], 10), (&[2], 1)]);
    let fit = fit(&c, &n, &params());
    assert!(fit.converged, "not certified after {} iterations", fit.iterations);
    let got = dense(&fit, 3);
    assert!((got.iter().sum::<f64>() - 3_000_001_011.0).abs() < 1e-3);
}
