//! The random stream of the native engine.
//!
//! Generator: `rand_pcg::Pcg64` (PCG XSL RR 128/64, the generator family of numpy's PCG64) from
//! rand_pcg 0.3.1. Every unit of work (one bootstrap replicate of one universe, one realization of one
//! block) has its own generator, seeded from the caller's key words and the unit's (domain, part, index),
//! so a result does not depend on the number of threads or on the order in which units run. This is NOT
//! numpy's stream: numpy seeds through SeedSequence and uses other sampling algorithms.

use rand::Rng;
use rand_distr::{Binomial, Distribution, Gamma};
use rand_pcg::Pcg64;

pub const BOOTSTRAP: u64 = 1;
pub const REALIZATION: u64 = 2;

fn mix(mut z: u64) -> u64 {                       // the SplitMix64 finalizer
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

const GOLDEN: u64 = 0x9E37_79B9_7F4A_7C15;

/// 256 seed bits from the words: h = GOLDEN; h = mix(h ^ mix(word + GOLDEN)) for every word in order;
/// output i (1..=4) = mix(h + i * GOLDEN). Outputs 1, 2 are the PCG state, 3, 4 its stream.
pub fn seed_words(words: &[u64]) -> [u64; 4] {
    let mut h = GOLDEN;
    for &w in words {
        h = mix(h ^ mix(w.wrapping_add(GOLDEN)));
    }
    [1u64, 2, 3, 4].map(|i| mix(h.wrapping_add(i.wrapping_mul(GOLDEN))))
}

/// The generator of one unit of work: words = key..., key length, domain, part, index.
pub fn stream(key: &[u64], domain: u64, part: u64, index: u64) -> Pcg64 {
    let mut words = key.to_vec();
    words.extend([key.len() as u64, domain, part, index]);
    let o = seed_words(&words);
    Pcg64::new(((o[0] as u128) << 64) | o[1] as u128, ((o[2] as u128) << 64) | o[3] as u128)
}

/// Uniform on [0, 1) with 53 random bits (rand's Standard distribution for f64).
pub fn uniform(rng: &mut Pcg64) -> f64 {
    rng.gen::<f64>()
}

/// Gamma(shape, 1): Marsaglia & Tsang (2000) as implemented by rand_distr::Gamma.
pub fn gamma(rng: &mut Pcg64, shape: f64) -> f64 {
    Gamma::new(shape, 1.0).map_or(0.0, |g| g.sample(rng))
}

/// Binomial(n, p): rand_distr::Binomial (inversion for small n * p, BTPE otherwise). rand_distr 0.4.3 panics or
/// never returns for n > i32::MAX when n * p < 10 (rust-random/rand #1378), so n is drawn in chunks of at most
/// i32::MAX trials; a sum of independent Binomial(n_i, p) is Binomial(sum n_i, p).
pub fn binomial(rng: &mut Pcg64, n: u64, p: f64) -> u64 {
    const CHUNK: u64 = i32::MAX as u64;
    if n == 0 || p <= 0.0 {
        return 0;
    }
    if p >= 1.0 {
        return n;
    }
    let (mut left, mut x) = (n, 0);
    while left > 0 {
        let k = left.min(CHUNK);
        x += Binomial::new(k, p).unwrap_or_else(|e| panic!("Binomial({k}, {p}): {e}")).sample(rng);
        left -= k;
    }
    x
}

/// Multinomial(n, weights / sum) by conditional binomials in the order of the weights; the last
/// positive weight takes what is left. The weights need not be normalised.
pub fn multinomial(rng: &mut Pcg64, n: u64, weights: &[f64], out: &mut Vec<u64>) {
    out.clear();
    let mut left: f64 = weights.iter().sum();
    let mut rest = n;
    let last = weights.iter().rposition(|&w| w > 0.0).unwrap_or(0);
    for (j, &w) in weights.iter().enumerate() {
        let x = if j == last { rest } else if j > last || rest == 0 { 0 } else {
            binomial(rng, rest, if left > 0.0 { (w / left).clamp(0.0, 1.0) } else { 0.0 })
        };
        out.push(x);
        rest -= x;
        left -= w;
    }
}

/// One read bootstrap: `total` = sum(counts) reads drawn with replacement, i.e. a multinomial over the
/// items in proportion to their reads, by conditional binomials with exact integer remainders.
pub fn resample(rng: &mut Pcg64, counts: &[u64]) -> Vec<u64> {
    let mut left: u64 = counts.iter().sum();
    let mut rest = left;
    counts.iter().map(|&c| {
        let x = if c == left { rest } else if c == 0 || rest == 0 { 0 } else { binomial(rng, rest, c as f64 / left as f64) };
        rest -= x;
        left -= c;
        x
    }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn streams_are_reproducible_and_distinct_per_unit() {
        let a: Vec<f64> = (0..4).map(|_| uniform(&mut stream(&[7, 1], BOOTSTRAP, 0, 3))).collect();
        assert!(a.iter().all(|&x| x == a[0] && (0.0..1.0).contains(&x)));
        let mut seen = std::collections::HashSet::new();
        for key in [vec![7u64, 1], vec![7, 2], vec![7], vec![1, 7]] {
            for domain in [BOOTSTRAP, REALIZATION] {
                for part in 0..2 {
                    for index in 0..50 {
                        assert!(seen.insert(seed_words(&[key.clone(), vec![key.len() as u64, domain, part, index]].concat())));
                    }
                }
            }
        }
    }

    #[test]
    fn seed_words_are_the_documented_splitmix_chain() {
        // h = mix(GOLDEN ^ mix(0 + GOLDEN)); the SplitMix64 output for state 0 is mix(GOLDEN) = 0xE220A8397B1DCDAF
        assert_eq!(mix(GOLDEN), 0xE220_A839_7B1D_CDAF);
        let h = mix(GOLDEN ^ mix(GOLDEN));
        assert_eq!(seed_words(&[0])[0], mix(h.wrapping_add(GOLDEN)));
    }

    #[test]
    fn resample_keeps_the_total_and_never_fills_an_empty_item() {
        let counts = [5u64, 0, 1000, 3, 0, 70];
        let mut mean = [0.0f64; 6];
        for i in 0..2000 {
            let x = resample(&mut stream(&[11], BOOTSTRAP, 0, i), &counts);
            assert_eq!(x.iter().sum::<u64>(), 1078);
            assert!(x[1] == 0 && x[4] == 0);
            (0..6).for_each(|j| mean[j] += x[j] as f64 / 2000.0);
        }
        for j in 0..6 {                              // sd of the mean = sqrt(N p (1 - p) / 2000) < 0.37
            assert!((mean[j] - counts[j] as f64).abs() < 5.0 * 0.37, "{j}: {}", mean[j]);
        }
    }

    #[test]
    fn multinomial_follows_the_weights_and_skips_zero_weights() {
        let (w, mut out, mut mean) = ([0.2, 0.0, 0.5, 0.3, 0.0], Vec::new(), [0.0f64; 5]);
        for i in 0..4000 {
            multinomial(&mut stream(&[3], REALIZATION, 0, i), 100, &w, &mut out);
            assert_eq!(out.iter().sum::<u64>(), 100);
            assert!(out[1] == 0 && out[4] == 0);
            (0..5).for_each(|j| mean[j] += out[j] as f64 / 4000.0);
        }
        for j in 0..5 {                              // sd of the mean <= sqrt(25 / 4000) = 0.079
            assert!((mean[j] - 100.0 * w[j]).abs() < 0.4, "{j}: {}", mean[j]);
        }
    }

    #[test]
    fn binomial_beyond_i32_max_finishes_with_its_mean() {
        // rand_distr 0.4.3 alone panics (n * p = 1) or never returns (n * p = 5) here
        let mut rng = stream(&[9], BOOTSTRAP, 0, 0);
        let n = 3_000_000_000u64;
        for np in [1.0, 5.0] {
            let m = (0..4000).map(|_| binomial(&mut rng, n, np / n as f64) as f64).sum::<f64>() / 4000.0;
            assert!((m - np).abs() < 5.0 * (np / 4000.0).sqrt(), "n * p = {np}: mean {m}");
        }
    }

    #[test]
    fn gamma_and_binomial_have_their_means_and_variances() {
        let mut rng = stream(&[5], REALIZATION, 0, 0);
        for shape in [0.5, 3.5, 250.5] {
            let x: Vec<f64> = (0..40000).map(|_| gamma(&mut rng, shape)).collect();
            let m = x.iter().sum::<f64>() / 40000.0;
            let v = x.iter().map(|a| (a - m) * (a - m)).sum::<f64>() / 39999.0;
            assert!((m - shape).abs() < 5.0 * (shape / 40000.0).sqrt(), "mean {shape}: {m}");
            assert!((v / shape - 1.0).abs() < 0.1, "variance {shape}: {v}");
        }
        for (n, p) in [(7u64, 0.3), (5000, 0.02), (100000, 0.6)] {
            let x: Vec<f64> = (0..40000).map(|_| binomial(&mut rng, n, p) as f64).collect();
            let m = x.iter().sum::<f64>() / 40000.0;
            let v = x.iter().map(|a| (a - m) * (a - m)).sum::<f64>() / 39999.0;
            let var = n as f64 * p * (1.0 - p);
            assert!((m - n as f64 * p).abs() < 5.0 * (var / 40000.0).sqrt(), "mean {n} {p}: {m}");
            assert!((v / var - 1.0).abs() < 0.1, "variance {n} {p}: {v}");
        }
    }
}
