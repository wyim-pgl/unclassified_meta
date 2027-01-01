//! Posterior realizations of the read assignment: a port of `imputations` in `src/unclassified_meta/em.py`.
//! Same distributions as the Python code (exact Dirichlet-tree draws for laminar groups; for crossing groups
//! a data-augmentation chain started by sampling-importance-resampling from the laminar part), drawn from the
//! native stream (rng.rs), one generator per realization.

use crate::kernel::{groups, Classes, Group, Params, Tree};
use crate::rng::{gamma, multinomial, uniform};
use rand_pcg::Pcg64;

enum Kind {
    Singles,
    Laminar(Tree),
    Crossing(Start),
}

/// What the chain start of a crossing group needs: the tree of its largest-read laminar part and the
/// classes that part leaves out.
struct Start {
    tree: Tree,
    left_out: Vec<usize>,
}

/// The classes of a sample split into groups, with the structure of each group built once.
pub struct Plan {
    groups: Vec<(Group, Kind)>,
}

/// The largest-read sub-family of laminar classes: classes by decreasing reads, each kept when it is disjoint
/// from or nested with every class kept so far. Returns kept[k].
fn laminar_part(g: &Group) -> Vec<bool> {
    let mut order: Vec<usize> = (0..g.multi.len()).collect();
    order.sort_by(|&a, &b| g.n[b].partial_cmp(&g.n[a]).unwrap());
    let mut kept = vec![false; g.multi.len()];
    let mut holder: Vec<Vec<usize>> = vec![Vec::new(); g.targets.len()];
    let mut inside = vec![usize::MAX; g.targets.len()];
    for k in order {
        g.multi[k].iter().for_each(|&t| inside[t] = k);
        let mut others: Vec<usize> = g.multi[k].iter().flat_map(|&t| holder[t].iter().copied()).collect();
        others.sort_unstable();
        others.dedup();
        let fits = others.iter().all(|&o| {
            let common = g.multi[o].iter().filter(|&&t| inside[t] == k).count();
            let (a, b) = (distinct(&g.multi[k]), distinct(&g.multi[o]));
            common == a || common == b              // nested either way (they share a target, so not disjoint)
        });
        if fits {
            kept[k] = true;
            g.multi[k].iter().for_each(|&t| holder[t].push(k));
        }
    }
    kept
}

fn distinct(c: &[usize]) -> usize {
    let mut v = c.to_vec();
    v.sort_unstable();
    v.dedup();
    v.len()
}

impl Plan {
    pub fn new(classes: &Classes, counts: &[u64]) -> Plan {
        let groups = groups(classes, counts).into_iter().map(|g| {
            let kind = if g.multi.is_empty() {
                Kind::Singles
            } else if let Some(tree) = Tree::new(&g.single, &g.multi, &g.n) {
                Kind::Laminar(tree)
            } else {
                let kept = laminar_part(&g);
                let pick = |want: bool| (0..g.multi.len()).filter(|&k| kept[k] == want).collect::<Vec<_>>();
                let multi: Vec<Vec<usize>> = pick(true).iter().map(|&k| g.multi[k].clone()).collect();
                let n: Vec<f64> = pick(true).iter().map(|&k| g.n[k]).collect();
                let tree = Tree::new(&g.single, &multi, &n).expect("the laminar part is laminar");
                Kind::Crossing(Start { tree, left_out: pick(false) })
            };
            (g, kind)
        }).collect();
        Plan { groups }
    }

    /// One realization: whole reads per target, every read kept. Returns (target, reads) for targets with reads.
    pub fn draw(&self, rng: &mut Pcg64, p: &Params) -> Vec<(u32, u64)> {
        let mut out = Vec::new();
        for (g, kind) in &self.groups {
            let reads = match kind {
                Kind::Singles => g.single.iter().map(|&x| x as u64).collect(),
                Kind::Laminar(tree) => tree_draw(tree, rng, p.prior),
                Kind::Crossing(start) => chain(g, start, rng, p),
            };
            out.extend(g.targets.iter().copied().zip(reads).filter(|x| x.1 > 0));
        }
        out.sort_by_key(|x| x.0);
        out
    }
}

/// Shares below node `v` from their Dirichlet(prior * targets + reads) posterior, as gamma variates
/// (unnormalised; the callers normalise or use ratios only).
fn node_gammas(tree: &Tree, v: usize, rng: &mut Pcg64, prior: f64, out: &mut Vec<f64>) {
    out.clear();
    out.extend(tree.children(v).map(|(targets, reads)| gamma(rng, prior * targets + reads)));
}

/// One exact posterior imputation of a laminar group: Dirichlet shares at every node, then the reads that
/// reach the node (its own and those arriving from above) as one multinomial over its children.
fn tree_draw(tree: &Tree, rng: &mut Pcg64, prior: f64) -> Vec<u64> {
    let mut out: Vec<u64> = tree.leaf_reads.iter().map(|&x| x as u64).collect();
    let mut arriving = vec![0u64; tree.own.len()];
    let (mut phi, mut parts) = (Vec::new(), Vec::new());
    for v in 0..tree.own.len() {
        let k = arriving[v] + tree.own[v] as u64;
        node_gammas(tree, v, rng, prior, &mut phi);
        if k == 0 {
            continue;
        }
        multinomial(rng, k, &phi, &mut parts);
        let (nodes, leaves) = parts.split_at(tree.nodes[v].len());
        tree.nodes[v].iter().zip(nodes).for_each(|(&c, &x)| arriving[c] = x);
        tree.leaves[v].iter().zip(leaves).for_each(|(&t, &x)| out[t] += x);
    }
    out
}

/// Target proportions from the Dirichlet-tree posterior of a laminar tree: the product of the node shares
/// on the path from the root.
fn tree_theta(tree: &Tree, rng: &mut Pcg64, prior: f64, theta: &mut [f64]) {
    let mut mass = vec![0.0f64; tree.own.len()];
    mass[0] = 1.0;
    let mut g = Vec::new();
    for v in 0..tree.own.len() {
        node_gammas(tree, v, rng, prior, &mut g);
        let total: f64 = g.iter().sum();
        let total = if total > 0.0 { total } else { 1.0 };
        let (nodes, leaves) = g.split_at(tree.nodes[v].len());
        tree.nodes[v].iter().zip(nodes).for_each(|(&c, &x)| mass[c] = mass[v] * (x / total));
        tree.leaves[v].iter().zip(leaves).for_each(|(&t, &x)| theta[t] = mass[v] * (x / total));
    }
}

/// The chain start of a crossing group: one of `sir` exact posterior draws of its laminar part, resampled with
/// weights proportional to the likelihood of the classes that part leaves out.
fn sir_start(g: &Group, start: &Start, rng: &mut Pcg64, p: &Params) -> Vec<f64> {
    let t = g.targets.len();
    let mut cands = vec![0.0f64; p.sir * t];
    let mut logw = vec![0.0f64; p.sir];
    for i in 0..p.sir {
        let cand = &mut cands[i * t..(i + 1) * t];
        tree_theta(&start.tree, rng, p.prior, cand);
        let lw: f64 = start.left_out.iter().map(|&k| g.n[k] * g.multi[k].iter().map(|&j| cand[j]).sum::<f64>().ln()).sum();
        logw[i] = if lw.is_finite() { lw } else { f64::NEG_INFINITY };
    }
    let top = logw.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let w: Vec<f64> = logw.iter().map(|&l| if top.is_finite() { (l - top).exp() } else { 1.0 }).collect();
    let pick = categorical(rng, &w);
    let theta: Vec<f64> = cands[pick * t..(pick + 1) * t].iter().map(|x| x + 1e-300).collect();
    let sum: f64 = theta.iter().sum();
    theta.iter().map(|x| x / sum).collect()
}

/// Index drawn with probability proportional to the weights: the first j with u * sum < cumulative weight j
/// (never an index of weight zero).
fn categorical(rng: &mut Pcg64, w: &[f64]) -> usize {
    let u = uniform(rng) * w.iter().sum::<f64>();
    let mut cum = 0.0;
    for (j, &x) in w.iter().enumerate() {
        cum += x;
        if u < cum {
            return j;
        }
    }
    w.iter().rposition(|&x| x > 0.0).unwrap_or(w.len() - 1)
}

/// Reads per target with every ambiguous read drawn to one candidate given the weights theta (ratios within a
/// class matter only; uniform when every candidate weighs zero): read by read for classes of up to `expand`
/// reads, one multinomial by conditional binomials for larger ones.
fn assign(g: &Group, theta: &[f64], rng: &mut Pcg64, expand: u64, w: &mut Vec<f64>, parts: &mut Vec<u64>) -> Vec<f64> {
    let mut out = g.single.clone();
    for (k, c) in g.multi.iter().enumerate() {
        w.clear();
        w.extend(c.iter().map(|&j| theta[j]));
        if w.iter().sum::<f64>() <= 0.0 {
            w.iter_mut().for_each(|x| *x = 1.0);
        }
        let reads = g.n[k] as u64;
        if reads <= expand {
            for _ in 0..reads {
                out[c[categorical(rng, w)]] += 1.0;
            }
        } else {
            multinomial(rng, reads, w, parts);
            c.iter().zip(parts.iter()).for_each(|(&j, &x)| out[j] += x as f64);
        }
    }
    out
}

/// One data-augmentation chain of a crossing group: `sweeps` rounds of assignment given the proportions and
/// proportions given the assignment (gamma(reads + prior), i.e. the group's Dirichlet up to scale); the
/// assignment of the last round is the realization.
fn chain(g: &Group, start: &Start, rng: &mut Pcg64, p: &Params) -> Vec<u64> {
    let mut theta = sir_start(g, start, rng, p);
    let sweeps = p.sweeps.max(1);
    let (mut w, mut parts) = (Vec::new(), Vec::new());
    let mut draw = g.single.clone();
    for s in 0..sweeps {
        draw = assign(g, &theta, rng, p.expand, &mut w, &mut parts);
        if s + 1 < sweeps {
            theta.iter_mut().zip(&draw).for_each(|(th, &x)| *th = gamma(rng, x + p.prior));
        }
    }
    draw.iter().map(|&x| x as u64).collect()
}

#[cfg(test)]
#[path = "draw_tests.rs"]
mod tests;
