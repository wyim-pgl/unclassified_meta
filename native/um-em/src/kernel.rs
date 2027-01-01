//! Maximum-likelihood expected reads per target from equivalence classes: a port of
//! `expected_counts` in `src/unclassified_meta/em.py` (same model, start, SQUAREM scheme, stop test
//! and tolerances). Only the order of floating-point sums differs from numpy.

/// Tolerances and constants; the Python side sends its own values (em.GAP_TOL, em.DUAL_TOL, ...).
#[derive(Clone, Debug)]
pub struct Params {
    pub gap_tol: f64,
    pub dual_tol: Option<f64>,
    pub max_iter: usize,
    pub prior: f64,
    pub sweeps: usize,
    pub expand: u64,
    pub sir: usize,
}

/// Equivalence classes over targets `0..targets`: class `k` holds `tgt[start[k]..start[k + 1]]`.
#[derive(Clone, Debug, Default)]
pub struct Classes {
    pub targets: usize,
    pub start: Vec<usize>,
    pub tgt: Vec<u32>,
}

impl Classes {
    pub fn len(&self) -> usize {
        self.start.len().saturating_sub(1)
    }
    pub fn class(&self, k: usize) -> &[u32] {
        &self.tgt[self.start[k]..self.start[k + 1]]
    }
}

/// One independent group of targets (joined through shared reads), with local target numbers.
#[derive(Clone, Debug)]
pub struct Group {
    pub targets: Vec<u32>,
    pub single: Vec<f64>,
    pub multi: Vec<Vec<usize>>,
    pub n: Vec<f64>,
}

/// Split the classes with reads into independent groups, in order of first appearance.
pub fn groups(classes: &Classes, counts: &[u64]) -> Vec<Group> {
    let mut parent: Vec<u32> = (0..classes.targets as u32).collect();
    fn find(parent: &mut [u32], mut x: u32) -> u32 {
        while parent[x as usize] != x {
            parent[x as usize] = parent[parent[x as usize] as usize];
            x = parent[x as usize];
        }
        x
    }
    let live: Vec<usize> = (0..classes.len()).filter(|&k| counts[k] > 0 && !classes.class(k).is_empty()).collect();
    for &k in &live {
        let c = classes.class(k);
        for &t in &c[1..] {
            let (a, b) = (find(&mut parent, c[0]), find(&mut parent, t));
            if a != b {
                parent[b as usize] = a;
            }
        }
    }
    let mut slot = vec![usize::MAX; classes.targets];
    let mut members: Vec<Vec<usize>> = Vec::new();
    for &k in &live {
        let root = find(&mut parent, classes.class(k)[0]) as usize;
        if slot[root] == usize::MAX {
            slot[root] = members.len();
            members.push(Vec::new());
        }
        members[slot[root]].push(k);
    }
    let mut local = vec![usize::MAX; classes.targets];
    members.iter().map(|ks| {
        let mut targets: Vec<u32> = ks.iter().flat_map(|&k| classes.class(k).iter().copied()).collect();
        targets.sort_unstable();
        targets.dedup();
        for (i, &t) in targets.iter().enumerate() {
            local[t as usize] = i;
        }
        let mut g = Group { single: vec![0.0; targets.len()], targets, multi: Vec::new(), n: Vec::new() };
        for &k in ks {
            let c = classes.class(k);
            if c.len() == 1 {
                g.single[local[c[0] as usize]] += counts[k] as f64;
            } else {
                g.multi.push(c.iter().map(|&t| local[t as usize]).collect());
                g.n.push(counts[k] as f64);
            }
        }
        g
    }).collect()
}

/// A laminar group (any two classes disjoint or nested) as a tree. Node 0 is the root, node `i + 1`
/// the i-th class by decreasing size; a target is a leaf below its smallest class.
#[derive(Clone, Debug)]
pub struct Tree {
    pub own: Vec<f64>,
    pub nodes: Vec<Vec<usize>>,
    pub leaves: Vec<Vec<usize>>,
    pub ntargets: Vec<f64>,
    pub nreads: Vec<f64>,
    pub leaf_reads: Vec<f64>,
}

impl Tree {
    /// None when two classes cross.
    pub fn new(single: &[f64], multi: &[Vec<usize>], n: &[f64]) -> Option<Tree> {
        let mut order: Vec<usize> = (0..multi.len()).collect();
        order.sort_by(|&a, &b| multi[b].len().cmp(&multi[a].len()));
        let mut place = vec![0usize; single.len()];
        let count = multi.len() + 1;
        let mut tree = Tree { own: vec![0.0; count], nodes: vec![Vec::new(); count], leaves: vec![Vec::new(); count],
                              ntargets: vec![0.0; count], nreads: vec![0.0; count], leaf_reads: single.to_vec() };
        let mut parent = vec![0usize; count];
        for (i, &k) in order.iter().enumerate() {
            let above = place[multi[k][0]];
            if multi[k].iter().any(|&t| place[t] != above) {
                return None;
            }
            parent[i + 1] = above;
            tree.nodes[above].push(i + 1);
            tree.own[i + 1] = n[k];
            for &t in &multi[k] {
                place[t] = i + 1;
            }
        }
        for (t, &v) in place.iter().enumerate() {
            tree.leaves[v].push(t);
        }
        for v in (0..count).rev() {                  // a class comes after every class that holds it
            let mut nt = tree.leaves[v].len() as f64;
            let mut nr = tree.own[v] + tree.leaves[v].iter().map(|&t| single[t]).sum::<f64>();
            for &c in &tree.nodes[v] {
                nt += tree.ntargets[c];
                nr += tree.nreads[c];
            }
            tree.ntargets[v] = nt;
            tree.nreads[v] = nr;
        }
        Some(tree)
    }

    /// (targets, reads) of every child of node `v`: its classes first, then its leaf targets.
    pub fn children(&self, v: usize) -> impl Iterator<Item = (f64, f64)> + '_ {
        self.nodes[v].iter().map(|&c| (self.ntargets[c], self.nreads[c]))
            .chain(self.leaves[v].iter().map(|&t| (1.0, self.leaf_reads[t])))
    }

    /// Expected reads per target at the maximum-likelihood shares (even per target where no child has a read).
    pub fn flow(&self) -> Vec<f64> {
        let mut out = self.leaf_reads.clone();
        let mut arriving = vec![0.0; self.own.len()];
        for v in 0..self.own.len() {
            let k = arriving[v] + self.own[v];
            let reads: f64 = self.children(v).map(|c| c.1).sum();
            let size: f64 = self.children(v).map(|c| c.0).sum();
            let share = |c: (f64, f64)| if k > 0.0 { k * if reads > 0.0 { c.1 / reads } else { c.0 / size } } else { 0.0 };
            for &c in &self.nodes[v] {
                arriving[c] = share((self.ntargets[c], self.nreads[c]));
            }
            for &t in &self.leaves[v] {
                out[t] += share((1.0, self.leaf_reads[t]));
            }
        }
        out
    }
}

/// Targets whose maximum-likelihood share is exactly zero: every class holding B also holds some A that
/// is in more classes than B.
pub fn dominated(g: &Group) -> Vec<bool> {
    let t = g.targets.len();
    let mut member: Vec<Vec<usize>> = vec![Vec::new(); t];
    for (k, c) in g.multi.iter().enumerate() {
        for &i in c {
            member[i].push(k);
        }
    }
    let size = |i: usize| member[i].len() + usize::from(g.single[i] > 0.0);
    let mut seen = vec![0usize; t];
    let mut touched: Vec<usize> = Vec::new();       // the targets sharing a class with b: only these can dominate
    (0..t).map(|b| {
        if g.single[b] > 0.0 || member[b].is_empty() {
            return false;                           // its own class holds nothing else
        }
        for &k in &member[b] {
            for &a in &g.multi[k] {
                if seen[a] == 0 {
                    touched.push(a);
                }
                seen[a] += 1;
            }
        }
        let hit = touched.iter().any(|&a| a != b && seen[a] == member[b].len() && size(a) > size(b));
        for a in touched.drain(..) {
            seen[a] = 0;
        }
        hit
    }).collect()
}

/// A crossing group as flat index arrays for the E-step.
pub struct Flat<'a> {
    pub t: usize,
    pub k: usize,
    pub single: &'a [f64],
    pub n: &'a [f64],
    pub start: Vec<usize>,
    pub tgt: Vec<usize>,
    pub total: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn max(a: &[f64]) -> f64 {
    a.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

impl<'a> Flat<'a> {
    pub fn new(g: &'a Group) -> Flat<'a> {
        let mut start = vec![0usize];
        let mut tgt = Vec::new();
        for c in &g.multi {
            tgt.extend_from_slice(c);
            start.push(tgt.len());
        }
        let total = g.single.iter().sum::<f64>() + g.n.iter().sum::<f64>();
        Flat { t: g.targets.len(), k: g.multi.len(), single: &g.single, n: &g.n, start, tgt, total }
    }

    fn class(&self, k: usize) -> &[usize] {
        &self.tgt[self.start[k]..self.start[k + 1]]
    }

    /// Proportion of every ambiguous class (sum of its candidates' theta).
    pub fn sums(&self, theta: &[f64]) -> Vec<f64> {
        (0..self.k).map(|k| self.class(k).iter().map(|&i| theta[i]).sum()).collect()
    }

    /// Expected reads per target given proportions theta (a class whose candidates are all zero is split evenly).
    pub fn estep(&self, theta: &[f64], s: &[f64]) -> Vec<f64> {
        let mut out = self.single.to_vec();
        for k in 0..self.k {
            let c = self.class(k);
            for &i in c {
                let share = if s[k] > 0.0 { theta[i] / s[k] } else { 1.0 / c.len() as f64 };
                out[i] += share * self.n[k];
            }
        }
        out
    }

    pub fn loglik(&self, theta: &[f64], s: &[f64]) -> f64 {
        let own: f64 = (0..self.t).filter(|&i| self.single[i] > 0.0).map(|i| self.single[i] * theta[i].ln()).sum();
        own + (0..self.k).map(|k| self.n[k] * s[k].ln()).sum::<f64>()
    }

    /// Gradient of the log-likelihood in theta.
    pub fn grad(&self, theta: &[f64], s: &[f64]) -> Vec<f64> {
        let mut g: Vec<f64> = (0..self.t).map(|i| {
            if self.single[i] <= 0.0 { 0.0 } else if theta[i] > 0.0 { self.single[i] / theta[i] } else { f64::INFINITY }
        }).collect();
        for k in 0..self.k {
            let w = if s[k] > 0.0 { self.n[k] / s[k] } else { f64::INFINITY };
            for &i in self.class(k) {
                g[i] += w;
            }
        }
        g
    }

    /// Certified bound on l* - l(theta): the smaller of the tangent-plane bound max g - N and the
    /// Lagrangian-dual bound with the weights of the targets above three trial levels shrunk (em._dual_gap).
    pub fn dual_gap(&self, theta: &[f64], s: &[f64], g: &[f64], gap_tol: f64) -> f64 {
        let plain = max(g) - self.total;
        if plain <= gap_tol || !plain.is_finite() {
            return plain;
        }
        let mut best = plain;
        let own: Vec<f64> = (0..self.t).map(|i| {
            if self.single[i] > 0.0 { self.single[i] / if theta[i] > 0.0 { theta[i] } else { 1.0 } } else { 0.0 }
        }).collect();
        let w: Vec<f64> = (0..self.k).map(|k| self.n[k] / s[k]).collect();
        for frac in [0.1, 0.3, 0.6] {
            let lam = self.total + frac * gap_tol;
            let eps: Vec<f64> = g.iter().map(|&x| if x > lam { (x - lam) / x } else { 0.0 }).collect();
            if eps.iter().all(|&e| e == 0.0) || max(&eps) >= 1.0 {
                continue;
            }
            let log_keep: Vec<f64> = eps.iter().map(|&e| (-e).ln_1p()).collect();
            let cls_keep: Vec<f64> = (0..self.k).map(|k| self.class(k).iter().map(|&i| log_keep[i]).sum()).collect();
            let cost = -dot(self.n, &cls_keep) - dot(self.single, &log_keep);
            let mut g2: Vec<f64> = (0..self.t).map(|i| own[i] * log_keep[i].exp()).collect();
            for k in 0..self.k {
                let x = w[k] * cls_keep[k].exp();
                for &i in self.class(k) {
                    g2[i] += x;
                }
            }
            let bound = cost + max(&g2) - self.total;
            if bound < best {
                best = bound;
            }
        }
        best
    }

    fn done(&self, theta: &[f64], s: &[f64], gap_tol: f64, dual_tol: Option<f64>) -> bool {
        let tol = dual_tol.map_or(gap_tol, |d| gap_tol.min(d));
        let g = self.grad(theta, s);
        if max(&g) - self.total <= tol {
            return true;
        }
        dual_tol.is_some() && self.dual_gap(theta, s, &g, tol) <= tol
    }

    /// A safeguarded simplex Newton step for small, slow crossing groups (em._newton_polish).
    pub fn newton_polish(&self, theta: &[f64], sums: &[f64]) -> Option<Vec<f64>> {
        let mut anchor = 0;
        for i in 1..self.t {
            if theta[i] > theta[anchor] {
                anchor = i;
            }
        }
        let other: Vec<usize> = (0..self.t).filter(|&i| theta[i] > 0.0 && i != anchor).collect();
        if other.is_empty() || sums.iter().any(|&s| s <= 0.0) {
            return None;
        }
        let mut member = vec![vec![0.0f64; self.t]; self.k];
        for k in 0..self.k {
            for &i in self.class(k) {
                member[k][i] = 1.0;
            }
        }
        let m = other.len();
        let design: Vec<Vec<f64>> = (0..self.k).map(|k| {
            other.iter().map(|&j| (member[k][j] - member[k][anchor]) * theta[j] / sums[k]).collect()
        }).collect();
        let ratio: Vec<f64> = other.iter().map(|&j| theta[j] / theta[anchor]).collect();
        let gradient: Vec<f64> = (0..m).map(|a| {
            (0..self.k).map(|k| design[k][a] * self.n[k]).sum::<f64>() + self.single[other[a]]
                - self.single[anchor] * ratio[a]
        }).collect();
        let mut curvature = vec![vec![0.0f64; m]; m];
        for a in 0..m {
            for b in a..m {
                let x = (0..self.k).map(|k| design[k][a] * self.n[k] * design[k][b]).sum::<f64>()
                    + self.single[anchor] * ratio[a] * ratio[b];
                curvature[a][b] = x;
                curvature[b][a] = x;
            }
            curvature[a][a] += self.single[other[a]];
        }
        let step = least_squares(curvature, &gradient)?;
        let mut delta = vec![0.0f64; self.t];
        for a in 0..m {
            delta[other[a]] = theta[other[a]] * step[a];
        }
        delta[anchor] = -other.iter().map(|&j| delta[j]).sum::<f64>();
        // Targets in exactly the same classes have an unidentified split: keep their EM shares.
        let free: Vec<usize> = (0..self.t).filter(|&i| theta[i] > 0.0 && self.single[i] <= 0.0).collect();
        let mut grouped = vec![false; self.t];
        for (x, &i) in free.iter().enumerate() {
            if grouped[i] {
                continue;
            }
            let same: Vec<usize> = free[x..].iter().copied()
                .filter(|&j| (0..self.k).all(|k| member[k][i] == member[k][j])).collect();
            if same.len() > 1 {
                let moved: f64 = same.iter().map(|&j| delta[j]).sum();
                let mass: f64 = same.iter().map(|&j| theta[j]).sum();
                for &j in &same {
                    delta[j] = moved * (theta[j] / mass);
                    grouped[j] = true;
                }
            }
        }
        let limit = (0..self.t).filter(|&i| delta[i] < 0.0).map(|i| theta[i] / -delta[i]).fold(f64::INFINITY, f64::min);
        if limit == f64::INFINITY {
            return None;
        }
        let mut scale = (0.99 * limit).min(1.0);
        let class_change: Vec<f64> = self.sums(&delta).iter().zip(sums).map(|(d, s)| d / s).collect();
        for _ in 0..20 {
            let gain = (0..self.k).map(|k| self.n[k] * (scale * class_change[k]).ln_1p()).sum::<f64>()
                + (0..self.t).filter(|&i| self.single[i] > 0.0)
                    .map(|i| self.single[i] * (scale * delta[i] / theta[i]).ln_1p()).sum::<f64>();
            if gain > 0.0 {
                let cand: Vec<f64> = (0..self.t).map(|i| theta[i] + scale * delta[i]).collect();
                let sum: f64 = cand.iter().sum();
                return Some(cand.iter().map(|x| x / sum).collect());
            }
            scale *= 0.5;
        }
        None
    }

    /// SQUAREM (scheme S3) with backtracking towards the plain EM step; stops when the log-likelihood is
    /// certified to be within the tolerance of its maximum. Returns (theta, iterations, converged).
    pub fn squarem(&self, start: Vec<f64>, p: &Params) -> (Vec<f64>, usize, bool) {
        let total = self.total;
        let support: Vec<bool> = start.iter().map(|&x| x > 0.0).collect();
        let mut theta = start;
        let mut s = self.sums(&theta);
        if self.done(&theta, &s, p.gap_tol, p.dual_tol) {
            return (theta, 0, true);
        }
        let step = |th: &[f64], s: &[f64]| -> Vec<f64> { self.estep(th, s).iter().map(|x| x / total).collect() };
        let mut it = 0;
        while it < p.max_iter {
            it += 1;
            if p.dual_tol.is_some() && it % 128 == 0 && self.t <= 32 && self.t * self.k <= 32768 {
                if let Some(candidate) = self.newton_polish(&theta, &s) {
                    s = self.sums(&candidate);
                    theta = candidate;
                    if self.done(&theta, &s, p.gap_tol, p.dual_tol) {
                        return (theta, it, true);
                    }
                }
            }
            let t1 = step(&theta, &s);
            let t2 = step(&t1, &self.sums(&t1));
            let r: Vec<f64> = (0..self.t).map(|i| t1[i] - theta[i]).collect();
            let v: Vec<f64> = (0..self.t).map(|i| t2[i] - 2.0 * t1[i] + theta[i]).collect();
            let nv = dot(&v, &v).sqrt();
            let mut alpha = if nv > 0.0 { (-dot(&r, &r).sqrt() / nv).min(-1.0) } else { -1.0 };
            let s2 = self.sums(&t2);
            let ll2 = self.loglik(&t2, &s2);
            let (mut new, mut s_new) = (t2, s2);
            while alpha < -1.0 {
                // kept inside the simplex: a coordinate may shrink a thousandfold per step but never reach zero
                let mut prop: Vec<f64> = (0..self.t).map(|i| {
                    if support[i] {
                        (theta[i] - 2.0 * alpha * r[i] + alpha * alpha * v[i]).max((theta[i] * 1e-3).max(1e-300))
                    } else {
                        0.0
                    }
                }).collect();
                let sum: f64 = prop.iter().sum();
                prop.iter_mut().for_each(|x| *x /= sum);
                let prop = step(&prop, &self.sums(&prop));
                let s_prop = self.sums(&prop);
                if self.loglik(&prop, &s_prop) >= ll2 - 1e-9 {
                    new = prop;
                    s_new = s_prop;
                    break;
                }
                alpha = (alpha - 1.0) / 2.0;
            }
            theta = new;
            s = s_new;
            if self.done(&theta, &s, p.gap_tol, p.dual_tol) {
                return (theta, it, true);
            }
        }
        (theta, it, false)
    }
}

/// Minimum-norm least-squares solution of a symmetric system (what numpy.linalg.lstsq returns for it):
/// cyclic Jacobi eigenvalues, with those below eps * n * the largest treated as zero.
pub fn least_squares(mut a: Vec<Vec<f64>>, b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    if a.iter().flatten().chain(b).any(|x| !x.is_finite()) {
        return None;
    }
    let mut v = vec![vec![0.0f64; n]; n];
    (0..n).for_each(|i| v[i][i] = 1.0);
    for _ in 0..100 {
        let off: f64 = (0..n).flat_map(|i| (i + 1..n).map(move |j| (i, j))).map(|(i, j)| a[i][j] * a[i][j]).sum();
        let diag: f64 = (0..n).map(|i| a[i][i] * a[i][i]).sum();
        if off <= 1e-30 * diag || off == 0.0 {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p][q] == 0.0 {
                    continue;
                }
                let tau = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = tau.signum() / (tau.abs() + (1.0 + tau * tau).sqrt());
                let t = if tau == 0.0 { 1.0 } else { t };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (x, y) = (a[k][p], a[k][q]);
                    a[k][p] = c * x - s * y;
                    a[k][q] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (a[p][k], a[q][k]);
                    a[p][k] = c * x - s * y;
                    a[q][k] = s * x + c * y;
                }
                for row in v.iter_mut() {
                    let (x, y) = (row[p], row[q]);
                    row[p] = c * x - s * y;
                    row[q] = s * x + c * y;
                }
            }
        }
    }
    let largest = (0..n).map(|i| a[i][i].abs()).fold(0.0, f64::max);
    let cut = f64::EPSILON * n as f64 * largest;
    let mut x = vec![0.0f64; n];
    for i in 0..n {
        if a[i][i].abs() > cut {
            let coef = (0..n).map(|k| v[k][i] * b[k]).sum::<f64>() / a[i][i];
            (0..n).for_each(|k| x[k] += coef * v[k][i]);
        }
    }
    Some(x)
}

/// Expected reads of one group: singles as counted, laminar classes in closed form, crossing ones by SQUAREM
/// from the even split among the non-dominated candidates. Returns (reads per local target, iterations, converged).
pub fn fit_group(g: &Group, p: &Params) -> (Vec<f64>, usize, bool) {
    if g.multi.is_empty() {
        return (g.single.clone(), 0, true);
    }
    if let Some(tree) = Tree::new(&g.single, &g.multi, &g.n) {
        return (tree.flow(), 0, true);
    }
    let flat = Flat::new(g);
    let zero = dominated(g);
    let mut counts = g.single.clone();
    for (k, c) in g.multi.iter().enumerate() {
        let size = c.iter().filter(|&&i| !zero[i]).count();
        let share = g.n[k] / if size > 0 { size as f64 } else { 1.0 };
        for &i in c.iter().filter(|&&i| !zero[i]) {
            counts[i] += share;
        }
    }
    let start: Vec<f64> = counts.iter().map(|x| x / flat.total).collect();
    let (theta, it, converged) = flat.squarem(start, p);
    (theta.iter().map(|x| x * flat.total).collect(), it, converged)   // the certified proportions themselves
}

/// The fit of a whole sample.
pub struct Fit {
    /// (target, expected reads) for every target of a class with reads.
    pub counts: Vec<(u32, f64)>,
    pub iterations: usize,
    pub converged: bool,
}

pub fn fit(classes: &Classes, counts: &[u64], p: &Params) -> Fit {
    fit_with(classes, counts, p, 1)
}

/// `fit` with the independent groups spread over `workers` threads; the result is the same for any number.
pub fn fit_with(classes: &Classes, counts: &[u64], p: &Params, workers: usize) -> Fit {
    let mut out = Fit { counts: Vec::new(), iterations: 0, converged: true };
    let all = groups(classes, counts);
    let fitted = crate::pool::run(workers, all.len(), |i| fit_group(&all[i], p));
    for (g, (reads, it, ok)) in all.iter().zip(fitted) {
        out.counts.extend(g.targets.iter().copied().zip(reads));
        out.iterations = out.iterations.max(it);
        out.converged &= ok;
    }
    out.counts.sort_by_key(|x| x.0);
    out
}

/// Log-likelihood of expected reads (as proportions of their total) for the classes.
#[cfg(test)]
pub fn loglik(classes: &Classes, n: &[u64], reads: &[f64]) -> f64 {
    let total: f64 = reads.iter().sum();
    (0..classes.len()).filter(|&k| n[k] > 0 && !classes.class(k).is_empty()).map(|k| {
        let share: f64 = classes.class(k).iter().map(|&t| reads[t as usize] / total).sum();
        n[k] as f64 * share.ln()
    }).sum()
}

#[cfg(test)]
#[path = "kernel_tests.rs"]
pub(crate) mod tests;
