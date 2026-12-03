use std::collections::HashMap;

use crate::newick::Tree;

/// A candidate reference tip at patristic distance `dist` from a tree node.
#[derive(Debug, Clone, Copy)]
pub struct Candidate {
    pub dist: f64,
    pub ref_idx: usize,
    pub lineage_id: usize,
}

/// Top-2 closest reference tips belonging to *distinct* lineages.
///
/// Invariant: if both `first` and `second` are `Some`, then
/// `first.lineage_id != second.lineage_id` and `first` is strictly better than `second`.
#[derive(Debug, Clone, Copy, Default)]
pub struct Best2 {
    pub first: Option<Candidate>,
    pub second: Option<Candidate>,
}

/// Result of the linear-time two-pass rerooting DP over a phylogenetic tree.
pub struct NearestTwoIndex {
    /// Interned reference accession names, indexed by `Candidate::ref_idx`.
    pub ref_names: Vec<String>,
    /// Interned lineage labels, indexed by `Candidate::lineage_id`.
    pub lineage_names: Vec<String>,
    /// For every node index `u` in `tree.nodes`, the closest reference tip and
    /// closest reference tip from a *different* lineage.
    pub best_for_node: Vec<Best2>,
}

impl NearestTwoIndex {
    pub fn ref_name(&self, c: Candidate) -> &str {
        &self.ref_names[c.ref_idx]
    }

    pub fn lineage_name(&self, c: Candidate) -> &str {
        &self.lineage_names[c.lineage_id]
    }
}

#[inline]
fn is_better(a: Candidate, b: Candidate, ref_names: &[String]) -> bool {
    match a.dist.total_cmp(&b.dist) {
        std::cmp::Ordering::Less => true,
        std::cmp::Ordering::Greater => false,
        std::cmp::Ordering::Equal => ref_names[a.ref_idx] < ref_names[b.ref_idx],
    }
}

impl Best2 {
    #[inline]
    fn shift(self, delta: f64) -> Self {
        Self {
            first: self.first.map(|mut c| {
                c.dist += delta;
                c
            }),
            second: self.second.map(|mut c| {
                c.dist += delta;
                c
            }),
        }
    }

    #[inline]
    fn insert(&mut self, cand: Candidate, ref_names: &[String]) {
        match self.first {
            None => {
                self.first = Some(cand);
            }
            Some(f) if cand.lineage_id == f.lineage_id => {
                if is_better(cand, f, ref_names) {
                    self.first = Some(cand);
                }
            }
            Some(f) => {
                if is_better(cand, f, ref_names) {
                    self.second = Some(f);
                    self.first = Some(cand);
                } else {
                    match self.second {
                        None => self.second = Some(cand),
                        Some(s) if is_better(cand, s, ref_names) => {
                            self.second = Some(cand);
                        }
                        _ => {}
                    }
                }
            }
        }
    }

    #[inline]
    fn merge(mut self, other: Self, ref_names: &[String]) -> Self {
        if let Some(c) = other.first {
            self.insert(c, ref_names);
        }
        if let Some(c) = other.second {
            self.insert(c, ref_names);
        }
        self
    }
}

/// Computes, for every node in `tree`, both:
/// 1. The nearest reference tip (`d1`, assigned lineage), and
/// 2. The nearest reference tip belonging to a *different* lineage (`d2`).
///
/// Uses a two-pass rerooting dynamic program (post-order bottom-up + pre-order top-down
/// with prefix/suffix sibling scans to support arbitrary multifurcations/polytomies).
///
/// Time complexity: `O(|V|)` total across the entire tree, independent of query count.
/// Negative branch lengths (occasionally emitted by ML heuristics) are clamped to `0.0`.
pub fn nearest_two_lineages(
    tree: &Tree,
    ref_lineages: &HashMap<String, String>,
) -> NearestTwoIndex {
    let n = tree.nodes.len();
    let mut ref_names: Vec<String> = Vec::new();
    let mut lineage_names: Vec<String> = Vec::new();
    let mut lineage_to_id: HashMap<&str, usize> = HashMap::new();

    // Base state at each node: reference tips carry themselves at distance 0.0.
    let mut base = vec![Best2::default(); n];
    for (tip_name, &node_idx) in &tree.tip_lookup {
        if let Some(lin) = ref_lineages.get(tip_name) {
            let lin_id = match lineage_to_id.get(lin.as_str()) {
                Some(&id) => id,
                None => {
                    let id = lineage_names.len();
                    lineage_names.push(lin.clone());
                    lineage_to_id.insert(lin.as_str(), id);
                    id
                }
            };
            let ref_idx = ref_names.len();
            ref_names.push(tip_name.clone());
            base[node_idx].insert(
                Candidate {
                    dist: 0.0,
                    ref_idx,
                    lineage_id: lin_id,
                },
                &ref_names,
            );
        }
    }

    if n == 0 || ref_names.is_empty() {
        return NearestTwoIndex {
            ref_names,
            lineage_names,
            best_for_node: vec![Best2::default(); n],
        };
    }

    // Iterative topological (pre-order) traversal from `tree.root` to avoid recursion limits.
    let mut order = Vec::with_capacity(n);
    let mut stack = Vec::with_capacity(n);
    stack.push(tree.root);
    while let Some(u) = stack.pop() {
        order.push(u);
        for &c in &tree.nodes[u].children {
            stack.push(c);
        }
    }

    // Pass 1 (Bottom-up / Post-order): best 2 distinct-lineage refs within each subtree.
    let mut down = base.clone();
    for &u in order.iter().rev() {
        let mut acc = base[u];
        for &c in &tree.nodes[u].children {
            let w = tree.nodes[c].branch.max(0.0);
            acc = acc.merge(down[c].shift(w), &ref_names);
        }
        down[u] = acc;
    }

    // Pass 2 (Top-down / Pre-order): best 2 distinct-lineage refs *outside* each subtree.
    let mut up = vec![Best2::default(); n];
    let mut child_contribs: Vec<Best2> = Vec::new();
    let mut prefix: Vec<Best2> = Vec::new();

    for &u in &order {
        let children = &tree.nodes[u].children;
        let k = children.len();
        if k == 0 {
            continue;
        }

        child_contribs.clear();
        child_contribs.reserve(k);
        for &c in children {
            let w = tree.nodes[c].branch.max(0.0);
            child_contribs.push(down[c].shift(w));
        }

        // prefix[i] = merge of child_contribs[0..i]
        prefix.clear();
        prefix.reserve(k);
        let mut pref = Best2::default();
        for &cc in &child_contribs {
            prefix.push(pref);
            pref = pref.merge(cc, &ref_names);
        }

        // Sweep right-to-left to combine suffix[i] with prefix[i], up[u], and base[u].
        let parent_and_self = up[u].merge(base[u], &ref_names);
        let mut suff = Best2::default();
        for i in (0..k).rev() {
            let c = children[i];
            let w = tree.nodes[c].branch.max(0.0);
            let outside_c = parent_and_self
                .merge(prefix[i], &ref_names)
                .merge(suff, &ref_names);
            up[c] = outside_c.shift(w);
            suff = suff.merge(child_contribs[i], &ref_names);
        }
    }

    let mut best_for_node = vec![Best2::default(); n];
    for u in 0..n {
        best_for_node[u] = down[u].merge(up[u], &ref_names);
    }

    NearestTwoIndex {
        ref_names,
        lineage_names,
        best_for_node,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::newick::Tree;

    /// Reference brute-force tree DFS from a single source node (exact O(|V|) per source).
    fn brute_force_nearest_two(
        tree: &Tree,
        start: usize,
        ref_lineages: &HashMap<String, String>,
    ) -> (Option<(String, String, f64)>, Option<(String, String, f64)>) {
        let n = tree.nodes.len();
        let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for (i, node) in tree.nodes.iter().enumerate() {
            if let Some(p) = node.parent {
                let w = node.branch.max(0.0);
                adj[i].push((p, w));
                adj[p].push((i, w));
            }
        }

        let mut dist = vec![f64::INFINITY; n];
        dist[start] = 0.0;
        let mut stack = vec![(start, usize::MAX)];
        while let Some((u, parent)) = stack.pop() {
            for &(v, w) in &adj[u] {
                if v != parent {
                    dist[v] = dist[u] + w;
                    stack.push((v, u));
                }
            }
        }

        let mut refs: Vec<(String, String, f64)> = tree
            .tip_lookup
            .iter()
            .filter_map(|(name, &idx)| {
                ref_lineages
                    .get(name)
                    .map(|lin| (name.clone(), lin.clone(), dist[idx]))
            })
            .collect();

        refs.sort_by(|a, b| a.2.total_cmp(&b.2).then_with(|| a.0.cmp(&b.0)));

        let first = refs.first().cloned();
        let second = first.as_ref().and_then(|f| {
            refs.iter()
                .find(|r| r.1 != f.1)
                .cloned()
        });
        (first, second)
    }

    fn assert_matches_brute_force(newick: &str, ref_lineages: &HashMap<String, String>) {
        let tree = Tree::parse(newick).expect("valid newick");
        let idx = nearest_two_lineages(&tree, ref_lineages);

        for (tip_name, &node_idx) in &tree.tip_lookup {
            if ref_lineages.contains_key(tip_name) {
                continue;
            }
            let (exp1, exp2) = brute_force_nearest_two(&tree, node_idx, ref_lineages);
            let got = idx.best_for_node[node_idx];

            match (exp1, got.first) {
                (None, None) => {}
                (Some((er, el, ed)), Some(g)) => {
                    assert_eq!(idx.ref_name(g), er, "first ref mismatch for {tip_name}");
                    assert_eq!(idx.lineage_name(g), el, "first lineage mismatch for {tip_name}");
                    assert!(
                        (g.dist - ed).abs() < 1e-12,
                        "d1 mismatch for {tip_name}: got {} vs exp {}",
                        g.dist,
                        ed
                    );
                }
                _ => panic!("first presence mismatch for {tip_name}"),
            }

            match (exp2, got.second) {
                (None, None) => {}
                (Some((er, el, ed)), Some(g)) => {
                    assert_eq!(idx.ref_name(g), er, "second ref mismatch for {tip_name}");
                    assert_eq!(idx.lineage_name(g), el, "second lineage mismatch for {tip_name}");
                    assert!(
                        (g.dist - ed).abs() < 1e-12,
                        "d2 mismatch for {tip_name}: got {} vs exp {}",
                        g.dist,
                        ed
                    );
                }
                _ => panic!("second presence mismatch for {tip_name}"),
            }
        }
    }

    #[test]
    fn binary_and_polytomy_tree_matches_dfs() {
        let nwk = "(((R1:0.01,R2:0.02,Q1:0.005):0.03,(R3:0.04,Q2:0.01):0.02):0.05,(R4:0.06,Q3:0.02,R5:0.01):0.04);";
        let refs = HashMap::from([
            ("R1".into(), "L1A".into()),
            ("R2".into(), "L1A".into()),
            ("R3".into(), "L1B".into()),
            ("R4".into(), "L8A".into()),
            ("R5".into(), "L8C".into()),
        ]);
        assert_matches_brute_force(nwk, &refs);
    }

    #[test]
    fn negative_and_zero_branches_and_ties() {
        let nwk = "((R_B:0.0,R_A:0.0,Q_ZERO:-0.001):0.05,(R_C:0.02,R_D:0.02,Q_TIE:0.01):0.05);";
        let refs = HashMap::from([
            ("R_A".into(), "L1".into()),
            ("R_B".into(), "L1".into()),
            ("R_C".into(), "L2".into()),
            ("R_D".into(), "L3".into()),
        ]);
        assert_matches_brute_force(nwk, &refs);
    }

    #[test]
    fn single_lineage_tree_sets_second_none() {
        let nwk = "((R1:0.02,Q1:0.01):0.03,R2:0.05);";
        let refs = HashMap::from([("R1".into(), "L1".into()), ("R2".into(), "L1".into())]);
        let tree = Tree::parse(nwk).unwrap();
        let idx = nearest_two_lineages(&tree, &refs);
        let q = tree.tip_lookup["Q1"];
        let got = idx.best_for_node[q];
        assert!(got.first.is_some());
        assert!(got.second.is_none());
        assert!((got.first.unwrap().dist - 0.03).abs() < 1e-12);
    }

    #[test]
    fn synthetic_large_multifurcating_tree() {
        // Deterministic pseudo-random tree with 150 tips (120 refs across 12 lineages + 30 queries).
        let mut seed: u64 = 0x5EED_CAFE_BABE_1234;
        let mut next_u64 = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seed
        };

        let mut refs = HashMap::new();
        let mut subtrees: Vec<String> = Vec::new();
        for i in 0..120 {
            let name = format!("REF_{i:03}");
            let lin = format!("L{}", (next_u64() % 12) + 1);
            let b = ((next_u64() % 1000) as f64) / 10000.0;
            refs.insert(name.clone(), lin);
            subtrees.push(format!("{name}:{b:.5}"));
        }
        for i in 0..30 {
            let name = format!("QRY_{i:03}");
            let b = ((next_u64() % 1000) as f64) / 10000.0;
            subtrees.push(format!("{name}:{b:.5}"));
        }

        while subtrees.len() > 1 {
            let arity = ((next_u64() % 3) as usize + 2).min(subtrees.len());
            let mut group = Vec::with_capacity(arity);
            for _ in 0..arity {
                let pos = (next_u64() as usize) % subtrees.len();
                group.push(subtrees.swap_remove(pos));
            }
            let b = ((next_u64() % 800) as f64) / 10000.0;
            subtrees.push(format!("({}):{b:.5}", group.join(",")));
        }

        let newick = format!("{};", subtrees[0]);
        assert_matches_brute_force(&newick, &refs);
    }
}
