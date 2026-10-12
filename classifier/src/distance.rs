use crate::newick::Tree;
use ordered_float::OrderedFloat;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

pub fn patristic_distances(tree: &Tree, start: usize) -> Vec<f64> {
    let n = tree.nodes.len();
    let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];

    // Build adjacency list for undirected graph traversal
    for (i, node) in tree.nodes.iter().enumerate() {
        if let Some(p) = node.parent {
            let w = node.branch;
            adj[i].push((p, w));
            adj[p].push((i, w));
        }
    }

    let mut dist = vec![f64::INFINITY; n];
    dist[start] = 0.0;

    let mut heap: BinaryHeap<Reverse<(OrderedFloat<f64>, usize)>> = BinaryHeap::new();
    heap.push(Reverse((OrderedFloat(0.0), start)));

    // Standard Dijkstra's Algorithm
    while let Some(Reverse((d, u))) = heap.pop() {
        if d.0 > dist[u] {
            continue;
        }
        for &(v, w) in &adj[u] {
            let nd = dist[u] + w;
            if nd < dist[v] {
                dist[v] = nd;
                heap.push(Reverse((OrderedFloat(nd), v)));
            }
        }
    }

    dist
}
