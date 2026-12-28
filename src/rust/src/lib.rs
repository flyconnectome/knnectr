//! R interface to knnect. The R functions check and convert what users pass, so the
//! functions here expect valid input.
//!
//! knnect compares the rows of a compressed sparse row table. The columns of a dgCMatrix
//! are stored in just the same way, so its slots can be used without transposing.

use extendr_api::prelude::*;
use knnect::knn::{Metric, Rows};
use knnect::linkage::{self, Merge};
use knnect::umap::{default_epochs, Params, Umap};

/// A missing neighbour in knnect
const NONE: u32 = u32::MAX;

fn as_u32(x: &[i32]) -> &[u32] {
    // SAFETY: i32 and u32 have the same layout. The slots p and i are never negative.
    unsafe { std::slice::from_raw_parts(x.as_ptr().cast(), x.len()) }
}

fn as_f32(x: &[f64]) -> Vec<f32> {
    x.iter().map(|&v| v as f32).collect()
}

/// Neighbours from an n x k R matrix (1-based, by column) to rows of 0-based numbers.
fn from_r(idx: &[i32], n: usize) -> Vec<u32> {
    let k = idx.len() / n;
    let at = |i: usize| if idx[i].is_na() { NONE } else { idx[i] as u32 - 1 };
    (0..n).flat_map(|r| (0..k).map(move |c| at(r + c * n))).collect()
}

fn distances_from_r(dist: &[f64], n: usize) -> Vec<f32> {
    let k = dist.len() / n;
    let at = |i: usize| if dist[i].is_nan() { f32::INFINITY } else { dist[i] as f32 };
    (0..n).flat_map(|r| (0..k).map(move |c| at(r + c * n))).collect()
}

/// Merges numbered as by hclust: rows are negative and earlier merges positive.
fn as_hclust(merges: Vec<Merge>) -> List {
    let n = merges.len() as i64 + 1;
    let number = |v: u32| if (v as i64) < n { -(v as i32) - 1 } else { (v as i64 - n) as i32 + 1 };
    // Single rows come first, then earlier merges
    let key = |v: i32| if v < 0 { (0, -v) } else { (1, v) };
    let (mut first, mut second, mut height) = (vec![], vec![], vec![]);
    for (a, b, h, _) in merges {
        let (a, b) = (number(a), number(b));
        let (a, b) = if key(a) <= key(b) { (a, b) } else { (b, a) };
        first.push(a);
        second.push(b);
        height.push(h);
    }
    first.append(&mut second);
    let order = leaf_order(&first, height.len());
    list!(merge = first, height = height, order = order)
}

/// The rows from left to right, as they come in the tree.
fn leaf_order(merge: &[i32], m: usize) -> Vec<i32> {
    let mut order = Vec::with_capacity(m + 1);
    let mut todo = vec![m as i32];
    while let Some(v) = todo.pop() {
        if v < 0 {
            order.push(-v);
        } else {
            let i = v as usize - 1;
            todo.push(merge[i + m]);
            todo.push(merge[i]);
        }
    }
    order
}

/// @noRd
#[extendr]
fn rs_neighbors(
    p: &[i32], i: &[i32], x: &[f64], n_features: i32, k: i32, metric: i32, groups: &[i32], n_groups: i32, threads: i32,
) -> extendr_api::Result<List> {
    let values = as_f32(x);
    let rows = Rows { indptr: as_u32(p), indices: as_u32(i), values: &values };
    let (n, cols, k, n_groups) = (rows.len(), n_features as usize, k as usize, n_groups as usize);
    let (metric, groups) = (Metric::from_number(metric as u32), as_u32(groups));
    // A pool of its own for each call. The threads of a shared one would not exist in
    // processes forked by parallel::mclapply, which would then wait for them forever.
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads as usize).build();
    let pool = pool.map_err(|e| Error::Other(e.to_string()))?;
    let (idx, dist) =
        pool.install(|| knnect::neighbors::neighbors(rows, cols, cols, k, metric, groups, n_groups));
    // From rows to an R matrix by column. The first column is each row itself.
    let width = k * n_groups;
    let mut r_idx: Vec<i32> = (1..=n as i32).collect();
    let mut r_dist = vec![0f64; n];
    r_idx.reserve_exact(n * width);
    r_dist.reserve_exact(n * width);
    for c in 0..width {
        for r in 0..n {
            let j = idx[r * width + c];
            r_idx.push(if j == NONE { i32::na() } else { j as i32 + 1 });
            r_dist.push(if j == NONE { f64::na() } else { dist[r * width + c] as f64 });
        }
    }
    Ok(list!(idx = r_idx, dist = r_dist))
}

/// @noRd
#[extendr]
fn rs_ward(p: &[i32], i: &[i32], x: &[f64], n_features: i32, idx: &[i32], unit: bool) -> List {
    let values = as_f32(x);
    let rows = Rows { indptr: as_u32(p), indices: as_u32(i), values: &values };
    let n = rows.len();
    as_hclust(linkage::ward(rows, n_features as usize, &from_r(idx, n), idx.len() / n, unit))
}

/// @noRd
#[extendr]
fn rs_average(idx: &[i32], dist: &[f64], n: i32, far: f64) -> List {
    let n = n as usize;
    as_hclust(linkage::average(&from_r(idx, n), &distances_from_r(dist, n), idx.len() / n, far))
}

/// @noRd
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_umap_start(
    idx: &[i32], dist: &[f64], n: i32, init: Nullable<&[f64]>, mix: f64, min_dist: f64, spread: f64,
    epochs: Nullable<i32>, density: f64, seed: i32,
) -> List {
    let (n, density) = (n as usize, density as f32);
    let epochs = match epochs {
        NotNull(e) => e as u32,
        Null => default_epochs(n, density),
    };
    let params = Params {
        mix: mix as f32, min_dist: min_dist as f32, spread: spread as f32, epochs, seed: seed as u32, density,
    };
    // Positions are x and y in turn
    let init: Option<Vec<f32>> = match init {
        NotNull(xy) => Some((0..n).flat_map(|r| [xy[r] as f32, xy[r + n] as f32]).collect()),
        Null => None,
    };
    let k = idx.len() / n;
    let layout = Umap::start_at(&from_r(idx, n), &distances_from_r(dist, n), k, &params, init.as_deref());
    list!(layout = ExternalPtr::new(layout), n_epochs = epochs as i32)
}

/// @noRd
#[extendr]
fn rs_umap_step(mut layout: ExternalPtr<Umap>, count: i32) -> i32 {
    layout.step(count as u32) as i32
}

/// @noRd
#[extendr]
fn rs_umap_layout(layout: ExternalPtr<Umap>) -> Vec<f64> {
    let xy = &layout.xy;
    (0..2).flat_map(|c| xy.iter().skip(c).step_by(2).map(|&v| v as f64)).collect()
}

extendr_module! {
    mod knnectr;
    fn rs_neighbors;
    fn rs_ward;
    fn rs_average;
    fn rs_umap_start;
    fn rs_umap_step;
    fn rs_umap_layout;
}
