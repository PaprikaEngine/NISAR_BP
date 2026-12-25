//! Phase unwrapping in two dimensions by minimum-cost flow.
//!
//! The differences of neighbouring wrapped phases, themselves wrapped into ±π, are right
//! wherever the true phase changes by less than π from pixel to pixel. Where that fails, the
//! sum around some 2 x 2 pixels is ±2π instead of 0: a *residue*. Whole cycles then have to be
//! added to some differences until every sum is 0. As proposed by Costantini (IEEE Trans.
//! Geosci. Remote Sens. 36, 1998), those with the least total cost are chosen, which is a flow
//! from positive to negative residues or the edge of the image. Here the cost of a cycle
//! between two pixels grows with the coherence of both, and successive shortest paths
//! (Dijkstra with potentials) give the exact minimum.
//!
//! Pixels of low quality are left out. Crossing them costs nothing, so that all loops they
//! touch are one node of the network.
//!
//! # Limits
//!
//! - The cheapest solution need not be the true one. A phase that changes by more than π
//!   between pixels along a closed line (a steep rim, a tall building) gets no residue at all, or
//!   is cut in the wrong place. Nothing here knows about shadows, layover or slopes.
//! - Areas separated by pixels left out are unwrapped each for itself. They are then joined
//!   by the multiple of 2π that makes the phases across the narrowest gap most alike, which is a
//!   guess that gets worse with the width of the gap. [`Unwrapped::components`] tells which they are.
//! - Every residue is solved for at once; a noisy image of many millions of pixels takes long.

use std::{
    cmp::Reverse,
    collections::{BinaryHeap, HashMap, VecDeque},
    f64::consts::TAU,
};

/// Result of [`unwrap`].
#[derive(Debug, Clone, PartialEq)]
pub struct Unwrapped {
    /// Rad; NaN where not unwrapped. Equal to the wrapped phase plus whole cycles.
    pub phase: Vec<f32>,
    /// 0 where not unwrapped, else the number of the connected area, from 1 for the largest.
    pub components: Vec<u32>,
    pub report: Report,
}

/// What happened in [`unwrap`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Report {
    /// Pixels of sufficient quality, and those of them unwrapped, which are in areas large enough.
    pub valid: usize,
    pub unwrapped: usize,
    /// Loops of four valid pixels, and those with a residue of either sign.
    pub loops: usize,
    pub positive: usize,
    pub negative: usize,
    /// Cycles added between neighbouring valid pixels.
    pub cycles: usize,
    pub components: usize,
}

/// `phase` into (-π, π].
pub fn wrap(phase: f64) -> f64 {
    phase - TAU * (phase / TAU).round()
}

fn find(parent: &mut [u32], mut i: u32) -> u32 {
    while parent[i as usize] != i {
        let up = parent[parent[i as usize] as usize];
        parent[i as usize] = up;
        i = up;
    }
    i
}

fn union(parent: &mut [u32], a: u32, b: u32) {
    let (a, b) = (find(parent, a), find(parent, b));
    // The smaller number stays, whatever the order.
    parent[a.max(b) as usize] = a.min(b);
}

/// Neighbouring valid pixels, and the loops on both sides of the line between them.
struct Edge {
    pixels: (u32, u32),
    /// A cycle added to the difference (second minus first pixel) takes one from node `.0`,
    /// and gives one to node `.1`.
    nodes: (u32, u32),
    cost: i64,
    cycles: i32,
}

impl Edge {
    /// Cost of moving one unit out of the first node, or into it.
    fn price(&self, out: bool) -> i64 {
        match (out, self.cycles) {
            (true, k) if k < 0 => -self.cost,
            (false, k) if k > 0 => -self.cost,
            _ => self.cost,
        }
    }
}

/// Cost of a cycle between pixels of these qualities, 0 to 1.
fn cost(a: f32, b: f32) -> i64 {
    let q = f64::from(a.min(b)).clamp(0.0, 0.99);
    // About the inverse variance of the phase, which rises steeply towards coherence 1.
    1 + (20.0 * q * q / (1.0 - q * q)).min(400.0).round() as i64
}

/// Unwraps `phase` (rad), an image with `columns` columns. Pixels are left out if their
/// `quality`, usually the coherence, is below `least`, or if either is NaN, and areas of fewer
/// than `smallest` pixels too.
///
/// # Panics
/// If the sizes do not fit together.
pub fn unwrap(
    phase: &[f32],
    quality: &[f32],
    columns: usize,
    least: f32,
    smallest: usize,
) -> Unwrapped {
    assert!(columns > 0 && phase.len().is_multiple_of(columns) && quality.len() == phase.len());
    let rows = phase.len() / columns;
    let valid: Vec<bool> = (phase.iter().zip(quality))
        .map(|(p, &q)| p.is_finite() && q >= least)
        .collect();
    let mut report = Report {
        valid: valid.iter().filter(|&&v| v).count(),
        ..Report::default()
    };

    // Loops are numbered by their upper left pixel, with a frame of one more on each side
    // that is all node 0, the outside.
    let across = columns + 1;
    let node = |row: usize, column: usize| (row * across + column) as u32;
    let mut parent: Vec<u32> = (0..(rows + 1) * across).map(|i| i as u32).collect();
    for row in 0..=rows {
        for column in [0, columns] {
            union(&mut parent, 0, node(row, column));
        }
    }
    for column in 0..=columns {
        for row in [0, rows] {
            union(&mut parent, 0, node(row, column));
        }
    }
    // Loop `node(r, c)` has the pixels (r-1..=r, c-1..=c). The line from (r, c) to (r, c+1) lies
    // between the loops node(r, c+1) above and node(r+1, c+1) below; that from (r, c) to (r+1, c)
    // between node(r+1, c) on the left and node(r+1, c+1) on the right.
    let mut edges = Vec::new();
    for row in 0..rows {
        for column in 0..columns {
            let i = row * columns + column;
            let below = node(row + 1, column + 1);
            // Around a loop, clockwise: right along the top, down on the right side.
            let right = (column + 1 < columns).then(|| (i + 1, (node(row, column + 1), below)));
            let down = (row + 1 < rows).then(|| (i + columns, (below, node(row + 1, column))));
            for (j, nodes) in [right, down].into_iter().flatten() {
                if valid[i] && valid[j] {
                    edges.push(Edge {
                        pixels: (i as u32, j as u32),
                        nodes,
                        cost: cost(quality[i], quality[j]),
                        cycles: 0,
                    });
                } else {
                    union(&mut parent, nodes.0, nodes.1);
                }
            }
        }
    }
    let difference = |e: &Edge| {
        let (a, b) = (phase[e.pixels.0 as usize], phase[e.pixels.1 as usize]);
        wrap(f64::from(b) - f64::from(a))
    };
    // Whole cycles around each node. A cycle added to an edge moves one from `.0` to `.1`.
    let mut sums = vec![0.0; parent.len()];
    for e in &mut edges {
        let d = difference(e);
        e.nodes = (find(&mut parent, e.nodes.0), find(&mut parent, e.nodes.1));
        sums[e.nodes.0 as usize] -= d;
        sums[e.nodes.1 as usize] += d;
    }
    let mut excess: Vec<i64> = sums.iter().map(|s| (s / TAU).round() as i64).collect();
    for row in 1..rows {
        for column in 1..columns {
            let i = row * columns + column;
            if [i, i - 1, i - columns, i - columns - 1]
                .iter()
                .all(|&i| valid[i])
            {
                report.loops += 1;
                let sum = excess[node(row, column) as usize];
                report.positive += usize::from(sum > 0);
                report.negative += usize::from(sum < 0);
            }
        }
    }
    solve(&mut edges, &mut excess);
    report.cycles = edges.iter().map(|e| e.cycles.unsigned_abs() as usize).sum();

    // Phases, by adding up differences.
    let mut neighbours: Vec<Vec<(u32, f64)>> = vec![Vec::new(); phase.len()];
    for e in &edges {
        let d = difference(e) + TAU * f64::from(e.cycles);
        neighbours[e.pixels.0 as usize].push((e.pixels.1, d));
        neighbours[e.pixels.1 as usize].push((e.pixels.0, -d));
    }
    let mut result = vec![f64::NAN; phase.len()];
    let mut areas: Vec<Vec<u32>> = Vec::new();
    for start in 0..phase.len() {
        if !valid[start] || !result[start].is_nan() {
            continue;
        }
        result[start] = phase[start].into();
        let mut area = vec![start as u32];
        let mut next = 0;
        while let Some(&i) = area.get(next) {
            next += 1;
            for &(j, d) in &neighbours[i as usize] {
                if result[j as usize].is_nan() {
                    result[j as usize] = result[i as usize] + d;
                    area.push(j);
                }
            }
        }
        areas.push(area);
    }
    areas.sort_by_key(|a| (Reverse(a.len()), a[0]));
    let mut components = vec![0; phase.len()];
    for (k, area) in areas.iter().enumerate() {
        let keep = area.len() >= smallest;
        for &i in area {
            if keep {
                components[i as usize] = k as u32 + 1;
                report.unwrapped += 1;
            } else {
                result[i as usize] = f64::NAN;
            }
        }
        report.components += usize::from(keep);
    }
    join(&mut result, &components, columns, report.components);
    Unwrapped {
        phase: result.iter().map(|&v| v as f32).collect(),
        components,
        report,
    }
}

/// Moves `excess` along `edges` at least cost until there is none.
fn solve(edges: &mut [Edge], excess: &mut [i64]) {
    let n = excess.len();
    // Edges at each node, one after another.
    let mut first = vec![0u32; n + 1];
    let real = |e: &Edge| e.nodes.0 != e.nodes.1;
    for e in edges.iter().filter(|e| real(e)) {
        first[e.nodes.0 as usize + 1] += 1;
        first[e.nodes.1 as usize + 1] += 1;
    }
    for i in 0..n {
        first[i + 1] += first[i];
    }
    let mut fill = first.clone();
    let mut incident = vec![0u32; first[n] as usize];
    for (k, e) in edges.iter().enumerate().filter(|(_, e)| real(e)) {
        for node in [e.nodes.0, e.nodes.1] {
            incident[fill[node as usize] as usize] = k as u32;
            fill[node as usize] += 1;
        }
    }
    let mut potential = vec![0i64; n];
    let mut distance = vec![i64::MAX; n];
    let mut by = vec![u32::MAX; n];
    let mut done = vec![false; n];
    let mut seen: Vec<u32> = Vec::new();
    let mut heap = BinaryHeap::new();
    for source in 0..n {
        while excess[source] > 0 {
            heap.clear();
            heap.push(Reverse((0i64, source as u32)));
            distance[source] = 0;
            seen.push(source as u32);
            let mut target = None;
            while let Some(Reverse((d, u))) = heap.pop() {
                let i = u as usize;
                if done[i] {
                    continue;
                }
                done[i] = true;
                if excess[i] < 0 {
                    target = Some(i);
                    break;
                }
                for &k in &incident[first[i] as usize..first[i + 1] as usize] {
                    let e = &edges[k as usize];
                    let out = e.nodes.0 == u;
                    let v = if out { e.nodes.1 } else { e.nodes.0 };
                    let j = v as usize;
                    if done[j] {
                        continue;
                    }
                    let length = d + e.price(out) + potential[i] - potential[j];
                    if length < distance[j] {
                        if distance[j] == i64::MAX {
                            seen.push(v);
                        }
                        distance[j] = length;
                        by[j] = k;
                        heap.push(Reverse((length, v)));
                    }
                }
            }
            if let Some(target) = target {
                let whole = distance[target];
                for &v in &seen {
                    let j = v as usize;
                    if done[j] {
                        potential[j] += distance[j] - whole;
                    }
                }
                let mut j = target;
                while j != source {
                    let e = &mut edges[by[j] as usize];
                    // Into `j` from the other side.
                    if e.nodes.1 as usize == j {
                        e.cycles += 1;
                        j = e.nodes.0 as usize;
                    } else {
                        e.cycles -= 1;
                        j = e.nodes.1 as usize;
                    }
                }
                excess[source] -= 1;
                excess[target] += 1;
            }
            for v in seen.drain(..) {
                let j = v as usize;
                (distance[j], by[j], done[j]) = (i64::MAX, u32::MAX, false);
            }
            if target.is_none() {
                // Cannot happen, as each connected part of the network adds up to 0.
                break;
            }
        }
    }
}

/// Shifts areas by whole cycles so that they fit across the gaps between them.
fn join(phase: &mut [f64], components: &[u32], columns: usize, count: usize) {
    /// Pairs of pixels looked at for each pair of areas.
    const LINKS: usize = 25;
    if count < 2 {
        return;
    }
    // Every pixel gets the nearest unwrapped one, by steps from pixel to pixel.
    let mut nearest: Vec<Option<(u32, u32)>> = (0..phase.len())
        .map(|i| (components[i] > 0).then_some((i as u32, 0)))
        .collect();
    let mut queue: VecDeque<usize> = (0..phase.len()).filter(|&i| components[i] > 0).collect();
    let around = |i: usize| {
        let (column, rest) = (i % columns, phase.len() - i);
        [
            (column > 0).then(|| i - 1),
            (column + 1 < columns).then_some(i + 1),
            (i >= columns).then(|| i - columns),
            (rest > columns).then_some(i + columns),
        ]
    };
    while let Some(i) = queue.pop_front() {
        let Some((origin, steps)) = nearest[i] else {
            continue;
        };
        for j in around(i).into_iter().flatten() {
            if nearest[j].is_none() {
                nearest[j] = Some((origin, steps + 1));
                queue.push_back(j);
            }
        }
    }
    // Where the surroundings of two areas meet, the gap between them, by its width.
    type Links = Vec<(u32, u32, u32)>;
    let mut gaps: HashMap<(u32, u32), Links> = HashMap::new();
    for i in 0..phase.len() {
        for j in around(i).into_iter().flatten() {
            let (Some((p, a)), Some((q, b))) = (nearest[i], nearest[j]) else {
                continue;
            };
            let pair = (components[p as usize], components[q as usize]);
            if pair.0 < pair.1 {
                gaps.entry(pair).or_default().push((a + b + 1, p, q));
            }
        }
    }
    let mut links: Vec<(u32, (u32, u32), i64)> = Vec::new();
    for (pair, mut gap) in gaps {
        gap.sort_unstable();
        gap.dedup();
        gap.truncate(LINKS);
        let steps = gap.iter();
        let mut steps: Vec<f64> = steps
            .map(|&(_, p, q)| phase[p as usize] - phase[q as usize])
            .collect();
        steps.sort_unstable_by(f64::total_cmp);
        let cycles = (steps[steps.len() / 2] / TAU).round() as i64;
        links.push((gap[0].0, pair, cycles));
    }
    links.sort_unstable();
    // The narrowest gaps first. For each area, the group it has joined and its cycles there.
    let mut group: Vec<(usize, i64)> = (0..=count).map(|k| (k, 0)).collect();
    for (_, (a, b), cycles) in links {
        let ((ga, na), (gb, nb)) = (group[a as usize], group[b as usize]);
        if ga == gb {
            continue;
        }
        // Phase of a + na = that of b + nb + shift, in cycles.
        let shift = cycles + na - nb;
        for member in group.iter_mut().filter(|m| m.0 == gb) {
            *member = (ga, member.1 + shift);
        }
    }
    let base = group[1];
    for (value, &c) in phase.iter_mut().zip(components) {
        let (g, cycles) = group[c as usize];
        if c > 0 && g == base.0 {
            *value += TAU * (cycles - base.1) as f64;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn image(rows: usize, columns: usize, f: impl Fn(f64, f64) -> f64) -> Vec<f64> {
        (0..rows * columns)
            .map(|i| f((i / columns) as f64, (i % columns) as f64))
            .collect()
    }

    /// Repeatable numbers of about normal distribution.
    fn noise(i: usize) -> f64 {
        let u = |k: usize| {
            let mut x = (i * 12 + k) as u64 ^ 0x9e37_79b9_7f4a_7c15;
            x = (x ^ x >> 30).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            x = (x ^ x >> 27).wrapping_mul(0x94d0_49bb_1331_11eb);
            (x ^ x >> 31) as f64 / u64::MAX as f64
        };
        (0..12).map(u).sum::<f64>() - 6.0
    }

    fn wrapped(truth: &[f64]) -> Vec<f32> {
        truth.iter().map(|&v| wrap(v) as f32).collect()
    }

    /// Pixels that are off by a whole number of cycles from most others.
    fn wrong(found: &[f32], truth: &[f64]) -> usize {
        let cycles = |(&f, t): (&f32, &f64)| ((f64::from(f) - t) / TAU).round() as i64;
        let pairs = || found.iter().zip(truth).filter(|(f, _)| f.is_finite());
        let mut counts: HashMap<i64, usize> = HashMap::new();
        for pair in pairs() {
            *counts.entry(cycles(pair)).or_default() += 1;
        }
        pairs().count() - counts.values().max().copied().unwrap_or(0)
    }

    #[test]
    fn smooth_phase_comes_back_exactly() {
        let (rows, columns) = (70, 90);
        let truth = image(rows, columns, |y, x| {
            30.0 * (-((y - 30.0).powi(2) + (x - 50.0).powi(2)) / 400.0).exp() + 0.3 * x
        });
        let u = unwrap(&wrapped(&truth), &vec![0.9; truth.len()], columns, 0.3, 1);
        assert_eq!((u.report.positive, u.report.negative), (0, 0));
        assert_eq!(u.report.loops, (rows - 1) * (columns - 1));
        assert_eq!((u.report.components, u.report.cycles), (1, 0));
        let offset = f64::from(u.phase[0]) - truth[0];
        for (f, t) in u.phase.iter().zip(&truth) {
            assert!((f64::from(*f) - t - offset).abs() < 1e-4);
        }
    }

    #[test]
    fn noise_makes_residues_and_few_errors() {
        let (rows, columns) = (120, 150);
        let truth = image(rows, columns, |y, x| 0.25 * x + 0.1 * y);
        let sigma = 0.9;
        let noisy: Vec<f64> = (truth.iter().enumerate())
            .map(|(i, t)| t + sigma * noise(i))
            .collect();
        let u = unwrap(&wrapped(&noisy), &vec![0.5; truth.len()], columns, 0.3, 1);
        // Relative to the noisy phase, which is right up to whole cycles.
        let errors = wrong(&u.phase, &noisy) as f64 / truth.len() as f64;
        println!("{:?}, {:.2} % wrong", u.report, 100.0 * errors);
        assert!(u.report.positive > 200 && errors < 0.05);
        // A whole number of cycles has been added, whatever happened.
        for (f, p) in u.phase.iter().zip(&noisy) {
            assert!(wrap(f64::from(*f) - p).abs() < 1e-3);
        }
    }

    /// The phase around a point cannot be unwrapped; the cut goes where the quality is low.
    #[test]
    fn cycles_follow_the_low_quality() {
        // A single residue, with a line of low quality from there to the left edge that makes
        // a detour.
        let (rows, columns) = (30, 30);
        let weak = |y: usize, x: usize| {
            x <= 15 && y == if x < 8 { 10 } else { 14 } || x == 8 && (10..=14).contains(&y)
        };
        let turn = |y: f64, x: f64| (y - 13.5).atan2(x - 15.4);
        let truth = image(rows, columns, turn);
        let quality: Vec<f32> = (0..rows * columns)
            .map(|i| match weak(i / columns, i % columns) {
                true => 0.31,
                false => 0.95,
            })
            .collect();
        let u = unwrap(&wrapped(&truth), &quality, columns, 0.3, 1);
        println!("{:?}", u.report);
        assert_eq!(u.report.positive + u.report.negative, 1);
        assert_eq!(u.report.components, 1);
        let mut cuts = 0;
        for i in (0..rows * columns).filter(|i| i % columns + 1 < columns && i / columns + 1 < rows)
        {
            for j in [i + 1, i + columns] {
                if (u.phase[i] - u.phase[j]).abs() > 3.2 {
                    cuts += 1;
                    let low = [i, j].iter().any(|&i| weak(i / columns, i % columns));
                    assert!(low, "cut at {}, {}", i / columns, i % columns);
                }
            }
        }
        assert!(cuts > 10);
    }

    #[test]
    fn areas_are_joined_across_gaps() {
        let (rows, columns) = (40, 60);
        let truth = image(rows, columns, |_, x| 0.4 * x);
        let quality: Vec<f32> = (0..rows * columns)
            .map(|i| {
                let gap = (20..24).contains(&(i % columns)) || (40..43).contains(&(i % columns));
                if gap { 0.1 } else { 0.9 }
            })
            .collect();
        let u = unwrap(&wrapped(&truth), &quality, columns, 0.3, 5);
        assert_eq!(u.report.components, 3);
        assert_eq!(wrong(&u.phase, &truth), 0);
        assert!(u.phase[21].is_nan() && u.components[21] == 0);
        // Small areas are dropped.
        let u = unwrap(&wrapped(&truth), &quality, columns, 0.3, 750);
        assert_eq!(u.report.components, 1);
    }

    #[test]
    fn nothing_to_unwrap_is_no_error() {
        let u = unwrap(&[0.0; 12], &[0.0; 12], 4, 0.3, 1);
        assert_eq!(u.report, Report::default());
        assert!(u.phase.iter().all(|v| v.is_nan()));
    }
}
