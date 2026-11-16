//! Flow routing: depression filling, D8 receivers, drainage order and area.

use crate::Grid;
use std::cmp::Ordering;
use std::collections::{BinaryHeap, VecDeque};

/// Gradient imposed across filled depressions so they still drain (metres per
/// cell). Small enough to be invisible, large enough to survive f64 rounding
/// at mountain elevations.
const FILL_EPS: f64 = 1.0e-7;

/// A cell whose filled level exceeds its bed by more than this is under a lake.
///
/// This must stay well above the total rise the fill can impose along a chain
/// of flat cells (`FILL_EPS` times the cell count, about 0.03 m at 512x512),
/// or flat plains would be mistaken for lakes and stop eroding.
pub const LAKE_TOL: f64 = 0.1;

/// The eight neighbours as `(dx, dy, distance in cells)`.
pub const NEIGHBOURS: [(i32, i32, f64); 8] = [
    (1, 0, 1.0),
    (-1, 0, 1.0),
    (0, 1, 1.0),
    (0, -1, 1.0),
    (1, 1, std::f64::consts::SQRT_2),
    (-1, 1, std::f64::consts::SQRT_2),
    (1, -1, std::f64::consts::SQRT_2),
    (-1, -1, std::f64::consts::SQRT_2),
];

#[derive(Clone, Copy, PartialEq)]
struct Node {
    z: f64,
    i: u32,
}

impl Eq for Node {}

impl Ord for Node {
    // Reversed so `BinaryHeap` pops the lowest cell first.
    fn cmp(&self, other: &Self) -> Ordering {
        other.z.total_cmp(&self.z).then_with(|| other.i.cmp(&self.i))
    }
}

impl PartialOrd for Node {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Flow-routing results plus the scratch buffers needed to compute them.
pub struct Flow {
    /// Surface with depressions filled to their spill level.
    pub filled: Vec<f64>,
    /// Downstream neighbour of each cell; a cell that is its own receiver is
    /// an outlet (base level).
    pub receiver: Vec<u32>,
    /// Distance to the receiver in metres.
    pub dist: Vec<f64>,
    /// Cells ordered so every receiver comes before its donors.
    pub stack: Vec<u32>,
    /// Upstream contributing area weighted by runoff, in square metres.
    pub area: Vec<f64>,

    /// True where the cell lay under a filled depression (a lake) when flow
    /// was last routed.
    pub lake: Vec<bool>,
    /// Cells the network drains to: the base-level cells, or the lowest cell
    /// of a basin that has none.
    pub outlet: Vec<bool>,

    visited: Vec<bool>,
    cursor: Vec<u32>,
    heap: BinaryHeap<Node>,
    pit: VecDeque<u32>,
    donor_start: Vec<u32>,
    donors: Vec<u32>,
}

impl Flow {
    pub fn new(n: usize) -> Self {
        Self {
            filled: vec![0.0; n],
            receiver: vec![0; n],
            dist: vec![0.0; n],
            stack: Vec::with_capacity(n),
            area: vec![0.0; n],
            lake: vec![false; n],
            outlet: vec![false; n],
            visited: vec![false; n],
            cursor: Vec::with_capacity(n),
            heap: BinaryHeap::with_capacity(n / 4),
            pit: VecDeque::new(),
            donor_start: vec![0; n + 1],
            donors: vec![0; n],
        }
    }

    /// Route flow over surface `z`. `base` marks fixed outlet cells; `runoff`
    /// scales each cell's contribution to drainage area.
    pub fn route(&mut self, grid: &Grid, z: &[f64], base: &[bool], runoff: f64) {
        let n = grid.len();
        assert_eq!(z.len(), n);
        assert_eq!(base.len(), n);
        self.fill(grid, z, base);
        for i in 0..n {
            self.lake[i] = self.filled[i] - z[i] > LAKE_TOL;
        }
        self.receivers(grid);
        self.order(n);
        self.accumulate(grid, runoff);
    }

    /// Priority-Flood+epsilon: grow inward from the outlets, always from the lowest
    /// cell on the frontier, raising anything lower than the frontier to just
    /// above it.
    fn fill(&mut self, grid: &Grid, z: &[f64], base: &[bool]) {
        let (nx, ny) = (grid.nx as i32, grid.ny as i32);
        self.visited.fill(false);
        self.outlet.fill(false);
        self.heap.clear();
        self.pit.clear();

        for (i, &is_base) in base.iter().enumerate() {
            if is_base {
                self.seed(i, z[i]);
            }
        }
        if self.heap.is_empty() {
            // A closed basin with no outlet: drain to its lowest point.
            let lowest = (0..z.len()).min_by(|&a, &b| z[a].total_cmp(&z[b])).unwrap();
            self.seed(lowest, z[lowest]);
        }

        loop {
            let c = if let Some(c) = self.pit.pop_front() {
                c as usize
            } else if let Some(node) = self.heap.pop() {
                node.i as usize
            } else {
                break;
            };
            let level = self.filled[c];
            let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
            for &(dx, dy, _) in &NEIGHBOURS {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    continue;
                }
                let j = (y * nx + x) as usize;
                if self.visited[j] {
                    continue;
                }
                self.visited[j] = true;
                if z[j] <= level + FILL_EPS {
                    self.filled[j] = level + FILL_EPS;
                    self.pit.push_back(j as u32);
                } else {
                    self.filled[j] = z[j];
                    self.heap.push(Node { z: z[j], i: j as u32 });
                }
            }
        }
    }

    fn seed(&mut self, i: usize, level: f64) {
        self.visited[i] = true;
        self.outlet[i] = true;
        self.filled[i] = level;
        self.heap.push(Node { z: level, i: i as u32 });
    }

    /// Steepest descent on the filled surface. Outlets are their own receiver;
    /// every other cell has a strictly lower neighbour because the fill
    /// reached it from one.
    fn receivers(&mut self, grid: &Grid) {
        let (nx, ny) = (grid.nx as i32, grid.ny as i32);
        for i in 0..grid.len() {
            if self.outlet[i] {
                self.receiver[i] = i as u32;
                self.dist[i] = 0.0;
                continue;
            }
            let (cx, cy) = ((i as i32) % nx, (i as i32) / nx);
            let here = self.filled[i];
            let mut best = i;
            let mut best_slope = 0.0;
            let mut best_len = 0.0;
            for &(dx, dy, len) in &NEIGHBOURS {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    continue;
                }
                let j = (y * nx + x) as usize;
                let slope = (here - self.filled[j]) / len;
                if slope > best_slope {
                    best_slope = slope;
                    best = j;
                    best_len = len;
                }
            }
            debug_assert!(best != i, "cell {i} has no lower neighbour after filling");
            self.receiver[i] = best as u32;
            self.dist[i] = best_len * grid.dx;
        }
    }

    /// Breadth-first walk up the drainage tree from the outlets.
    fn order(&mut self, n: usize) {
        self.donor_start.fill(0);
        for i in 0..n {
            let r = self.receiver[i] as usize;
            if r != i {
                self.donor_start[r + 1] += 1;
            }
        }
        for i in 0..n {
            self.donor_start[i + 1] += self.donor_start[i];
        }
        self.cursor.clear();
        self.cursor.extend_from_slice(&self.donor_start[..n]);
        for i in 0..n {
            let r = self.receiver[i] as usize;
            if r != i {
                self.donors[self.cursor[r] as usize] = i as u32;
                self.cursor[r] += 1;
            }
        }

        self.stack.clear();
        for i in 0..n {
            if self.receiver[i] as usize == i {
                self.stack.push(i as u32);
            }
        }
        let mut head = 0;
        while head < self.stack.len() {
            let c = self.stack[head] as usize;
            head += 1;
            let (a, b) = (self.donor_start[c] as usize, self.donor_start[c + 1] as usize);
            for k in a..b {
                self.stack.push(self.donors[k]);
            }
        }
        debug_assert_eq!(self.stack.len(), n, "drainage network does not span the grid");
    }

    fn accumulate(&mut self, grid: &Grid, runoff: f64) {
        let cell = grid.dx * grid.dx * runoff;
        self.area.fill(cell);
        for k in (0..self.stack.len()).rev() {
            let i = self.stack[k] as usize;
            let r = self.receiver[i] as usize;
            if r != i {
                self.area[r] += self.area[i];
            }
        }
    }

}
