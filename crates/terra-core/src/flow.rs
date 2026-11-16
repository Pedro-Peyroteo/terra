//! Flow routing: depression filling, downhill links, drainage order and area.
//!
//! Water leaves each cell toward lower neighbours. In single-direction mode it
//! all goes to the steepest one (D8). In multiple-direction mode it is shared
//! between every lower neighbour in proportion to a power of the slope
//! (Freeman 1991; Quinn et al. 1991), which lets flow spread on open slopes
//! and gather in hollows instead of following the grid.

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

/// Links carrying less than this share of a cell's flow are dropped and their
/// share given to the others.
const MIN_SHARE: f64 = 0.01;

/// The eight neighbours as `(dx, dy, distance in cells, contour length)`. The
/// contour lengths are those of Quinn et al. (1991), as fractions of a cell.
pub const NEIGHBOURS: [(i32, i32, f64, f64); 8] = [
    (1, 0, 1.0, 0.5),
    (-1, 0, 1.0, 0.5),
    (0, 1, 1.0, 0.5),
    (0, -1, 1.0, 0.5),
    (1, 1, std::f64::consts::SQRT_2, 0.354),
    (-1, 1, std::f64::consts::SQRT_2, 0.354),
    (1, -1, std::f64::consts::SQRT_2, 0.354),
    (-1, -1, std::f64::consts::SQRT_2, 0.354),
];

/// How a cell's flow is divided between its lower neighbours.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Routing {
    /// Everything goes to the steepest neighbour.
    Steepest,
    /// Shared in proportion to `slope^exponent`. 1 spreads flow widely;
    /// larger values concentrate it toward the steepest neighbour.
    Multiple { exponent: f64 },
}

/// One downhill connection from a cell.
#[derive(Clone, Copy, Debug)]
pub struct Link {
    /// The lower neighbour.
    pub to: u32,
    /// Share of the cell's flow that takes this link; a cell's shares sum to 1.
    pub weight: f64,
    /// Distance to the neighbour in metres.
    pub len: f64,
}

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
    /// The neighbour taking the largest share of each cell's flow; a cell that
    /// is its own receiver is an outlet.
    pub receiver: Vec<u32>,
    /// Distance to that neighbour in metres.
    pub dist: Vec<f64>,
    /// Cells in drainage order: every cell comes after all the cells it
    /// drains to.
    pub stack: Vec<u32>,
    /// Upstream contributing area weighted by runoff, in square metres.
    pub area: Vec<f64>,
    /// True where the cell lay under a filled depression (a lake) when flow
    /// was last routed.
    pub lake: Vec<bool>,
    /// Cells the network drains to: the base-level cells, or the lowest cell
    /// of a basin that has none.
    pub outlet: Vec<bool>,

    /// Downhill links of all cells, grouped by cell; see [`Flow::links`].
    links: Vec<Link>,
    link_start: Vec<u32>,
    /// Each cell's place in `stack`.
    rank: Vec<u32>,
    visited: Vec<bool>,
    heap: BinaryHeap<Node>,
    pit: VecDeque<u32>,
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
            links: Vec::with_capacity(2 * n),
            link_start: vec![0; n + 1],
            rank: vec![0; n],
            visited: vec![false; n],
            heap: BinaryHeap::with_capacity(n / 4),
            pit: VecDeque::new(),
        }
    }

    /// The downhill links of cell `i`; empty for an outlet.
    #[inline]
    pub fn links(&self, i: usize) -> &[Link] {
        &self.links[self.link_start[i] as usize..self.link_start[i + 1] as usize]
    }

    /// Route flow over surface `z`. `base` marks fixed outlet cells; `runoff`
    /// scales each cell's contribution to drainage area.
    pub fn route(&mut self, grid: &Grid, z: &[f64], base: &[bool], runoff: f64, routing: Routing) {
        self.network(grid, z, base, routing);
        self.accumulate(grid, runoff, None);
    }

    /// As [`Flow::route`], with each cell's contribution to drainage area
    /// scaled by `runoff` times its own entry in `rain`, so that `area`
    /// stands for the water a river carries where rainfall is uneven.
    pub fn route_weighted(
        &mut self,
        grid: &Grid,
        z: &[f64],
        base: &[bool],
        runoff: f64,
        rain: &[f64],
        routing: Routing,
    ) {
        assert_eq!(rain.len(), grid.len());
        self.network(grid, z, base, routing);
        self.accumulate(grid, runoff, Some(rain));
    }

    fn network(&mut self, grid: &Grid, z: &[f64], base: &[bool], routing: Routing) {
        let n = grid.len();
        assert_eq!(z.len(), n);
        assert_eq!(base.len(), n);
        self.fill(grid, z, base);
        for i in 0..n {
            self.lake[i] = self.filled[i] - z[i] > LAKE_TOL;
        }
        self.link(grid, routing);
    }

    /// Priority-Flood+epsilon: grow inward from the outlets, always from the
    /// lowest cell on the frontier, raising anything lower than the frontier
    /// to just above it. The order in which cells are reached is a drainage
    /// order: each cell is reached from a lower one.
    fn fill(&mut self, grid: &Grid, z: &[f64], base: &[bool]) {
        let (nx, ny) = (grid.nx as i32, grid.ny as i32);
        self.visited.fill(false);
        self.outlet.fill(false);
        self.heap.clear();
        self.pit.clear();
        self.stack.clear();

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
            self.rank[c] = self.stack.len() as u32;
            self.stack.push(c as u32);
            let level = self.filled[c];
            let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
            for &(dx, dy, _, _) in &NEIGHBOURS {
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
        debug_assert_eq!(self.stack.len(), z.len(), "the fill did not reach every cell");
    }

    fn seed(&mut self, i: usize, level: f64) {
        self.visited[i] = true;
        self.outlet[i] = true;
        self.filled[i] = level;
        self.heap.push(Node { z: level, i: i as u32 });
    }

    /// Build each cell's downhill links on the filled surface. A neighbour
    /// qualifies if it is lower and comes earlier in the drainage order; the
    /// cell the fill reached this one from always does.
    fn link(&mut self, grid: &Grid, routing: Routing) {
        let (nx, ny) = (grid.nx as i32, grid.ny as i32);
        self.links.clear();
        for i in 0..grid.len() {
            self.link_start[i] = self.links.len() as u32;
            if self.outlet[i] {
                self.receiver[i] = i as u32;
                self.dist[i] = 0.0;
                continue;
            }
            let (cx, cy) = ((i as i32) % nx, (i as i32) / nx);
            let here = self.filled[i];
            // (neighbour, distance in cells, slope, contour length)
            let mut lower = [(0usize, 0.0f64, 0.0f64, 0.0f64); 8];
            let mut count = 0;
            let mut steepest = 0;
            for &(dx, dy, len, contour) in &NEIGHBOURS {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    continue;
                }
                let j = (y * nx + x) as usize;
                let slope = (here - self.filled[j]) / len;
                if slope > 0.0 && self.rank[j] < self.rank[i] {
                    if slope > lower[steepest].2 {
                        steepest = count;
                    }
                    lower[count] = (j, len, slope, contour);
                    count += 1;
                }
            }
            debug_assert!(count > 0, "cell {i} has no lower neighbour after filling");
            let top = lower[steepest];
            self.receiver[i] = top.0 as u32;
            self.dist[i] = top.1 * grid.dx;

            let exponent = match routing {
                Routing::Multiple { exponent } if count > 1 => exponent,
                _ => {
                    self.push(top.0, 1.0, top.1 * grid.dx);
                    continue;
                }
            };
            // Shares relative to the steepest link, which keeps the powers in
            // range whatever the slopes are.
            let mut share = [0.0f64; 8];
            let mut total = 0.0;
            for k in 0..count {
                let relative = lower[k].2 / top.2;
                // The general power function is slow enough to dominate
                // routing; the common exponents avoid it.
                let powered = if exponent == 1.0 {
                    relative
                } else if exponent == 1.5 {
                    relative * relative.sqrt()
                } else if exponent == 2.0 {
                    relative * relative
                } else {
                    relative.powf(exponent)
                };
                share[k] = powered * lower[k].3;
                total += share[k];
            }
            let mut kept = 0.0;
            for k in 0..count {
                if k != steepest && share[k] < MIN_SHARE * total {
                    share[k] = 0.0;
                }
                kept += share[k];
            }
            for k in 0..count {
                if share[k] > 0.0 {
                    self.push(lower[k].0, share[k] / kept, lower[k].1 * grid.dx);
                }
            }
        }
        self.link_start[grid.len()] = self.links.len() as u32;
    }

    fn push(&mut self, to: usize, weight: f64, len: f64) {
        self.links.push(Link { to: to as u32, weight, len });
    }

    /// Pass each cell's area down its links, highest cells first.
    fn accumulate(&mut self, grid: &Grid, runoff: f64, rain: Option<&[f64]>) {
        let cell = grid.dx * grid.dx * runoff;
        match rain {
            Some(rain) => {
                for (area, weight) in self.area.iter_mut().zip(rain) {
                    *area = cell * weight;
                }
            }
            None => self.area.fill(cell),
        }
        for k in (0..self.stack.len()).rev() {
            let i = self.stack[k] as usize;
            let area = self.area[i];
            for l in self.link_start[i] as usize..self.link_start[i + 1] as usize {
                let link = self.links[l];
                self.area[link.to as usize] += area * link.weight;
            }
        }
    }
}
