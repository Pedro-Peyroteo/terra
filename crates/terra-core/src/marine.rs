//! The sea floor: how sediment spreads offshore.
//!
//! Sediment a river brings to the coast is moved on by waves and currents,
//! down the shoreface and across the shelf. Over geological time this is
//! well described as diffusion of the sea floor (Kaufman et al. 1991;
//! Rivenaes 1992; Yuan et al. 2019), with diffusivities of order 10² to
//! 10³ m²/yr, a thousand times those of soil creep on land.
//!
//! At such diffusivities an explicit step would need thousands of sub-steps,
//! so the step is implicit (backward Euler):
//!
//! ```text
//! z_new - r * laplacian(z_new) = z_old + supply,     r = D dt / dx²
//! ```
//!
//! over the sea cells, solved by conjugate gradients. The transport is
//! driven by waves, whose stirring of the bed dies away with depth, so the
//! diffusivity falls off exponentially with water depth (Kaufman et al.
//! 1991; Rivenaes 1992): each cell carries a *mobility*, the fraction of
//! `r` that applies there, and a link between two cells takes the mean of
//! theirs. This is what builds a shelf near wave base and a slope beyond it.
//! Land cells and the
//! edges of the map are walls that nothing crosses; open-ocean cells keep
//! their floor, and whatever diffuses into them leaves the map. The sum of
//! the equations shows that the sediment added is exactly what the sea floor
//! gained plus what reached the open ocean, which is how the model accounts
//! for it.
//!
//! The diffusion is a model of *sediment* transport, so a cell can only send
//! on sediment it has: its cover, what arrives this step, and what flows in
//! from upslope. Bare rock is not worn away. Each exchange between two cells
//! is scaled by a limiter belonging to the higher of the two, and passes
//! shrink the limiters of cells that would otherwise send out more than they
//! have, until none does by more than a centimetre. Each limit is set for
//! the cell sitting on its rock, where it ends up, which is what makes the
//! passes converge in a handful. Every pass is a symmetric linear solve, so
//! sediment is still exactly conserved; any rock the last pass still
//! removes is reported. The open ocean is never a source of sediment.

use crate::{maths, Grid};
use rayon::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};
use std::sync::OnceLock;

/// Share of the shallow-water spreading rate that remains far below wave
/// base, where gravity flows and bottom currents still move sediment, but
/// slowly. Not taken from a source: it keeps deep slopes from steepening
/// without limit, and is for the validation pass to check.
pub const DEEP_MOBILITY: f64 = 0.01;

/// The share of the marine diffusivity that applies `depth` metres below
/// sea level: wave stirring dies away exponentially with depth over
/// `wave_depth` (Kaufman et al. 1991), down to [`DEEP_MOBILITY`].
pub fn mobility(depth: f64, wave_depth: f64) -> f64 {
    DEEP_MOBILITY + (1.0 - DEEP_MOBILITY) * maths::exp(-depth.max(0.0) / wave_depth)
}

/// The four neighbours used by the sea-floor Laplacian: east, west, south,
/// north. Unknowns are numbered in grid order, so west and north come
/// before a cell and east and south after it.
const SIDES: [(i32, i32); 4] = [(1, 0), (-1, 0), (0, 1), (0, -1)];
const NONE: u32 = u32::MAX;

/// The conjugate-gradient solve stops when the residual has fallen to this
/// fraction of the right-hand side. Sediment is conserved exactly whatever
/// the tolerance, because what reaches the open ocean is worked out as what
/// was supplied less what stayed; the tolerance only decides how precisely
/// it is spread.
const TOLERANCE: f64 = 1.0e-10;
const MAX_ITERATIONS: usize = 20_000;
/// Passes of limiting what each cell may send on: at most this many, and
/// no more once no cell sends more than `SLACK` beyond what it has.
const LIMITER_PASSES: usize = 8;
const SLACK: f64 = 0.01;
/// About this many unknowns to a block of the preconditioner. Each block,
/// a run of unknowns in grid order, is factored as if the rest of the sea
/// were not there, so blocks can be swept on separate cores; larger blocks
/// precondition better.
const BLOCK: usize = 4096;
/// Unknowns to a chunk when the solve's loops are shared between cores.
/// Sums are taken chunk by chunk and the chunks' sums added in order, so
/// the result does not depend on how many cores share the work.
const CHUNK: usize = 2048;
/// The solve is held back by how fast memory can be read, not by the
/// cores, so it runs on a pool of at most this many threads of its own. On
/// the laptop it was measured on (8 cores, two memory channels) it ran
/// fastest on 4 to 6 threads, 1.6 to 2.4 times faster than on one, and
/// slower again on more. The result does not depend on it.
const SOLVE_THREADS: usize = 4;

fn solve_pool() -> &'static ThreadPool {
    static POOL: OnceLock<ThreadPool> = OnceLock::new();
    POOL.get_or_init(|| {
        ThreadPoolBuilder::new()
            .num_threads(SOLVE_THREADS.min(rayon::current_num_threads()))
            .thread_name(|i| format!("sea floor {i}"))
            .build()
            .expect("threads for the sea floor")
    })
}

/// Scratch space for the marine step, reusable from step to step.
pub struct Marine {
    /// For each cell, its place among the unknowns, or `u32::MAX`.
    index: Vec<u32>,
    cells: Vec<u32>,
    /// For each unknown, its four neighbours in `SIDES` order: the
    /// neighbouring unknown (or `NONE`), and the neighbouring cell (or `NONE`
    /// off the map).
    near: Vec<[u32; 4]>,
    near_cell: Vec<[u32; 4]>,
    /// For each unknown: the conductance of the link to each of its four
    /// neighbours, `r` times the mean mobility of its two ends (0 where the
    /// neighbour is land or off the map), then the same scaled by the
    /// limiter, and how much of its sediment each cell may send.
    base: Vec<[f64; 4]>,
    links: Vec<[f64; 4]>,
    limiter: Vec<f64>,
    /// Where each block of the preconditioner starts among the unknowns,
    /// and, last, the number of unknowns.
    blocks: Vec<usize>,
    /// The cells from the highest estimate down, as the last pass left
    /// them.
    order: Vec<u32>,
    diagonal: Vec<f64>,
    rhs: Vec<f64>,
    x: Vec<f64>,
    residual: Vec<f64>,
    direction: Vec<f64>,
    product: Vec<f64>,
    preconditioned: Vec<f64>,
    /// Conjugate-gradient iterations the last step took, over all its
    /// passes, and the passes it took.
    pub iterations: usize,
    pub passes: usize,
    /// Rock the last step still wore away below the sediment, summed over
    /// cells, m: what the limiter did not catch.
    pub rock_removed: f64,
    /// Sediment the last step carried across the links into the open ocean,
    /// summed over cells, m (not counting supply delivered straight to it).
    pub boundary_flux: f64,
    /// The reciprocals of the incomplete-Cholesky pivots of the current
    /// links.
    pivots: Vec<f64>,
    /// Each link times its own end's reciprocal pivot, for the sweeps; 0
    /// where the neighbour is not an unknown.
    gains: Vec<[f64; 4]>,
    /// What the last solve added to the sea floor, summed over cells, m.
    kept: f64,
}

impl Marine {
    pub fn new(cells: usize) -> Self {
        Self {
            index: vec![u32::MAX; cells],
            cells: Vec::new(),
            near: Vec::new(),
            near_cell: Vec::new(),
            base: Vec::new(),
            links: Vec::new(),
            limiter: Vec::new(),
            blocks: Vec::new(),
            order: Vec::new(),
            diagonal: Vec::new(),
            rhs: Vec::new(),
            x: Vec::new(),
            residual: Vec::new(),
            direction: Vec::new(),
            product: Vec::new(),
            preconditioned: Vec::new(),
            iterations: 0,
            passes: 0,
            rock_removed: 0.0,
            boundary_flux: 0.0,
            pivots: Vec::new(),
            gains: Vec::new(),
            kept: 0.0,
        }
    }

    /// One implicit step of sea-floor diffusion with `r = D dt / dx²`.
    ///
    /// `sea` marks cells under the sea, `open` the open-ocean cells among
    /// them (whose floor is held), `supply` the thickness of sediment
    /// arriving at each cell this step, `cover` the sediment already lying
    /// on each cell, and `mobility` the fraction of `r` that applies at each
    /// cell. Sea cells that are not open are updated in `z`.
    /// Returns the thickness, summed over cells, that left through the open
    /// ocean, including any supply delivered straight to it.
    #[allow(clippy::too_many_arguments)]
    pub fn step(
        &mut self,
        grid: &Grid,
        z: &mut [f64],
        sea: &[bool],
        open: &[bool],
        supply: &[f64],
        cover: &[f64],
        mobility: &[f64],
        r: f64,
    ) -> f64 {
        let (nx, ny) = (grid.nx as i32, grid.ny as i32);
        let mut out: f64 = (0..grid.len()).filter(|&i| open[i]).map(|i| supply[i]).sum();

        self.cells.clear();
        for i in 0..grid.len() {
            if sea[i] && !open[i] {
                self.index[i] = self.cells.len() as u32;
                self.cells.push(i as u32);
            } else {
                self.index[i] = u32::MAX;
            }
        }
        let m = self.cells.len();
        self.rock_removed = 0.0;
        if m == 0 {
            return out;
        }
        let count = m.div_ceil(BLOCK);
        self.blocks.clear();
        self.blocks.extend((0..=count).map(|b| b * m / count));
        self.near.clear();
        self.near_cell.clear();
        self.base.clear();
        for &c in &self.cells {
            let c = c as usize;
            let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
            let (mut near, mut near_cell, mut base) = ([NONE; 4], [NONE; 4], [0.0; 4]);
            for (s, &(dx, dy)) in SIDES.iter().enumerate() {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    continue;
                }
                let j = (y * nx + x) as usize;
                near_cell[s] = j as u32;
                near[s] = self.index[j];
                if sea[j] {
                    base[s] = r * 0.5 * (mobility[c] + mobility[j]);
                }
            }
            self.near.push(near);
            self.near_cell.push(near_cell);
            self.base.push(base);
        }
        if r <= 0.0 {
            // No spreading: sediment stays where it arrives.
            for &c in &self.cells {
                z[c as usize] += supply[c as usize];
            }
            self.iterations = 0;
            self.passes = 0;
            return out;
        }

        // Start from the sea floor plus its supply, every cell free to send.
        self.x.clear();
        self.x.extend(self.cells.iter().map(|&c| z[c as usize] + supply[c as usize]));
        self.limiter.clear();
        self.limiter.resize(m, 1.0);
        self.order.clear();
        self.order.extend(0..m as u32);
        self.resize(m);
        self.iterations = 0;
        self.passes = 0;
        solve_pool().install(|| {
            for pass in 0..LIMITER_PASSES {
                self.passes += 1;
                self.link(z, open);
                self.solve(z, sea, supply);
                let excess = self.tighten(z, open, supply, cover);
                if pass + 1 == LIMITER_PASSES || excess <= SLACK {
                    break;
                }
            }
        });
        for (k, &c) in self.cells.iter().enumerate() {
            let c = c as usize;
            let floor = z[c] - cover[c];
            self.rock_removed += (floor - self.x[k]).max(0.0);
        }

        // What crossed into the open ocean: what was supplied less what the
        // sea floor kept. (The flux across the boundary links gives the same
        // to within the solver's tolerance; see `boundary_flux`.)
        let supplied: f64 = self.cells.iter().map(|&c| supply[c as usize]).sum();
        self.boundary_flux = self.flux_out(z, open);
        out += supplied - self.kept;
        for (k, &c) in self.cells.iter().enumerate() {
            z[c as usize] = self.x[k];
        }
        out
    }

    /// Conductance of each link from the current estimate: its base
    /// conductance times the limiter of whichever end is higher. A link down
    /// from the open ocean carries nothing.
    fn link(&mut self, z: &[f64], open: &[bool]) {
        self.links.clear();
        self.links.resize(self.cells.len(), [0.0; 4]);
        let (x, limiter, base, near, near_cell) = (&self.x, &self.limiter, &self.base, &self.near, &self.near_cell);
        self.links.par_iter_mut().enumerate().with_min_len(CHUNK).for_each(|(k, links)| {
            for s in 0..4 {
                if base[k][s] == 0.0 {
                    continue;
                }
                let l = near[k][s];
                if l == NONE {
                    let j = near_cell[k][s] as usize;
                    if open[j] && x[k] >= z[j] {
                        links[s] = base[k][s] * limiter[k];
                    }
                } else {
                    let l = l as usize;
                    // Ties go to the lower index, so both ends agree on
                    // which is higher and the matrix stays symmetric.
                    let upper = if x[k] > x[l] || (x[k] == x[l] && k < l) { k } else { l };
                    links[s] = base[k][s] * limiter[upper];
                }
            }
        });
    }

    /// Solve the implicit step with the current links, warm-started from the
    /// current estimate.
    fn solve(&mut self, z: &[f64], sea: &[bool], supply: &[f64]) {
        let m = self.cells.len();
        // Solve for the change: A d = supply + sum of links x (neighbour's
        // floor - own floor), so the tolerance is measured against what moves.
        self.diagonal.clear();
        self.diagonal.resize(m, 0.0);
        self.rhs.clear();
        self.rhs.resize(m, 0.0);
        let (cells, near_cell, links) = (&self.cells, &self.near_cell, &self.links);
        self.diagonal.par_iter_mut().zip(self.rhs.par_iter_mut()).enumerate().with_min_len(CHUNK).for_each(
            |(k, (diagonal, rhs))| {
                let c = cells[k] as usize;
                (*diagonal, *rhs) = (1.0, supply[c]);
                for s in 0..4 {
                    let j = near_cell[k][s];
                    if j != NONE && sea[j as usize] {
                        *diagonal += links[k][s];
                        *rhs += links[k][s] * (z[j as usize] - z[c]);
                    }
                }
            },
        );
        let target = TOLERANCE * TOLERANCE * dot(&self.rhs, &self.rhs);
        if target == 0.0 {
            // Nothing moves: no supply, and no link carries anything.
            self.x.par_iter_mut().zip(self.cells.par_iter()).with_min_len(CHUNK).for_each(|(x, &c)| *x = z[c as usize]);
            self.kept = 0.0;
            return;
        }
        self.factor();
        // Warm start from the current estimate, as a change.
        self.x.par_iter_mut().zip(self.cells.par_iter()).with_min_len(CHUNK).for_each(|(x, &c)| *x -= z[c as usize]);
        apply(&self.diagonal, &self.links, &self.near, &self.x, &mut self.product);
        self.residual.par_iter_mut().zip(self.rhs.par_iter().zip(self.product.par_iter())).with_min_len(CHUNK).for_each(
            |(r, (b, p))| *r = b - p,
        );
        let mut rz = precondition(&self.blocks, &self.pivots, &self.gains, &self.near, &self.residual, &mut self.preconditioned);
        self.direction.copy_from_slice(&self.preconditioned);
        let mut rr = dot(&self.residual, &self.residual);
        while rr > target && self.iterations < MAX_ITERATIONS {
            self.iterations += 1;
            let dad = apply(&self.diagonal, &self.links, &self.near, &self.direction, &mut self.product);
            let alpha = rz / dad;
            rr = chunked_sum(
                self.x
                    .par_chunks_mut(CHUNK)
                    .zip(self.residual.par_chunks_mut(CHUNK))
                    .zip(self.direction.par_chunks(CHUNK).zip(self.product.par_chunks(CHUNK)))
                    .map(|((x, r), (d, p))| {
                        let mut rr = 0.0;
                        for i in 0..x.len() {
                            x[i] += alpha * d[i];
                            r[i] -= alpha * p[i];
                            rr += r[i] * r[i];
                        }
                        rr
                    }),
            );
            let next = precondition(&self.blocks, &self.pivots, &self.gains, &self.near, &self.residual, &mut self.preconditioned);
            let beta = next / rz;
            rz = next;
            self.direction.par_iter_mut().zip(self.preconditioned.par_iter()).with_min_len(CHUNK).for_each(
                |(d, &z)| *d = z + beta * *d,
            );
        }
        self.kept = chunked_sum(self.x.par_chunks(CHUNK).map(|x| x.iter().sum::<f64>()));
        let cells = &self.cells;
        self.x.par_iter_mut().zip(cells.par_iter()).with_min_len(CHUNK).for_each(|(x, &c)| *x += z[c as usize]);
    }

    /// Tighten the limiter of every cell that sent out more than it had: its
    /// cover, its supply and what flowed into it. Cells are taken from the
    /// highest down, so each knows what its upslope neighbours may now send
    /// it, and a limit reaches the foot of a long slope in one sweep.
    /// Returns the most any cell sent beyond what it had, m.
    fn tighten(&mut self, z: &[f64], open: &[bool], supply: &[f64], cover: &[f64]) -> f64 {
        // Highest first, ties by index. The estimates move little from one
        // pass to the next, so the last pass's order is nearly sorted already,
        // which a stable sort runs through in about one sweep.
        let mut order = std::mem::take(&mut self.order);
        let x = &self.x;
        order.sort_by(|&a, &b| x[b as usize].total_cmp(&x[a as usize]).then(a.cmp(&b)));
        let mut worst: f64 = 0.0;
        for &k in &order {
            let k = k as usize;
            let c = self.cells[k] as usize;
            // What the cell would send if free, and what it receives.
            let (mut free, mut received) = (0.0, 0.0);
            for s in 0..4 {
                let base = self.base[k][s];
                if base == 0.0 {
                    continue;
                }
                match self.near[k][s] {
                    // The open ocean only takes.
                    NONE => {
                        let j = self.near_cell[k][s] as usize;
                        if open[j] {
                            free += base * (self.x[k] - z[j]).max(0.0);
                        }
                    }
                    l => {
                        // The link belongs to the higher cell; use its
                        // limiter as it now stands.
                        let l = l as usize;
                        let drop = self.x[k] - self.x[l];
                        if drop >= 0.0 {
                            free += base * drop;
                        } else {
                            received -= base * self.limiter[l] * drop;
                        }
                    }
                }
            }
            let had = cover[c].max(0.0) + supply[c] + received;
            let sent = self.limiter[k] * free;
            if sent <= had * (1.0 + 1.0e-9) + 1.0e-12 {
                continue;
            }
            worst = worst.max(sent - had);
            // Once limited, the cell will sit on its rock, above where this
            // estimate put it: it sends more down each link than it does now
            // and receives less. Set the limiter for that, not for the
            // estimate, or each pass undershoots the last.
            let floor = z[c] - cover[c].max(0.0);
            let (mut per_unit, mut received) = (0.0, 0.0);
            for s in 0..4 {
                let base = self.base[k][s];
                if base == 0.0 {
                    continue;
                }
                let below = match self.near[k][s] {
                    NONE => {
                        let j = self.near_cell[k][s] as usize;
                        if !open[j] {
                            continue;
                        }
                        z[j]
                    }
                    l => {
                        let l = l as usize;
                        if self.x[l] > floor {
                            received += base * self.limiter[l] * (self.x[l] - floor);
                            continue;
                        }
                        self.x[l]
                    }
                };
                per_unit += base * (floor - below);
            }
            let had = cover[c].max(0.0) + supply[c] + received;
            let fitted = if per_unit > 0.0 { had / per_unit } else { 0.0 };
            // Only ever tighter: where its rock would let it send more than
            // this estimate says, the cell is limited no further (a limit
            // above what it had would let it send more than its slope
            // allows, and one far above it would ruin the solve).
            self.limiter[k] = (self.limiter[k] * had / sent).min(fitted).min(self.limiter[k]);
        }
        self.order = order;
        worst
    }

    /// Incomplete-Cholesky pivots (zero fill-in) of each block of the
    /// current matrix, leaving out the links between blocks; each unknown's
    /// earlier neighbours are its west and north ones. Stored as
    /// reciprocals, so the sweeps multiply rather than divide.
    fn factor(&mut self) {
        let m = self.cells.len();
        self.pivots.clear();
        self.pivots.resize(m, 0.0);
        self.gains.clear();
        self.gains.resize(m, [0.0; 4]);
        let (diagonal, links, near) = (&self.diagonal, &self.links, &self.near);
        let pivots = split_blocks(&mut self.pivots, &self.blocks);
        let gains = split_blocks(&mut self.gains, &self.blocks);
        pivots.into_par_iter().zip(gains).for_each(|((start, pivots), (_, gains))| {
            let end = start + pivots.len();
            let inside = |l: u32| l != NONE && (start..end).contains(&(l as usize));
            for k in start..end {
                let mut pivot = diagonal[k];
                for side in [1, 3] {
                    let l = near[k][side];
                    if inside(l) {
                        let a = links[k][side];
                        pivot -= a * a * pivots[l as usize - start];
                    }
                }
                pivots[k - start] = 1.0 / pivot.max(1.0e-12 * diagonal[k]);
            }
            for k in start..end {
                let mut g = [0.0; 4];
                for s in 0..4 {
                    if inside(near[k][s]) {
                        g[s] = links[k][s] * pivots[k - start];
                    }
                }
                gains[k - start] = g;
            }
        });
    }

    /// Sediment carried across the links into the open ocean by the current
    /// estimate, summed over cells, m.
    fn flux_out(&self, z: &[f64], open: &[bool]) -> f64 {
        let mut out = 0.0;
        for k in 0..self.cells.len() {
            for s in 0..4 {
                let j = self.near_cell[k][s];
                if j != NONE && open[j as usize] {
                    out += self.links[k][s] * (self.x[k] - z[j as usize]);
                }
            }
        }
        out
    }

    fn resize(&mut self, m: usize) {
        for v in [&mut self.residual, &mut self.direction, &mut self.product, &mut self.preconditioned] {
            v.clear();
            v.resize(m, 0.0);
        }
    }

}

/// `out = A v` over the unknowns: the diagonal, minus each link's
/// conductance times the neighbouring unknown. Returns `v . A v`.
fn apply(diagonal: &[f64], links: &[[f64; 4]], near: &[[u32; 4]], v: &[f64], out: &mut [f64]) -> f64 {
    chunked_sum(out.par_chunks_mut(CHUNK).enumerate().map(|(chunk, out)| {
        let mut vav = 0.0;
        for (o, k) in out.iter_mut().zip(chunk * CHUNK..) {
            let mut sum = diagonal[k] * v[k];
            for s in 0..4 {
                let l = near[k][s];
                if l != NONE {
                    sum -= links[k][s] * v[l as usize];
                }
            }
            *o = sum;
            vav += v[k] * sum;
        }
        vav
    }))
}

/// `out = M⁻¹ r` with `M = (D + L) D⁻¹ (D + U)`, the incomplete-Cholesky
/// preconditioner, block by block, each by a forward and a backward sweep.
/// Unknowns are numbered in grid order, so a west neighbour that is an
/// unknown is the one just before (and an east one the one just after): the
/// sweeps carry it along rather than reading it back. Returns `r . out`.
fn precondition(blocks: &[usize], pivots: &[f64], gains: &[[f64; 4]], near: &[[u32; 4]], r: &[f64], out: &mut [f64]) -> f64 {
    chunked_sum(split_blocks(out, blocks).into_par_iter().map(|(start, out)| {
        let end = start + out.len();
        let inside = |l: u32| l != NONE && (start..end).contains(&(l as usize));
        let mut previous = 0.0;
        for k in start..end {
            debug_assert!(near[k][1] == NONE || near[k][1] as usize + 1 == k);
            // The off-diagonal entries are minus the links. A neighbour in
            // another block has no gain.
            let mut value = r[k] * pivots[k];
            let north = near[k][3];
            if inside(north) {
                value += gains[k][3] * out[north as usize - start];
            }
            value += gains[k][1] * previous;
            out[k - start] = value;
            previous = value;
        }
        let mut next = 0.0;
        let mut rz = 0.0;
        for k in (start..end).rev() {
            let mut value = out[k - start];
            let south = near[k][2];
            if inside(south) {
                value += gains[k][2] * out[south as usize - start];
            }
            value += gains[k][0] * next;
            out[k - start] = value;
            next = value;
            rz += r[k] * value;
        }
        rz
    }))
}

/// `v` cut at the block starts in `blocks`, each piece with its start.
fn split_blocks<'a, T>(v: &'a mut [T], blocks: &[usize]) -> Vec<(usize, &'a mut [T])> {
    let mut pieces = Vec::with_capacity(blocks.len());
    let mut rest = v;
    for w in blocks.windows(2) {
        let (piece, tail) = std::mem::take(&mut rest).split_at_mut(w[1] - w[0]);
        pieces.push((w[0], piece));
        rest = tail;
    }
    pieces
}

/// The sum of the pieces' sums, added in order whatever the cores.
fn chunked_sum(pieces: impl IndexedParallelIterator<Item = f64>) -> f64 {
    let mut sums = Vec::new();
    pieces.collect_into_vec(&mut sums);
    sums.iter().sum()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    chunked_sum(a.par_chunks(CHUNK).zip(b.par_chunks(CHUNK)).map(|(a, b)| a.iter().zip(b).map(|(x, y)| x * y).sum()))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cosine sea floor between walls is an eigenvector of the discrete
    /// Laplacian, so one implicit step scales it by exactly 1 / (1 + r L),
    /// where L = 2 (1 - cos(pi k / n)).
    #[test]
    fn a_cosine_sea_floor_decays_by_the_implicit_factor() {
        let grid = Grid::new(64, 8, 500.0);
        let n = grid.len();
        let sea = vec![true; n];
        let open = vec![false; n];
        let supply = vec![0.0; n];
        let mut marine = Marine::new(n);
        for (waves, r) in [(1usize, 0.5), (3, 40.0), (7, 400.0)] {
            let shape = |i: usize| {
                let x = (i % 64) as f64 + 0.5;
                (std::f64::consts::PI * waves as f64 * x / 64.0).cos()
            };
            let mut z: Vec<f64> = (0..n).map(|i| -200.0 + 30.0 * shape(i)).collect();
            let plenty = vec![1.0e6; n];
            let out = marine.step(&grid, &mut z, &sea, &open, &supply, &plenty, &vec![1.0; n], r);
            let eigen = 2.0 * (1.0 - (std::f64::consts::PI * waves as f64 / 64.0).cos());
            let factor = 1.0 / (1.0 + r * eigen);
            for i in 0..n {
                let want = -200.0 + 30.0 * factor * shape(i);
                assert!((z[i] - want).abs() < 1.0e-8, "{waves} waves, r {r}, cell {i}: {} vs {want}", z[i]);
            }
            // Nothing leaves a sea with no open ocean (to within the solve).
            assert!(out.abs() < 1.0e-9, "{waves} waves: {out} left a closed sea");
        }
    }

    /// Sediment supplied near a coast spreads offshore; what the sea floor
    /// gains plus what reaches the open ocean is exactly what was supplied.
    #[test]
    fn supply_is_shared_between_the_sea_floor_and_the_open_ocean() {
        let grid = Grid::new(40, 30, 400.0);
        let n = grid.len();
        // Land in the west, a flat sea floor 50 m down, open ocean on the
        // east edge, and an island.
        let land = |i: usize| i % 40 < 8 || ((i % 40) as i64 - 25).pow(2) + ((i / 40) as i64 - 15).pow(2) < 9;
        let sea: Vec<bool> = (0..n).map(|i| !land(i)).collect();
        let open: Vec<bool> = (0..n).map(|i| i % 40 == 39).collect();
        let mut z: Vec<f64> = (0..n).map(|i| if land(i) { 50.0 } else { -50.0 }).collect();
        let mut supply = vec![0.0; n];
        for y in 10..20 {
            supply[y * 40 + 8] = 300.0; // river mouths along the coast
        }
        let before = z.clone();
        let mut marine = Marine::new(n);
        let bare = vec![0.0; n];
        let out = marine.step(&grid, &mut z, &sea, &open, &supply, &bare, &vec![1.0; n], 25.0);

        let gained: f64 = (0..n).filter(|&i| sea[i] && !open[i]).map(|i| z[i] - before[i]).sum();
        let supplied: f64 = supply.iter().sum();
        assert!(out > 0.0 && out < supplied);
        assert!(((gained + out) / supplied - 1.0).abs() < 1.0e-10, "gained {gained} + out {out} vs {supplied}");
        // What the bookkeeping says left is what actually crossed the links.
        assert!((marine.boundary_flux / out - 1.0).abs() < 1.0e-6, "{} vs {out}", marine.boundary_flux);
        for i in 0..n {
            if !sea[i] || open[i] {
                assert_eq!(z[i], before[i], "land and open ocean keep their floor");
            }
        }
        // Spread well away from the mouths, deepest change nearest them.
        assert!(z[15 * 40 + 9] - before[15 * 40 + 9] > z[15 * 40 + 20] - before[15 * 40 + 20]);
        assert!(z[15 * 40 + 20] > before[15 * 40 + 20]);
    }

    /// Feed 150 m a step to the river mouth of each row of a strip over a
    /// floor 400 m down, for 300 steps of 50 kyr (about 1.2 m³/yr per metre
    /// of coast), and return the middle row and where its shore ended up.
    fn build_delta(wave_depth: f64) -> (Vec<f64>, usize) {
        let (w, h) = (160, 3);
        let dx = 400.0;
        let grid = Grid::new(w, h, dx);
        let n = grid.len();
        // Open ocean at the far end. The coast starts at the first column
        // and moves out as the delta builds land.
        let open: Vec<bool> = (0..n).map(|i| i % w == w - 1).collect();
        let mut z: Vec<f64> = (0..n).map(|i| if i % w == 0 { 10.0 } else { -400.0 }).collect();
        let floor = z.clone();
        let r = 300.0 * 50_000.0 / (dx * dx);
        let mut marine = Marine::new(n);
        let (mut supplied, mut out) = (0.0, 0.0);
        for _ in 0..300 {
            // As in the model: what stands above the sea is land, and the
            // river delivers to the first sea cell of each row.
            let sea: Vec<bool> = (0..n).map(|i| z[i] < 0.0).collect();
            let mut supply = vec![0.0; n];
            for y in 0..h {
                let mouth = (0..w).map(|x| y * w + x).find(|&i| sea[i]).unwrap();
                supply[mouth] = 150.0;
            }
            let cover: Vec<f64> = (0..n).map(|i| z[i] - floor[i]).collect();
            let mobility: Vec<f64> = z.iter().map(|&z| mobility(-z, wave_depth)).collect();
            out += marine.step(&grid, &mut z, &sea, &open, &supply, &cover, &mobility, r);
            supplied += supply.iter().sum::<f64>();
            assert!(marine.rock_removed < 1.0e-6, "rock removed: {}", marine.rock_removed);
        }
        let gained: f64 = (0..n).filter(|&i| !open[i]).map(|i| z[i] - floor[i]).sum();
        assert!(((gained + out) / supplied - 1.0).abs() < 1.0e-9, "conserved: {gained} + {out} vs {supplied}");
        let row: Vec<f64> = (0..w - 1).map(|x| z[w + x]).collect();
        let shore = row.iter().position(|&z| z < 0.0).unwrap();
        (row, shore)
    }

    /// Sediment fed to a coast builds a clinoform when wave stirring dies
    /// away with depth: a gentle shoreface and shelf, rolling over into a
    /// slope that is steepest well below wave base. Spreading at the same
    /// rate at every depth gives instead a profile steepest at the shore.
    #[test]
    fn a_delta_rolls_over_into_a_steeper_slope_below_wave_base() {
        let wave_depth = 100.0;
        let steepest = |row: &[f64], shore: usize| {
            let slope = |x: usize| (row[x] - row[x + 1]) / 400.0;
            let front = (shore..row.len() - 1).max_by(|&a, &b| slope(a).total_cmp(&slope(b))).unwrap();
            (front, slope(front), slope(shore))
        };
        let (row, shore) = build_delta(wave_depth);
        let (front, slope, at_shore) = steepest(&row, shore);
        assert!(shore > 10, "the delta should build land: shore at {shore}");
        assert!(-row[front] > 1.5 * wave_depth, "steepest at {} m: {row:?}", row[front]);
        assert!(slope > 2.0 * at_shore, "slope {slope} vs {at_shore} at the shore: {row:?}");

        let (row, shore) = build_delta(f64::INFINITY);
        let (front, _, _) = steepest(&row, shore);
        assert!(front <= shore + 1, "with even spreading the shore is steepest: {front} vs {shore}");
    }

    /// Marine diffusion moves sediment, not rock: a bare sloping sea floor
    /// stays put, and a thin cover on it slides downslope without the rock
    /// beneath being worn away (beyond a sliver the limiter leaves).
    #[test]
    fn bare_rock_is_not_worn_away() {
        let grid = Grid::new(40, 10, 400.0);
        let n = grid.len();
        let sea = vec![true; n];
        let open: Vec<bool> = (0..n).map(|i| i % 40 == 39).collect();
        let floor: Vec<f64> = (0..n).map(|i| -20.0 * (i % 40) as f64).collect();
        let supply = vec![0.0; n];
        let mut marine = Marine::new(n);

        let mut z = floor.clone();
        let out = marine.step(&grid, &mut z, &sea, &open, &supply, &vec![0.0; n], &vec![1.0; n], 100.0);
        assert_eq!(out, 0.0);
        let limited = |marine: &Marine| marine.limiter.iter().all(|l| (0.0..=1.0).contains(l));
        assert!(limited(&marine), "a limiter outside 0 to 1: {:?}", marine.limiter);
        for i in 0..n {
            assert!((z[i] - floor[i]).abs() < 1.0e-9, "bare rock moved at cell {i}");
        }

        // Five metres of sediment over the whole slope.
        let cover = vec![5.0; n];
        let mut z: Vec<f64> = floor.iter().map(|f| f + 5.0).collect();
        let before = z.clone();
        let out = marine.step(&grid, &mut z, &sea, &open, &supply, &cover, &vec![1.0; n], 100.0);
        assert!(limited(&marine), "a limiter outside 0 to 1: {:?}", marine.limiter);
        let change: f64 = (0..n).filter(|&i| !open[i]).map(|i| z[i] - before[i]).sum();
        assert!(out > 0.0, "sediment should reach the open ocean");
        assert!((change + out).abs() < 1.0e-8 * out, "conserved: change {change}, out {out}");
        let worst = (0..n).filter(|&i| !open[i]).map(|i| floor[i] - z[i]).fold(0.0, f64::max);
        assert!(worst < 0.5, "rock worn {worst} m below the sediment");
        assert!(marine.rock_removed < 0.05 * 5.0 * n as f64, "rock removed: {}", marine.rock_removed);
    }

    /// Each link's conductance is the same seen from either end, also where
    /// the two estimates are exactly level: a tie once let each end take
    /// itself for the higher, which broke the symmetry the solve needs.
    #[test]
    fn links_are_the_same_from_either_end() {
        let grid = Grid::new(12, 6, 400.0);
        let n = grid.len();
        let sea = vec![true; n];
        let open: Vec<bool> = (0..n).map(|i| i % 12 == 11).collect();
        // Terraces three cells wide, stepping down to the open ocean.
        let terrace = |c: usize| -50.0 - 10.0 * ((c % 12) / 3) as f64;
        let mut z: Vec<f64> = (0..n).map(terrace).collect();
        let mut marine = Marine::new(n);
        marine.step(&grid, &mut z, &sea, &open, &vec![0.0; n], &vec![1.0; n], &vec![1.0; n], 50.0);
        // Level estimates across each terrace, limiters varying cell by cell.
        let m = marine.cells.len();
        marine.x = (0..m).map(|k| terrace(marine.cells[k] as usize)).collect();
        marine.limiter = (0..m).map(|k| 0.1 + 0.2 * (k % 5) as f64).collect();
        let z: Vec<f64> = (0..n).map(terrace).collect();
        marine.link(&z, &open);
        for k in 0..m {
            for s in 0..4 {
                let l = marine.near[k][s];
                if l != NONE {
                    let (here, there) = (marine.links[k][s], marine.links[l as usize][s ^ 1]);
                    assert_eq!(here, there, "link {k}-{l}: {here} one way, {there} the other");
                }
            }
        }
    }
}
