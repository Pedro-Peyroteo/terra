//! The landscape model: state, parameters and the time step.

use crate::flow::Flow;
use crate::strat::{Cover, Stratigraphy};
use crate::{Grid, A0};

/// Elevation of the sea, m. Base-level cells at or below it never move.
pub const SEA_LEVEL: f64 = 0.0;

/// Cover thinner than this is treated as a veneer when reporting which
/// material is at the surface; the bedrock beneath shows through.
pub const VISIBLE_COVER: f64 = 1.0;

/// Most beds and layers a river may cut through at one cell in one step.
const MAX_BED_PASSES: usize = 8;

/// The sediment solver stops when no cell moved more than this between two
/// sweeps (metres), or after `MAX_SEDIMENT_PASSES` sweeps.
const SEDIMENT_TOLERANCE: f64 = 1.0e-4;
const MAX_SEDIMENT_PASSES: usize = 60;

/// Process parameters. All may be changed between steps.
#[derive(Clone, Debug, PartialEq)]
pub struct Params {
    /// Time step in years.
    pub dt: f64,
    /// Drainage-area exponent of the stream-power law.
    pub m: f64,
    /// Slope exponent of the stream-power law.
    pub n: f64,
    /// Multiplier applied to every layer's erodibility.
    pub k_scale: f64,
    /// Hillslope diffusivity in square metres per year.
    pub diffusivity: f64,
    /// Rock uplift rate in m/yr where the uplift pattern equals 1.
    pub uplift_rate: f64,
    /// Effective runoff multiplier on drainage area (1 = reference climate).
    pub runoff: f64,
    /// Isostatic compensation, 0 to 1: the fraction of the mean eroded
    /// thickness that is restored by uniform rock uplift, as if the region
    /// floated on the mantle as one rigid plate. Crust over mantle gives about
    /// 0.8 (density ratio 2700/3300); 0 turns rebound off.
    pub isostasy: f64,
    /// Rate at which inland base-level cells are lowered, m/yr: the assumed
    /// erosion rate of the continental interior beyond the map edge.
    pub inland_lowering: f64,
    /// Deposition coefficient `G` of the erosion-deposition river model
    /// (dimensionless). 0 means rivers never deposit (detachment-limited);
    /// around 1 is typical; larger values approach transport-limited rivers.
    pub deposition: f64,
}

impl Default for Params {
    fn default() -> Self {
        Self {
            dt: 10_000.0,
            m: 0.5,
            n: 1.0,
            k_scale: 1.0,
            diffusivity: 0.01,
            uplift_rate: 0.0,
            runoff: 1.0,
            isostasy: 0.0,
            inland_lowering: 0.0,
            deposition: 0.0,
        }
    }
}

/// Summary numbers for display.
#[derive(Clone, Copy, Debug, Default)]
pub struct Stats {
    pub min_elevation: f64,
    pub max_elevation: f64,
    pub mean_elevation: f64,
    /// Mean surface lowering rate relative to the rock, m/yr.
    pub mean_erosion_rate: f64,
    /// Fraction of cells under lakes (unfilled depressions).
    pub lake_fraction: f64,
    /// Mean thickness of deposited cover, m.
    pub mean_cover: f64,
    /// Sediment leaving the map through its outlets, cubic metres per year.
    pub sediment_export: f64,
    /// Sweeps the sediment solver needed in the last step.
    pub solver_passes: usize,
}

#[derive(Clone, Copy, PartialEq)]
enum NodeKind {
    /// An outlet: its elevation is not the river solver's to change.
    Fixed,
    /// Under standing water.
    Lake,
    River,
}

/// One cell as the river solver sees it.
#[derive(Clone, Copy)]
struct RiverNode {
    /// Place of the receiver in the drainage order (its own, for an outlet).
    receiver: u32,
    kind: NodeKind,
    /// Surface after uplift, before this step's erosion, m.
    top: f64,
    /// Current estimate of the new surface, m.
    z: f64,
    /// Net lowering summed over the cells upstream, m.
    inflow: f64,
    /// Lake: depth of water that sediment can fill. River: thickness of the
    /// unit at the top of the column. Metres.
    cap: f64,
    /// Erodibility of the top unit times stream power.
    rate: f64,
    /// Thickness and rate of the unit beneath the top one. Thin veneers of
    /// sediment over rock are common, and this lets the solver handle them
    /// without visiting the column.
    cap_below: f64,
    rate_below: f64,
    /// Deposition coefficient times cell area over drainage area.
    gain: f64,
    /// Distance to the receiver, m.
    len: f64,
}

pub struct Model {
    pub grid: Grid,
    pub params: Params,
    pub strat: Stratigraphy,
    /// Elapsed model time in years.
    pub time: f64,

    /// Surface elevation, m.
    pub z: Vec<f64>,
    /// Cumulative rock uplift, m. `z - cover - rock_uplift` is the bedrock
    /// surface's position in the rock frame, which selects the bedrock layer.
    pub rock_uplift: Vec<f64>,
    /// Beds deposited on top of the bedrock during the run.
    pub cover: Cover,
    /// Dimensionless uplift pattern, scaled by `params.uplift_rate`.
    pub uplift_pattern: Vec<f64>,
    /// Cells held at fixed elevation; the drainage network ends here.
    pub base_level: Vec<bool>,

    /// Material at the surface of each cell (index into `strat.materials`).
    pub material: Vec<u8>,
    /// Erosion rate over the last step, m/yr (negative where the surface was
    /// built up by hillslope deposition).
    pub erosion_rate: Vec<f64>,
    /// Flow routing from the last step.
    pub flow: Flow,
    /// Rock uplift rate from isostatic rebound, m/yr, set by the erosion of
    /// the previous step.
    pub rebound_rate: f64,
    /// Sediment carried out of each cell by rivers over the last step, cubic
    /// metres per year. At an outlet this is what leaves the map.
    pub sediment_flux: Vec<f64>,
    /// Sweeps the sediment solver needed in the last step.
    pub solver_passes: usize,

    /// Surface after uplift, before this step's erosion.
    scratch: Vec<f64>,
    before_creep: Vec<f64>,
    /// Stream power per unit erodibility and slope, per cell.
    power: Vec<f64>,
    /// Each cell's place in the drainage order.
    position: Vec<u32>,
    /// The cells in drainage order, as the river solver sees them.
    nodes: Vec<RiverNode>,
    /// Net lowering summed over each cell's upstream cells, m.
    inflow: Vec<f64>,
}

impl Model {
    /// Build a model from an initial surface. `base_level` cells keep their
    /// initial elevation for the whole run.
    pub fn new(
        grid: Grid,
        z: Vec<f64>,
        base_level: Vec<bool>,
        uplift_pattern: Vec<f64>,
        strat: Stratigraphy,
        params: Params,
    ) -> Self {
        let n = grid.len();
        assert_eq!(z.len(), n);
        assert_eq!(base_level.len(), n);
        assert_eq!(uplift_pattern.len(), n);
        let mut model = Self {
            grid,
            params,
            strat,
            time: 0.0,
            z,
            rock_uplift: vec![0.0; n],
            cover: Cover::new(n),
            uplift_pattern,
            base_level,
            material: vec![0; n],
            erosion_rate: vec![0.0; n],
            flow: Flow::new(n),
            rebound_rate: 0.0,
            sediment_flux: vec![0.0; n],
            solver_passes: 0,
            scratch: vec![0.0; n],
            before_creep: vec![0.0; n],
            power: vec![0.0; n],
            position: vec![0; n],
            nodes: Vec::with_capacity(n),
            inflow: vec![0.0; n],
        };
        model.update_surface();
        model.flow.route(&model.grid, &model.z, &model.base_level, model.params.runoff);
        model
    }

    /// Fill every closed depression to its spill level with sediment, as an
    /// old land surface with integrated drainage would have done long ago.
    pub fn fill_depressions(&mut self) {
        self.flow.route(&self.grid, &self.z, &self.base_level, self.params.runoff);
        for i in 0..self.z.len() {
            let depth = self.flow.filled[i] - self.z[i];
            if depth > 0.0 && !self.base_level[i] {
                self.cover.deposit(i, self.strat.sediment, depth);
                self.z[i] = self.flow.filled[i];
            }
        }
        self.update_surface();
        self.flow.route(&self.grid, &self.z, &self.base_level, self.params.runoff);
    }

    /// Advance the model by `params.dt` years.
    pub fn step(&mut self) {
        let dt = self.params.dt;
        let n_cells = self.grid.len();

        // Rock uplift. The rock frame rises everywhere; base-level cells stay
        // put, which means rock passes up through them and is removed.
        for i in 0..n_cells {
            let du = self.uplift_at(i) * dt;
            self.rock_uplift[i] += du;
            if !self.base_level[i] {
                self.z[i] += du;
            } else {
                self.z[i] = (self.z[i] + self.outlet_rise(i) * dt).max(SEA_LEVEL);
            }
            self.scratch[i] = self.z[i];
        }

        self.flow.route(&self.grid, &self.z, &self.base_level, self.params.runoff);
        self.rivers(dt);
        self.before_creep.copy_from_slice(&self.z);
        diffuse(
            &self.grid,
            &mut self.z,
            &self.base_level,
            self.params.diffusivity,
            dt,
            &mut self.erosion_rate, // reused as scratch; overwritten below
        );
        // Creep strips material where the surface fell and lays it down as
        // sediment where the surface rose.
        for i in 0..n_cells {
            let change = self.z[i] - self.before_creep[i];
            if change > 0.0 {
                self.cover.deposit(i, self.strat.sediment, change);
            } else if change < 0.0 {
                self.cover.erode(i, -change);
            }
        }

        // Rebound responds to erosion of the land itself, not to the rock
        // carried out through the fixed boundary cells.
        let (mut eroded, mut land) = (0.0, 0usize);
        for i in 0..n_cells {
            self.erosion_rate[i] = if self.base_level[i] {
                // Rock rising faster than the outlet itself is removed there.
                self.uplift_at(i) - self.outlet_rise(i)
            } else {
                let rate = (self.scratch[i] - self.z[i]) / dt;
                eroded += rate;
                land += 1;
                rate
            };
        }
        self.rebound_rate =
            self.params.isostasy.clamp(0.0, 1.0) * (eroded / land.max(1) as f64).max(0.0);
        self.update_surface();
        self.time += dt;
    }

    /// Rate at which a base-level cell's elevation changes, m/yr. The sea
    /// stays put. An inland outlet stands for the continental interior beyond
    /// the map: it floats on the same plate, so it rises with rebound, and it
    /// wears down at the prescribed interior rate.
    #[inline]
    fn outlet_rise(&self, i: usize) -> f64 {
        if self.z[i] > SEA_LEVEL {
            self.rebound_rate - self.params.inland_lowering
        } else {
            0.0
        }
    }

    /// Total rock uplift rate at a cell, m/yr: tectonic plus isostatic.
    #[inline]
    fn uplift_at(&self, i: usize) -> f64 {
        self.uplift_pattern[i] * self.params.uplift_rate + self.rebound_rate
    }

    /// River erosion and deposition (Davy & Lague 2009, in the implicit form
    /// of Yuan et al. 2019):
    ///
    /// ```text
    /// dz/dt = U - K (A/A0)^m S^n + G Qs / A
    /// ```
    ///
    /// where `Qs` is the sediment flux arriving from upstream, itself the sum
    /// of everything eroded up there minus everything laid back down. Each
    /// cell's new elevation depends on its receiver's (solved from the outlets
    /// upstream) and on the sediment coming down to it (summed from the
    /// headwaters downstream), so the two sweeps are repeated until the
    /// surface stops changing. With `G = 0` one sweep is exact and sediment
    /// leaves the model as soon as it is eroded.
    fn rivers(&mut self, dt: f64) {
        let Params { m, k_scale, deposition, .. } = self.params;
        let cells = self.z.len();
        let cell_area = self.grid.dx * self.grid.dx;
        let transport = deposition > 0.0;

        // Lay the cells out in drainage order, each with everything a sweep
        // needs, so the sweeps run through memory in sequence. Most cells
        // never cut through the unit at the top of their column in a step;
        // its rate and thickness are enough to tell, and to skip the walk.
        let Grid { nx, dx, .. } = self.grid;
        let n = self.params.n;
        let count = self.flow.stack.len();
        for k in 0..count {
            self.position[self.flow.stack[k] as usize] = k as u32;
        }
        self.nodes.clear();
        for k in 0..count {
            let i = self.flow.stack[k] as usize;
            let r = self.flow.receiver[i] as usize;
            let top = self.scratch[i];
            self.power[i] = k_scale * (self.flow.area[i] / A0).powf(m);
            let mut node = RiverNode {
                receiver: self.position[r],
                kind: NodeKind::Fixed,
                top,
                z: top,
                inflow: 0.0,
                cap: 0.0,
                rate: 0.0,
                cap_below: 0.0,
                rate_below: 0.0,
                gain: 0.0,
                len: self.flow.dist[i],
            };
            if r != i && !self.base_level[i] {
                if self.flow.lake[i] {
                    node.kind = NodeKind::Lake;
                    node.cap = self.flow.filled[i] - top;
                } else {
                    // The top two units of the column: beds first, then the
                    // bedrock layer at the rock surface and the one under it.
                    let beds = self.cover.beds(i);
                    let (x, y) = ((i % nx) as f64 * dx, (i / nx) as f64 * dx);
                    let rock_h = top - self.cover.total(i) - self.rock_uplift[i];
                    let layer = self.strat.layer_at(rock_h, x, y);
                    let rock = |layer: usize, from: f64| {
                        let base = self.strat.layer_base(layer, x, y);
                        (self.strat.layers[layer].material, (from - base).max(0.0))
                    };
                    let below = |layer: usize| {
                        if layer + 1 < self.strat.layers.len() {
                            rock(layer + 1, self.strat.layer_base(layer, x, y))
                        } else {
                            (self.strat.layers[layer].material, f64::INFINITY)
                        }
                    };
                    let (first, second) = match beds.len() {
                        0 => (rock(layer, rock_h), below(layer)),
                        1 => ((beds[0].material, beds[0].thickness), rock(layer, rock_h)),
                        len => (
                            (beds[len - 1].material, beds[len - 1].thickness),
                            (beds[len - 2].material, beds[len - 2].thickness),
                        ),
                    };
                    let rate = |material: u8| {
                        self.strat.materials[material as usize].erodibility * self.power[i]
                    };
                    node.kind = NodeKind::River;
                    (node.cap, node.rate) = (first.1, rate(first.0));
                    (node.cap_below, node.rate_below) = (second.1, rate(second.0));
                    node.gain = deposition * cell_area / self.flow.area[i];
                }
            }
            self.nodes.push(node);
        }

        self.solver_passes = 0;
        for pass in 0..MAX_SEDIMENT_PASSES {
            self.solver_passes += 1;
            let mut worst: f64 = 0.0;
            // Outlets upstream: each cell sees its receiver's new elevation
            // and the sediment that reached it in the previous sweep.
            for k in 0..count {
                let node = self.nodes[k];
                let arriving = node.inflow.max(0.0);
                let z_new = match node.kind {
                    NodeKind::Fixed => continue,
                    // Standing water: no incision, and arriving sediment
                    // settles until the lake is full.
                    NodeKind::Lake => node.top + arriving.min(node.cap),
                    // Yuan et al.'s update, rearranged: deposition raises the
                    // level the river starts cutting from and slows the cut.
                    NodeKind::River => {
                        let start = node.top + node.gain * arriving / (1.0 + node.gain);
                        let time = dt / (1.0 + node.gain);
                        let z_r = self.nodes[node.receiver as usize].z;
                        // Time the implicit update needs to cut from `from`
                        // down to `base` at a given rate (see `cut_column`).
                        let time_to = |from: f64, base: f64, rate: f64| {
                            if base > z_r && rate > 0.0 {
                                (from - base) / (rate * slope_power((base - z_r) / node.len, n))
                            } else {
                                f64::INFINITY
                            }
                        };
                        let base = node.top - node.cap;
                        let base_below = base - node.cap_below;
                        if start <= z_r {
                            // An adverse slope: nothing is eroded.
                            start
                        } else {
                            let first = time_to(start, base, node.rate);
                            if first >= time {
                                // The top unit outlasts the step.
                                solve_incision(start, z_r, node.rate * time, node.len, n)
                            } else if time_to(base, base_below, node.rate_below) >= time - first {
                                // So does the one beneath it.
                                let rest = node.rate_below * (time - first);
                                solve_incision(base, z_r, rest, node.len, n)
                            } else {
                                let i = self.flow.stack[k] as usize;
                                self.cut_column(i, node.top, start, z_r, time)
                            }
                        }
                    }
                };
                worst = worst.max((z_new - node.z).abs());
                self.nodes[k].z = z_new;
            }

            // Headwaters downstream: pass each cell's net lowering, plus what
            // it received, on to its receiver.
            for node in &mut self.nodes {
                node.inflow = 0.0;
            }
            for k in (0..count).rev() {
                let node = self.nodes[k];
                let r = node.receiver as usize;
                if r != k {
                    self.nodes[r].inflow += node.inflow + node.top - node.z;
                }
            }
            if !transport || (pass > 0 && worst < SEDIMENT_TOLERANCE) {
                break;
            }
        }
        for k in 0..count {
            let i = self.flow.stack[k] as usize;
            self.z[i] = self.nodes[k].z;
            self.inflow[i] = self.nodes[k].inflow;
        }

        // Record the outcome in the columns: net deposition becomes a bed of
        // sediment, net erosion comes off the top.
        for i in 0..cells {
            let lowering = self.scratch[i] - self.z[i];
            self.sediment_flux[i] = (self.inflow[i] + lowering).max(0.0) * cell_area / dt;
            if self.base_level[i] {
                continue;
            }
            if lowering < 0.0 {
                self.cover.deposit(i, self.strat.sediment, -lowering);
            } else if lowering > 0.0 {
                self.cover.erode(i, lowering);
            }
        }
    }

    /// New elevation of cell `i` after a river has cut for `time` years,
    /// starting from elevation `start`, toward a receiver at `z_r`. The cell's
    /// column has its top at `top`; `start` is higher when sediment arrived.
    ///
    /// The river works down through the column. For each bed or layer it asks
    /// how long the implicit scheme needs to reach the bed's base; if that is
    /// within the time left it moves on to what lies beneath, otherwise it
    /// spends the remaining time in this material.
    fn cut_column(&self, i: usize, top: f64, start: f64, z_r: f64, time: f64) -> f64 {
        if start <= z_r {
            // An adverse slope: nothing is eroded.
            return start;
        }
        let n = self.params.n;
        let Grid { nx, dx, .. } = self.grid;
        let (x, y) = ((i % nx) as f64 * dx, (i / nx) as f64 * dx);
        let power = self.power[i];
        let len = self.flow.dist[i];

        let beds = self.cover.beds(i);
        let mut bed = beds.len();
        let mut rock_h = top - self.cover.total(i) - self.rock_uplift[i];
        let mut layer = self.strat.layer_at(rock_h, x, y);
        let mut z = start;
        let mut bed_top = top;
        let mut time_left = time;
        for pass in 0..MAX_BED_PASSES {
            let (material, thickness) = if bed > 0 {
                (beds[bed - 1].material, beds[bed - 1].thickness)
            } else {
                let base = self.strat.layer_base(layer, x, y);
                (self.strat.layers[layer].material, (rock_h - base).max(0.0))
            };
            let rate = self.strat.materials[material as usize].erodibility * power;
            let bed_base = bed_top - thickness;
            // Inverting the implicit update: time to cut from z to bed_base.
            let time_to_cut = if bed_base > z_r && rate > 0.0 {
                (z - bed_base) / (rate * slope_power((bed_base - z_r) / len, n))
            } else {
                f64::INFINITY
            };
            if time_to_cut >= time_left || pass + 1 == MAX_BED_PASSES {
                return solve_incision(z, z_r, rate * time_left, len, n);
            }
            time_left -= time_to_cut;
            z = bed_base;
            bed_top = bed_base;
            if bed > 0 {
                bed -= 1;
            } else {
                rock_h -= thickness;
                layer += 1;
            }
        }
        z
    }

    /// Record which material is at the surface of each cell.
    fn update_surface(&mut self) {
        let Grid { nx, dx, .. } = self.grid;
        for i in 0..self.z.len() {
            let cover = self.cover.total(i);
            self.material[i] = match self.cover.beds(i).last() {
                Some(top) if cover > VISIBLE_COVER => top.material,
                _ => {
                    let (x, y) = ((i % nx) as f64 * dx, (i / nx) as f64 * dx);
                    self.strat.material_at(self.z[i] - cover - self.rock_uplift[i], x, y)
                }
            };
        }
    }

    /// Elevation of the bedrock surface in the rock frame, m. It can only
    /// fall: deposition adds cover, never bedrock.
    pub fn bedrock_height(&self, i: usize) -> f64 {
        self.z[i] - self.cover.total(i) - self.rock_uplift[i]
    }

    pub fn stats(&self) -> Stats {
        let n = self.z.len() as f64;
        let mut s = Stats {
            min_elevation: f64::INFINITY,
            max_elevation: f64::NEG_INFINITY,
            ..Stats::default()
        };
        let mut lakes = 0usize;
        for i in 0..self.z.len() {
            let z = self.z[i];
            s.min_elevation = s.min_elevation.min(z);
            s.max_elevation = s.max_elevation.max(z);
            s.mean_elevation += z / n;
            s.mean_erosion_rate += self.erosion_rate[i] / n;
            lakes += self.flow.lake[i] as usize;
            s.mean_cover += self.cover.total(i) / n;
            if self.flow.outlet[i] {
                s.sediment_export += self.sediment_flux[i];
            }
        }
        s.lake_fraction = lakes as f64 / n;
        s.solver_passes = self.solver_passes;
        s
    }
}

/// `slope^n`, skipping the power function in the common linear case.
#[inline]
fn slope_power(slope: f64, n: f64) -> f64 {
    if (n - 1.0).abs() < 1.0e-9 {
        slope
    } else {
        slope.powf(n)
    }
}

/// Solve `z - z_old + f ((z - z_r) / len)^n = 0` for the new elevation `z` in
/// `(z_r, z_old]`: in closed form when `n = 1`, otherwise by Newton's method,
/// stepping halfway to the receiver whenever an iterate would undershoot it.
fn solve_incision(z_old: f64, z_r: f64, f: f64, len: f64, n: f64) -> f64 {
    if (n - 1.0).abs() < 1.0e-9 {
        let c = f / len;
        return (z_old + c * z_r) / (1.0 + c);
    }
    let mut z = z_old;
    for _ in 0..50 {
        let s = ((z - z_r) / len).max(0.0);
        let g = z - z_old + f * s.powf(n);
        let dg = 1.0 + f * n / len * s.powf(n - 1.0);
        let mut next = z - g / dg;
        if next <= z_r {
            next = z_r + 0.5 * (z - z_r);
        }
        let done = (next - z).abs() < 1.0e-9;
        z = next;
        if done {
            break;
        }
    }
    z
}

/// Linear hillslope diffusion, explicit with sub-steps for stability. Grid
/// edges are no-flux; base-level cells are held fixed.
pub fn diffuse(
    grid: &Grid,
    z: &mut [f64],
    fixed: &[bool],
    diffusivity: f64,
    dt: f64,
    scratch: &mut [f64],
) {
    if diffusivity <= 0.0 {
        return;
    }
    let (nx, ny) = (grid.nx, grid.ny);
    let total = diffusivity * dt / (grid.dx * grid.dx);
    let substeps = (total / 0.2).ceil().max(1.0);
    let r = total / substeps;
    for _ in 0..substeps as usize {
        scratch.copy_from_slice(z);
        for y in 0..ny {
            let row = y * nx;
            let up = if y > 0 { row - nx } else { row };
            let down = if y + 1 < ny { row + nx } else { row };
            for x in 0..nx {
                let i = row + x;
                if fixed[i] {
                    continue;
                }
                let c = scratch[i];
                let w = scratch[if x > 0 { i - 1 } else { i }];
                let e = scratch[if x + 1 < nx { i + 1 } else { i }];
                z[i] = c + r * (w + e + scratch[up + x] + scratch[down + x] - 4.0 * c);
            }
        }
    }
}
