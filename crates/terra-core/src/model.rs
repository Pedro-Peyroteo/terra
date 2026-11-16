//! The landscape model: state, parameters and the time step.

use crate::flow::Flow;
use crate::strat::Stratigraphy;
use crate::{Grid, A0};

/// Elevation of the sea, m. Base-level cells at or below it never move.
pub const SEA_LEVEL: f64 = 0.0;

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
    /// Hillslope diffusivity in mÃƒâ€šÃ‚Â²/yr.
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
}

pub struct Model {
    pub grid: Grid,
    pub params: Params,
    pub strat: Stratigraphy,
    /// Elapsed model time in years.
    pub time: f64,

    /// Surface elevation, m.
    pub z: Vec<f64>,
    /// Cumulative rock uplift, m. `z - rock_uplift` is the surface's position
    /// in the rock frame, which selects the exposed layer.
    pub rock_uplift: Vec<f64>,
    /// Dimensionless uplift pattern, scaled by `params.uplift_rate`.
    pub uplift_pattern: Vec<f64>,
    /// Cells held at fixed elevation; the drainage network ends here.
    pub base_level: Vec<bool>,

    /// Layer exposed at each cell (index into `strat.layers`).
    pub layer: Vec<u8>,
    /// Erosion rate over the last step, m/yr (negative where the surface was
    /// built up by hillslope deposition).
    pub erosion_rate: Vec<f64>,
    /// Flow routing from the last step.
    pub flow: Flow,
    /// Rock uplift rate from isostatic rebound, m/yr, set by the erosion of
    /// the previous step.
    pub rebound_rate: f64,

    scratch: Vec<f64>,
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
            uplift_pattern,
            base_level,
            layer: vec![0; n],
            erosion_rate: vec![0.0; n],
            flow: Flow::new(n),
            rebound_rate: 0.0,
            scratch: vec![0.0; n],
        };
        model.update_layers();
        model.flow.route(&model.grid, &model.z, &model.base_level, model.params.runoff);
        model
    }

    /// Raise every closed depression to its spill level, as if long since
    /// filled with sediment. The model has no deposition, so depressions in
    /// an initial surface would otherwise persist as lakes.
    pub fn fill_depressions(&mut self) {
        self.flow.route(&self.grid, &self.z, &self.base_level, self.params.runoff);
        self.z.copy_from_slice(&self.flow.filled);
        self.update_layers();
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
            } else if self.z[i] > SEA_LEVEL {
                // An inland outlet stands for the continental interior,
                // which floats on the same plate; only the sea stays put.
                self.z[i] += self.rebound_rate * dt;
            }
            self.scratch[i] = self.z[i];
        }

        self.flow.route(&self.grid, &self.z, &self.base_level, self.params.runoff);
        self.incise(dt);
        diffuse(
            &self.grid,
            &mut self.z,
            &self.base_level,
            self.params.diffusivity,
            dt,
            &mut self.erosion_rate, // reused as scratch; overwritten below
        );

        // Rebound responds to erosion of the land itself, not to the rock
        // carried out through the fixed boundary cells.
        let (mut eroded, mut land) = (0.0, 0usize);
        for i in 0..n_cells {
            self.erosion_rate[i] = if self.base_level[i] {
                // Rock passing up through a fixed cell is removed there.
                self.uplift_at(i) - (self.z[i] - self.scratch[i]).max(0.0) / dt
            } else {
                let rate = (self.scratch[i] - self.z[i]) / dt;
                eroded += rate;
                land += 1;
                rate
            };
        }
        self.rebound_rate =
            self.params.isostasy.clamp(0.0, 1.0) * (eroded / land.max(1) as f64).max(0.0);
        self.update_layers();
        self.time += dt;
    }

    /// Total rock uplift rate at a cell, m/yr: tectonic plus isostatic.
    #[inline]
    fn uplift_at(&self, i: usize) -> f64 {
        self.uplift_pattern[i] * self.params.uplift_rate + self.rebound_rate
    }

    /// Implicit stream-power incision, solved from the outlets upstream so
    /// each cell sees its receiver's new elevation.
    fn incise(&mut self, dt: f64) {
        let Params { m, n, k_scale, .. } = self.params;
        let linear = (n - 1.0).abs() < 1.0e-9;
        for k in 0..self.flow.stack.len() {
            let i = self.flow.stack[k] as usize;
            let r = self.flow.receiver[i] as usize;
            if r == i || self.base_level[i] {
                continue;
            }
            let z_old = self.z[i];
            let z_r = self.z[r];
            // No incision under standing water or against an adverse slope.
            if self.flow.lake[i] || z_r >= z_old {
                continue;
            }
            let erodibility = self.strat.layers[self.layer[i] as usize].erodibility * k_scale;
            let f = erodibility * (self.flow.area[i] / A0).powf(m) * dt;
            let len = self.flow.dist[i];
            self.z[i] = if linear {
                let c = f / len;
                (z_old + c * z_r) / (1.0 + c)
            } else {
                solve_incision(z_old, z_r, f, len, n)
            };
        }
    }

    fn update_layers(&mut self) {
        let Grid { nx, dx, .. } = self.grid;
        for i in 0..self.z.len() {
            let (x, y) = ((i % nx) as f64 * dx, (i / nx) as f64 * dx);
            self.layer[i] = self.strat.layer_at(self.z[i] - self.rock_uplift[i], x, y);
        }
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
        }
        s.lake_fraction = lakes as f64 / n;
        s
    }
}

/// Solve `z - z_old + f ((z - z_r) / len)^n = 0` for the new elevation `z` in
/// `(z_r, z_old]` by Newton's method, stepping halfway to the receiver
/// whenever an iterate would undershoot it.
fn solve_incision(z_old: f64, z_r: f64, f: f64, len: f64, n: f64) -> f64 {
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
