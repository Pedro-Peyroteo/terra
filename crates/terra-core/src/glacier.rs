//! Glaciers.
//!
//! Above the snowline (the equilibrium-line altitude, ELA) more snow falls
//! each year than melts, and the surplus becomes ice. The ice flows
//! downhill, and below the snowline it melts. A glacier ends where the melt
//! along its path has used up everything gathered above.
//!
//! Over a model step of thousands of years a glacier comes into balance with
//! its climate, so the ice flux through each cell is the net mass balance
//! summed over the cells upstream of it, much as a river's flow is the rain
//! summed over its catchment ("balance flux"). Mass balance rises with
//! height above the snowline, up to a cap set by how much snow can fall.
//!
//! From the flux, the shallow-ice approximation with Glen's flow law gives
//! the ice's thickness and mean speed:
//!
//! ```text
//! q = 2A/(n+2) (rho g S)^n H^(n+2)       (flux per unit width, n = 3)
//! u = q / H = 2A/(n+2) tau^n H,  tau = rho g H S
//! ```
//!
//! **Where the ice goes.** Ice is far thicker than a river is deep, and it
//! flows down the slope of its own surface, which is smooth over valleys and
//! spurs alike. So the balance flux is gathered on a coarser grid ([`IceGrid`],
//! cells four model cells across), along the ice surface left by the last
//! step, with mass balance taken at that surface; the coarse thickness then
//! follows from Glen's law, solved from the outlets up against the surface
//! below each cell. On the model grid the ice surface is that coarse
//! surface plus a level for each coarse cell, both interpolated smoothly,
//! and the ice is as thick as the surface stands above the bed: thickest
//! over valley floors, thin or absent on spurs. The levels are set so that
//! each coarse cell's model cells together carry its flux, which by Glen's
//! law means the mean of `h^5` equals `H^5`. A valley deepened beneath the
//! ice therefore draws ice from the rest of the coarse cell rather than
//! thickening without limit.
//!
//! **Erosion.** Glaciers erode mostly by sliding over their bed, abrading and
//! plucking it, at a rate proportional to sliding speed (Humphrey & Raymond
//! 1994; with an exponent near 2, Herman et al. 2015). Sliding is taken to
//! grow with the cube of the basal shear stress, as in Weertman's law, and
//! scaled so that over a uniform glacier it is `f` times the mean speed of
//! deformation:
//!
//! ```text
//! E = Kg * us,   us = f * 2A/(n+2) tau_b^n H
//! ```
//!
//! with `H` the coarse thickness. The basal shear stress `tau_b` is not the
//! local driving stress `rho g h S`: ice averages its load through stress
//! gradients over a distance of about its own thickness (Kamb & Echelmeyer
//! 1986). The model averages it by solving `tau_b - div(l^2 grad tau_b) =
//! rho g h S` around the ice, counting ice-free ground as bearing no driving
//! stress, so ice narrower than it is thick (in a slot, or at a thin
//! margin) bears less than its local driving stress, the rest going to the
//! rock beside it as side drag (Nye 1965). This matters for the shape of
//! valleys: a law in the local thickness cuts a V-shaped valley's axis,
//! where the ice is thickest, fastest of all and only sharpens the V, and
//! lets a slot one cell wide deepen without limit. With the stress
//! averaged, erosion varies smoothly across the floor, so the axis rounds
//! out and the valley tends toward a U (Harbor 1992), with landslides
//! holding its walls near the threshold angle. Erosion is driven by the
//! slope of the ice surface, not the bed, so the bed can be cut down below
//! the lip it drains over (an overdeepening). Two things limit that: where
//! meltwater must climb out of a hollow more steeply than about 1.5 times
//! the ice surface's slope it supercools and stops clearing the bed
//! ([`supercooling`]), and ice in water deeper than it can stand in floats
//! off its bed ([`grounded`]).
//!
//! **Debris.** Rock the ice removes is carried along the ice to where the
//! glacier ends and released there to the rivers, which build outwash
//! downstream. Rivers do not cut beneath ice.

use crate::climate::SECONDS_PER_YEAR;
use crate::flow::{Flow, Routing};
use crate::Grid;

pub const ICE_DENSITY: f64 = 917.0;
const GRAVITY: f64 = 9.81;
/// Glen's flow-law exponent.
pub const GLEN_N: f64 = 3.0;
/// Glen's rate factor for temperate ice, 2.4e-24 Pa^-3 s^-1 (Cuffey &
/// Paterson 2010), in Pa^-3 per year.
pub const GLEN_A: f64 = 2.4e-24 * SECONDS_PER_YEAR;
/// Exponents of flux and slope in the ice speed.
pub const FLUX_EXPONENT: f64 = (GLEN_N + 1.0) / (GLEN_N + 2.0);
pub const SLOPE_EXPONENT: f64 = GLEN_N / (GLEN_N + 2.0);
/// Least slope used when reporting ice thickness, so that ice resting on a
/// flat or reversed bed is not reported as unboundedly thick.
pub const MIN_SLOPE: f64 = 0.01;

/// `2A (rho g)^n / (n + 2)`: flux per unit width over `S^n H^(n+2)`.
fn deformation_factor() -> f64 {
    2.0 * GLEN_A * (ICE_DENSITY * GRAVITY).powi(3) / (GLEN_N + 2.0)
}

/// Thickness of ice, m, that carries `flux` m²/yr per unit width down a
/// surface slope `slope` by internal deformation.
pub fn thickness(flux: f64, slope: f64) -> f64 {
    if flux <= 0.0 {
        return 0.0;
    }
    let s = slope.max(MIN_SLOPE);
    (flux / (deformation_factor() * s.powi(3))).powf(1.0 / (GLEN_N + 2.0))
}

/// Thickness of ice, m, that carries `flux` m²/yr per unit width from a bed
/// at `bed` toward a surface at `below`, `length` metres away, the slope
/// being that of its own surface: `2A/(n+2) (rho g)^n H^(n+2) ((bed + H -
/// below) / length)^n = flux`, which has one root.
pub fn thickness_toward(flux: f64, bed: f64, below: f64, length: f64) -> f64 {
    if flux <= 0.0 {
        return 0.0;
    }
    let carried = |h: f64| deformation_factor() * h.powi(5) * ((bed + h - below) / length).max(0.0).powi(3);
    let mut low = (below - bed).max(0.0);
    let mut step = 1.0;
    while carried(low + step) < flux {
        low += step;
        step *= 2.0;
    }
    let mut high = low + step;
    for _ in 0..LEVEL_STEPS {
        let mid = 0.5 * (low + high);
        if carried(mid) < flux {
            low = mid;
        } else {
            high = mid;
        }
    }
    0.5 * (low + high)
}

/// `C` in `u = C q^0.8 S^0.6`: mean ice speed, m/yr, for flux `q` m²/yr and
/// slope `S`.
pub fn speed_coefficient() -> f64 {
    deformation_factor().powf(1.0 / (GLEN_N + 2.0))
}

/// Net mass balance, metres of ice per year, at elevation `z`: rising by
/// `gradient` per metre above the snowline `ela`, capped at `cap`.
#[inline]
pub fn mass_balance(z: f64, ela: f64, gradient: f64, cap: f64) -> f64 {
    (gradient * (z - ela)).min(cap)
}

/// Model cells to a side of one cell of the ice grid (fewer on maps too
/// small for that).
pub const ICE_FACTOR: usize = 4;
/// Rounds of gathering flux and finding thickness on the ice grid per step,
/// each along the surface the last round left.
const ICE_ROUNDS: usize = 2;
/// Distance over which ice averages its load, as a multiple of its
/// thickness: one to a few thicknesses (Kamb & Echelmeyer 1986). Two is
/// taken: at one, the model's ice cells, a kilometre across, imprint steps
/// on the bed; at three, small mountain glaciers bear too little to wear
/// down a rising range. The validation pass may revisit it.
pub const COUPLING_LENGTH: f64 = 2.0;
/// Ratio of the bed's climb out of a hollow to the ice surface's slope at
/// which meltwater supercools and erosion stops: 1.2 to 1.7 (Alley et al.
/// 2003).
const SUPERCOOLING: f64 = 1.5;
/// The stress solve stops when its residual falls to this fraction of the
/// driving stress.
const STRESS_TOLERANCE: f64 = 1.0e-6;
const STRESS_ITERATIONS: usize = 1000;
/// Most steps taken to find the level of the ice surface in a coarse cell,
/// and how closely (a fraction of `H^5`) it is found.
const LEVEL_STEPS: usize = 60;
const LEVEL_PRECISION: f64 = 1.0e-9;
/// Rounds of adjusting those levels, and how closely each coarse cell's
/// model cells must then carry its flux (as a fraction of its thickness).
const LEVEL_ROUNDS: usize = 20;
const LEVEL_TOLERANCE: f64 = 0.01;

/// Mean speed, m/yr, of ice of thickness `thickness` deforming under basal
/// shear stress `stress` (Pa): `2A/(n+2) tau^n H`.
pub fn deformation_speed(stress: f64, thickness: f64) -> f64 {
    2.0 * GLEN_A / (GLEN_N + 2.0) * stress.max(0.0).powi(3) * thickness
}

/// Glaciers worked out on a grid coarser than the model's, then spread
/// over the model's cells (see the module notes).
pub struct IceGrid {
    /// The ice grid. Its cell `c` covers the model cells whose columns and
    /// rows divided by `factor` give `c`'s.
    pub grid: Grid,
    pub factor: usize,
    fine_nx: usize,
    fine_ny: usize,
    /// Mean bed under each ice cell, m.
    pub bed: Vec<f64>,
    /// Ice cells holding any fixed model cell: ice reaching them leaves the
    /// map, or calves into the sea.
    pub outlet: Vec<bool>,
    /// Ice thickness, m. Kept from step to step: the surface it gives is
    /// where the next step's ice gathers and flows.
    pub thickness: Vec<f64>,
    /// Ice leaving each ice cell, m³/yr.
    pub flux: Vec<f64>,
    /// Slope of the ice surface along the flow.
    pub slope: Vec<f64>,
    /// Model cells in each ice cell.
    count: Vec<u32>,
    /// Level added to the smooth surface over each ice cell (see `spread`).
    level: Vec<f64>,
    /// The coarse surface plus those levels.
    raised: Vec<f64>,
    /// Ice cells with ice, and ice cells with ice in or next to them (whose
    /// model cells `spread` fills), with a mark for the latter.
    iced: Vec<u32>,
    touched: Vec<u32>,
    nearby: Vec<bool>,
    surface: Vec<f64>,
    flow: Flow,
    load: Vec<f64>,
    /// Scratch for the stress solve, over the iced model cells.
    index: Vec<u32>,
    cells: Vec<u32>,
    links: Vec<[f64; 4]>,
    near: Vec<[u32; 4]>,
    diagonal: Vec<f64>,
    rhs: Vec<f64>,
    x: Vec<f64>,
    residual: Vec<f64>,
    direction: Vec<f64>,
    product: Vec<f64>,
    /// Iterations the last stress solve took, and rounds of finding the
    /// levels the last spread took.
    pub iterations: usize,
    pub rounds: usize,
}

const NONE: u32 = u32::MAX;
const SIDES: [(i32, i32); 4] = [(1, 0), (-1, 0), (0, 1), (0, -1)];

impl IceGrid {
    pub fn new(fine: &Grid) -> Self {
        let factor = ICE_FACTOR.min(fine.nx / 3).min(fine.ny / 3).max(1);
        let grid = Grid::new(fine.nx.div_ceil(factor), fine.ny.div_ceil(factor), fine.dx * factor as f64);
        let n = grid.len();
        let mut count = vec![0u32; n];
        for y in 0..fine.ny {
            for x in 0..fine.nx {
                count[(y / factor) * grid.nx + x / factor] += 1;
            }
        }
        Self {
            grid,
            factor,
            fine_nx: fine.nx,
            fine_ny: fine.ny,
            bed: vec![0.0; n],
            outlet: vec![false; n],
            thickness: vec![0.0; n],
            flux: vec![0.0; n],
            slope: vec![0.0; n],
            count,
            level: vec![0.0; n],
            raised: vec![0.0; n],
            iced: Vec::new(),
            touched: Vec::new(),
            nearby: vec![false; n],
            surface: vec![0.0; n],
            flow: Flow::new(n),
            load: vec![0.0; n],
            index: vec![NONE; fine.len()],
            cells: Vec::new(),
            links: Vec::new(),
            near: Vec::new(),
            diagonal: Vec::new(),
            rhs: Vec::new(),
            x: Vec::new(),
            residual: Vec::new(),
            direction: Vec::new(),
            product: Vec::new(),
            iterations: 0,
            rounds: 0,
        }
    }

    /// The ice cell holding model cell `i`.
    #[inline]
    pub fn cell_of(&self, i: usize) -> usize {
        let (x, y) = (i % self.fine_nx, i / self.fine_nx);
        (y / self.factor) * self.grid.nx + x / self.factor
    }

    /// The model cells in ice cell `c`.
    pub fn members(&self, c: usize) -> impl Iterator<Item = usize> + '_ {
        let (cx, cy) = (c % self.grid.nx, c / self.grid.nx);
        let f = self.factor;
        let (x0, y0) = (cx * f, cy * f);
        let (x1, y1) = ((x0 + f).min(self.fine_nx), (y0 + f).min(self.fine_ny));
        (y0..y1).flat_map(move |y| (x0..x1).map(move |x| y * self.fine_nx + x))
    }

    /// Whether a glacier ends in ice cell `c`: its ice runs out there, or
    /// it reaches an outlet or a closed hollow next. Debris is released
    /// only in such cells.
    pub fn ends(&self, c: usize) -> bool {
        let r = self.flow.receiver[c] as usize;
        self.flux[c] <= 0.0 || r == c || self.outlet[r]
    }

    /// The coarse ice thickness interpolated to model cell `i`, m: the
    /// thickness the sliding law uses.
    pub fn thickness_at(&self, i: usize) -> f64 {
        self.interpolate(&self.thickness, i % self.fine_nx, i / self.fine_nx)
    }

    /// Melt all the ice, as when glaciers are switched off.
    pub fn clear(&mut self) {
        self.thickness.fill(0.0);
        self.flux.fill(0.0);
    }

    /// Mean bed and outlets of each ice cell, from the model's surface `z`
    /// and its fixed cells.
    pub fn measure(&mut self, z: &[f64], fixed: &[bool]) {
        for c in 0..self.grid.len() {
            let (mut sum, mut outlet) = (0.0, false);
            for i in self.members(c) {
                sum += z[i];
                outlet |= fixed[i];
            }
            self.bed[c] = sum / self.count[c] as f64;
            self.outlet[c] = outlet;
        }
    }

    /// The ice on the ice grid for this step: a few rounds of routing over
    /// the ice surface, gathering mass balance (at that surface) downstream,
    /// and finding each cell's thickness from its flux and surface slope by
    /// Glen's law. The first round starts from the last step's ice.
    pub fn gather(&mut self, z: &[f64], fixed: &[bool], ela: f64, gradient: f64, cap: f64) {
        self.measure(z, fixed);
        let width = self.grid.dx;
        let fine_area = (self.grid.dx / self.factor as f64).powi(2);
        for _ in 0..ICE_ROUNDS {
            for c in 0..self.grid.len() {
                self.surface[c] = self.bed[c] + self.thickness[c];
            }
            self.flow.route(&self.grid, &self.surface, &self.outlet, 1.0, Routing::Steepest);
            self.flux.fill(0.0);
            // Highest first: each cell adds its own balance to the ice
            // arriving from above and passes on what is left.
            for k in (0..self.flow.stack.len()).rev() {
                let c = self.flow.stack[k] as usize;
                if self.outlet[c] {
                    self.flux[c] = 0.0;
                    continue;
                }
                let area = self.count[c] as f64 * fine_area;
                let out = (self.flux[c] + mass_balance(self.surface[c], ela, gradient, cap) * area).max(0.0);
                self.flux[c] = out;
                let r = self.flow.receiver[c] as usize;
                if r != c && out > 0.0 {
                    self.flux[r] += out;
                }
            }
            // Thickness from the outlets up, each cell solved against the
            // new surface of the cell it flows to, as the rivers are: an
            // explicit update, which takes the slope from the old surface,
            // overshoots and sets the ice wobbling.
            for k in 0..self.flow.stack.len() {
                let c = self.flow.stack[k] as usize;
                let r = self.flow.receiver[c] as usize;
                let q = self.flux[c] / width;
                let h = if self.outlet[c] || q <= 0.0 {
                    0.0
                } else if r == c {
                    // A closed hollow: the ice has nowhere lower to go.
                    thickness(q, MIN_SLOPE)
                } else {
                    thickness_toward(q, self.bed[c], self.surface[r], self.flow.dist[c])
                };
                self.thickness[c] = h;
                self.surface[c] = self.bed[c] + h;
                self.slope[c] = if r == c {
                    MIN_SLOPE
                } else {
                    ((self.surface[c] - self.surface[r]) / self.flow.dist[c]).max(0.0)
                };
            }
        }
    }

    /// Spread the ice over the model grid. For each model cell: `ice`, its
    /// thickness; `flux`, the ice crossing it, m³/yr; `slope`, the slope of
    /// the ice surface; and `coarse`, the thickness of the coarse ice
    /// interpolated to it.
    ///
    /// The ice surface on the model grid is the coarse surface plus a level
    /// for each ice cell, both interpolated smoothly, so the surface has no
    /// steps. The levels are found in a few rounds, each moving every ice
    /// cell's level so that its model cells carry its flux (the mean of
    /// `h^5` is `H^5`), until all are within `LEVEL_TOLERANCE`. Each step
    /// starts from the last step's levels, which change little.
    ///
    /// Only ice cells and their neighbours are visited: elsewhere every
    /// field is zero, the interpolated thickness included.
    pub fn spread(&mut self, z: &[f64], ice: &mut [f64], flux: &mut [f64], slope: &mut [f64], coarse: &mut [f64]) {
        let (cx, cy) = (self.grid.nx, self.grid.ny);
        // Model cells that had ice, or ice interpolated over them, last time.
        for &c in &self.touched {
            for i in self.members(c as usize) {
                (ice[i], flux[i], slope[i], coarse[i]) = (0.0, 0.0, 0.0, 0.0);
            }
        }
        self.iced.clear();
        self.touched.clear();
        self.nearby.fill(false);
        for c in 0..self.grid.len() {
            if self.thickness[c] <= 0.0 {
                self.level[c] = 0.0;
                continue;
            }
            self.iced.push(c as u32);
            let (x, y) = ((c % cx) as i32, (c / cx) as i32);
            for dy in -1..=1 {
                for dx in -1..=1 {
                    let (u, v) = (x + dx, y + dy);
                    if u >= 0 && v >= 0 && u < cx as i32 && v < cy as i32 {
                        let j = v as usize * cx + u as usize;
                        if !self.nearby[j] {
                            self.nearby[j] = true;
                            self.touched.push(j as u32);
                        }
                    }
                }
            }
        }
        if self.iced.is_empty() {
            return;
        }
        let mut gap = Vec::with_capacity(self.factor * self.factor);
        self.rounds = 0;
        for round in 0..=LEVEL_ROUNDS {
            for c in 0..self.grid.len() {
                self.raised[c] = self.bed[c] + self.thickness[c] + self.level[c];
            }
            if round == LEVEL_ROUNDS {
                break;
            }
            self.rounds += 1;
            let mut worst: f64 = 0.0;
            for k in 0..self.iced.len() {
                let c = self.iced[k] as usize;
                let h = self.thickness[c];
                gap.clear();
                for i in self.members(c) {
                    let (x, y) = (i % self.fine_nx, i / self.fine_nx);
                    gap.push((i, self.interpolate(&self.raised, x, y) - z[i]));
                }
                let mean = gap.iter().map(|&(_, d)| d.max(0.0).powi(5)).sum::<f64>() / gap.len() as f64;
                worst = worst.max((mean.powf(0.2) / h - 1.0).abs());
                self.level[c] += flux_level(&gap, h);
            }
            if worst < LEVEL_TOLERANCE {
                // The levels were already close enough before this round's
                // nudge; the surface is recomputed with it all the same.
                for c in 0..self.grid.len() {
                    self.raised[c] = self.bed[c] + self.thickness[c] + self.level[c];
                }
                break;
            }
        }
        // The driving slope of each model cell is that of its ice cell, the
        // slope its ice carries the coarse flux down, so stress and flux stay
        // consistent. (The gradient of the interpolated surface would not:
        // ice filling a hollow, thick but nearly level, would take up the
        // steeper slopes around it and push ever harder on its bed.)
        for k in 0..self.touched.len() {
            let c = self.touched[k] as usize;
            for i in self.members(c) {
                let (x, y) = (i % self.fine_nx, i / self.fine_nx);
                slope[i] = self.slope[c];
                coarse[i] = self.interpolate(&self.thickness, x, y);
            }
        }
        for k in 0..self.iced.len() {
            let c = self.iced[k] as usize;
            let mut total = 0.0;
            for i in self.members(c) {
                let (x, y) = (i % self.fine_nx, i / self.fine_nx);
                ice[i] = (self.interpolate(&self.raised, x, y) - z[i]).max(0.0);
                total += ice[i].powi(5);
            }
            // The coarse flux shared by h^5, each of the cell's rows across
            // the flow carrying all of it.
            let share = if total > 0.0 { self.flux[c] * self.factor as f64 / total } else { 0.0 };
            for i in self.members(c) {
                flux[i] = share * ice[i].powi(5);
            }
        }
    }

    /// A coarse field at the centre of model cell `(x, y)`, bilinearly
    /// between ice-cell centres and held beyond the outermost.
    fn interpolate(&self, field: &[f64], x: usize, y: usize) -> f64 {
        let f = self.factor as f64;
        let (cx, cy) = (self.grid.nx, self.grid.ny);
        let u = ((x as f64 + 0.5) / f - 0.5).clamp(0.0, (cx - 1) as f64);
        let v = ((y as f64 + 0.5) / f - 0.5).clamp(0.0, (cy - 1) as f64);
        let (x0, y0) = ((u as usize).min(cx - 2), (v as usize).min(cy - 2));
        let (tx, ty) = (u - x0 as f64, v - y0 as f64);
        let at = |x: usize, y: usize| field[y * cx + x];
        let north = at(x0, y0) * (1.0 - tx) + at(x0 + 1, y0) * tx;
        let south = at(x0, y0 + 1) * (1.0 - tx) + at(x0 + 1, y0 + 1) * tx;
        north * (1.0 - ty) + south * ty
    }

    /// Basal shear stress under the ice, Pa: the driving stress `rho g h S`
    /// averaged over the coupling length `l = COUPLING_LENGTH * H` (`H` the
    /// coarse thickness interpolated to each cell), by solving
    ///
    /// ```text
    /// tau - div(l^2 grad tau) = rho g h S
    /// ```
    ///
    /// over every cell the coarse ice reaches (where `H > 0`), ice-free
    /// ground among them included with no driving stress of its own. Ice
    /// narrower than it is thick, in a slot or at a thin margin, therefore
    /// bears less than its local driving stress: the rest is taken by the
    /// rock beside it, as side drag. Only the iced cells' values are kept.
    pub fn stress(&mut self, fine: &Grid, ice: &[f64], slope: &[f64], coarse: &[f64], basal: &mut [f64]) {
        basal.fill(0.0);
        let (nx, ny) = (fine.nx as i32, fine.ny as i32);
        self.cells.clear();
        for i in 0..fine.len() {
            if coarse[i] > 0.0 {
                self.index[i] = self.cells.len() as u32;
                self.cells.push(i as u32);
            } else {
                self.index[i] = NONE;
            }
        }
        let m = self.cells.len();
        if m == 0 || ice.iter().all(|&h| h <= 0.0) {
            self.iterations = 0;
            return;
        }
        let driving = ICE_DENSITY * GRAVITY;
        let coupling = COUPLING_LENGTH * COUPLING_LENGTH / (fine.dx * fine.dx);
        self.links.clear();
        self.near.clear();
        self.diagonal.clear();
        self.rhs.clear();
        for &c in &self.cells {
            let c = c as usize;
            let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
            let (mut links, mut near) = ([0.0; 4], [NONE; 4]);
            let mut diagonal = 1.0;
            for (s, &(dx, dy)) in SIDES.iter().enumerate() {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    continue;
                }
                let j = (y * nx + x) as usize;
                if self.index[j] == NONE {
                    continue;
                }
                let h = 0.5 * (coarse[c] + coarse[j]);
                links[s] = coupling * h * h;
                near[s] = self.index[j];
                diagonal += links[s];
            }
            self.links.push(links);
            self.near.push(near);
            self.diagonal.push(diagonal);
            self.rhs.push(driving * ice[c] * slope[c]);
        }
        // Conjugate gradients with the diagonal as preconditioner.
        for v in [&mut self.x, &mut self.residual, &mut self.direction, &mut self.product] {
            v.clear();
            v.resize(m, 0.0);
        }
        for k in 0..m {
            self.x[k] = self.rhs[k] / self.diagonal[k];
        }
        self.apply_stress(true);
        for k in 0..m {
            self.residual[k] = self.rhs[k] - self.product[k];
            self.direction[k] = self.residual[k] / self.diagonal[k];
        }
        let target = STRESS_TOLERANCE * STRESS_TOLERANCE * dot(&self.rhs, &self.rhs);
        let mut rz: f64 = (0..m).map(|k| self.residual[k] * self.residual[k] / self.diagonal[k]).sum();
        let mut rr = dot(&self.residual, &self.residual);
        self.iterations = 0;
        while rr > target && self.iterations < STRESS_ITERATIONS {
            self.iterations += 1;
            self.apply_stress(false);
            let alpha = rz / dot(&self.direction, &self.product);
            let (mut next, mut squares) = (0.0, 0.0);
            for k in 0..m {
                self.x[k] += alpha * self.direction[k];
                self.residual[k] -= alpha * self.product[k];
                next += self.residual[k] * self.residual[k] / self.diagonal[k];
                squares += self.residual[k] * self.residual[k];
            }
            let beta = next / rz;
            (rz, rr) = (next, squares);
            for k in 0..m {
                self.direction[k] = self.residual[k] / self.diagonal[k] + beta * self.direction[k];
            }
        }
        for (k, &c) in self.cells.iter().enumerate() {
            let c = c as usize;
            if ice[c] > 0.0 {
                basal[c] = self.x[k].max(0.0);
            }
        }
    }

    /// `product = A v` for the stress solve, with `v` the current estimate
    /// (`of_estimate`) or the search direction.
    fn apply_stress(&mut self, of_estimate: bool) {
        let v = if of_estimate { &self.x } else { &self.direction };
        for k in 0..v.len() {
            let mut sum = self.diagonal[k] * v[k];
            for s in 0..4 {
                let l = self.near[k][s];
                if l != NONE {
                    sum -= self.links[k][s] * v[l as usize];
                }
            }
            self.product[k] = sum;
        }
    }

    /// Carry the rock the ice eroded (`eroded`, m on each model cell) along
    /// the ice to where the glacier ends: the ice cell where its flux runs
    /// out, or the last before it reaches an outlet. There it is released
    /// into `outwash` (m) at the meltwater stream: the model cell of that
    /// ice cell with the largest drainage `area`, which carries the
    /// glacier's whole catchment. (Spread over the ice cell instead, most of
    /// it lands on cells with only a trickle of water, which drop it on the
    /// spot as spikes hundreds of metres high.)
    pub fn carry(&mut self, eroded: &[f64], area: &[f64], outwash: &mut [f64]) {
        outwash.fill(0.0);
        self.load.fill(0.0);
        for (i, &e) in eroded.iter().enumerate() {
            if e > 0.0 {
                let c = self.cell_of(i);
                self.load[c] += e;
            }
        }
        for k in (0..self.flow.stack.len()).rev() {
            let c = self.flow.stack[k] as usize;
            let load = self.load[c];
            if load <= 0.0 {
                continue;
            }
            let r = self.flow.receiver[c] as usize;
            if self.flux[c] > 0.0 && r != c && !self.outlet[r] {
                self.load[r] += load;
            } else {
                // Into the meltwater stream: the cell draining the most.
                let mouth = self.members(c).max_by(|&a, &b| area[a].total_cmp(&area[b])).unwrap();
                outwash[mouth] += load;
            }
            self.load[c] = 0.0;
        }
    }
}

/// Whether ice `ice` metres thick rests on its bed under `water` metres of
/// water, rather than floating: it stays grounded while it outweighs the
/// water it displaces.
pub fn grounded(ice: f64, water: f64) -> bool {
    water <= 0.0 || ice * ICE_DENSITY >= water * crate::sea::WATER_DENSITY
}

/// How much of its erosion the ice keeps (from 1 down to 0) where its bed
/// lies in a hollow that the meltwater must climb out of, `climb` being the
/// mean slope from the bed up to the hollow's lip along the water's path.
/// Meltwater climbing a bed steeper than about 1.5 times the ice surface's
/// slope supercools and freezes, so it stops flushing debris away and the
/// bed is no longer cut (Alley et al. 2003; Cook & Swift 2012). This is what
/// limits how deep an overdeepening grows. The erosion tapers to nothing as
/// the climb reaches that threshold.
pub fn supercooling(climb: f64, surface_slope: f64) -> f64 {
    if climb <= 0.0 {
        return 1.0;
    }
    (1.0 - climb / (SUPERCOOLING * surface_slope.max(1.0e-6))).max(0.0)
}

/// The level to add to the smooth ice surface over a coarse cell so that
/// ice as thick as the surface stands above each model cell's bed (`gap`,
/// paired with the cell) has a mean fifth power of `h^5`: the model cells
/// then carry the coarse cell's flux by Glen's law.
fn flux_level(gap: &[(usize, f64)], h: f64) -> f64 {
    let target = h.powi(5);
    let count = gap.len() as f64;
    // The mean of the fifth powers, less the target, and its slope.
    let excess = |level: f64| {
        let (mut sum, mut slope) = (0.0, 0.0);
        for &(_, d) in gap {
            let t = (d + level).max(0.0);
            let t4 = t * t * t * t;
            sum += t4 * t;
            slope += 5.0 * t4;
        }
        (sum / count - target, slope / count)
    };
    let highest = gap.iter().map(|&(_, d)| d).fold(f64::MIN, f64::max);
    let lowest = gap.iter().map(|&(_, d)| d).fold(f64::MAX, f64::min);
    // No ice anywhere, and at least `h` everywhere: the root lies between.
    let (mut low, mut high) = (-highest, h - lowest);
    // Newton's method from no change (the levels are already close), kept
    // inside the bracket by bisecting whenever it would leave it.
    let mut level = 0.0_f64.clamp(low, high);
    for _ in 0..LEVEL_STEPS {
        let (g, slope) = excess(level);
        if g.abs() <= LEVEL_PRECISION * target {
            break;
        }
        if g < 0.0 {
            low = level;
        } else {
            high = level;
        }
        let next = if slope > 0.0 { level - g / slope } else { f64::NAN };
        level = if next > low && next < high { next } else { 0.5 * (low + high) };
    }
    level
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ice_thickness_and_speed_match_a_hand_calculation() {
        // A valley glacier carrying 1e4 m²/yr per metre of width down a 10%
        // slope. 2A/5 (rho g S)^3 = 0.4 * 7.574e-17 * 899.6^3 = 2.206e-8, so
        // H = (1e4 / 2.206e-8)^(1/5) = 214 m and u = q / H = 47 m/yr: the
        // size and speed of a real valley glacier.
        let (q, s) = (1.0e4, 0.1);
        let h = thickness(q, s);
        assert!((h / 214.0 - 1.0).abs() < 0.01, "H = {h}");
        let u = speed_coefficient() * q.powf(FLUX_EXPONENT) * s.powf(SLOPE_EXPONENT);
        assert!((u - q / h).abs() < 1.0e-9 * u, "u = {u} vs q/H = {}", q / h);
        assert!((u / 46.7 - 1.0).abs() < 0.01, "u = {u}");
    }

    /// A V-shaped valley running down a slope, 100 m cells.
    fn valley(nx: usize, ny: usize) -> (Grid, Vec<f64>) {
        let grid = Grid::new(nx, ny, 100.0);
        let mid = (nx as f64 - 1.0) / 2.0;
        let z = (0..grid.len())
            .map(|i| {
                let (x, y) = ((i % nx) as f64, (i / nx) as f64);
                2000.0 - 10.0 * y + 40.0 * (x - mid).abs()
            })
            .collect();
        (grid, z)
    }

    /// Spread over the model grid, the ice in each coarse cell carries that
    /// cell's flux by Glen's law (the mean of h^5 is H^5, to within 1% in
    /// thickness), and is thickest over the valley floor.
    #[test]
    fn model_cells_carry_the_coarse_flux() {
        let (grid, z) = valley(32, 32);
        let n = grid.len();
        let mut sheet = IceGrid::new(&grid);
        assert_eq!(sheet.factor, 4);
        sheet.measure(&z, &vec![false; n]);
        // A glacier 150 to 250 m thick down the middle columns of ice cells.
        for c in 0..sheet.grid.len() {
            let (cx, cy) = (c % 8, c / 8);
            if (3..=4).contains(&cx) {
                sheet.thickness[c] = 150.0 + 12.0 * cy as f64;
                sheet.slope[c] = 0.1;
                sheet.flux[c] = 1.0e7 + 1.0e6 * cy as f64;
            }
        }
        let (mut ice, mut flux, mut slope, mut coarse) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        sheet.spread(&z, &mut ice, &mut flux, &mut slope, &mut coarse);
        for c in 0..sheet.grid.len() {
            let h = sheet.thickness[c];
            let members: Vec<usize> = sheet.members(c).collect();
            if h == 0.0 {
                assert!(members.iter().all(|&i| ice[i] == 0.0), "no ice outside the glacier");
                continue;
            }
            let mean = members.iter().map(|&i| ice[i].powi(5)).sum::<f64>() / members.len() as f64;
            // To within the tolerance the levels are found to.
            let carried = mean.powf(0.2) / h;
            assert!((carried - 1.0).abs() < LEVEL_TOLERANCE, "cell {c}: (mean h^5)^(1/5) is {carried} H");
            // Each of the cell's four rows across the flow carries its flux.
            let carried: f64 = members.iter().map(|&i| flux[i]).sum();
            assert!((carried / (4.0 * sheet.flux[c]) - 1.0).abs() < 1.0e-9);
        }
        // Across the valley, thickest on the floor.
        let row = 16 * 32;
        assert!(ice[row + 15] > ice[row + 13] && ice[row + 13] > ice[row + 12]);
    }

    /// Averaged over about an ice thickness, the stress on the bed of a
    /// V-shaped valley glacier varies smoothly across it: the thick ice
    /// over the axis is eased, and some of the load goes to the rock beside
    /// the ice. A slot narrower than the ice is deep bears little of its
    /// driving stress, so it cannot deepen itself without limit.
    #[test]
    fn the_ice_averages_its_load_and_the_walls_take_a_share() {
        let grid = Grid::new(40, 12, 100.0);
        let n = grid.len();
        let driving = |h: f64| ICE_DENSITY * GRAVITY * h * 0.05;
        let bear = |z: &[f64], surface: f64| {
            let ice: Vec<f64> = z.iter().map(|&z| (surface - z).max(0.0)).collect();
            let (slope, coarse) = (vec![0.05; n], vec![200.0; n]);
            let mut sheet = IceGrid::new(&grid);
            let mut tau = vec![0.0; n];
            sheet.stress(&grid, &ice, &slope, &coarse, &mut tau);
            (ice, tau)
        };
        // A V 20 m deeper per cell toward the axis, ice 200 m deep on it.
        let v: Vec<f64> = (0..n).map(|i| 1000.0 + 20.0 * ((i % 40) as f64 - 20.0).abs()).collect();
        let (ice, tau) = bear(&v, 1200.0);
        let row = 6 * 40;
        let (load, borne): (f64, f64) = (ice.iter().map(|&h| driving(h)).sum(), tau.iter().sum());
        assert!(borne < 0.99 * load && borne > 0.5 * load, "the bed bears {borne} of {load}");
        assert!(tau[row + 20] < 0.9 * driving(ice[row + 20]), "axis {} vs {}", tau[row + 20], driving(ice[row + 20]));
        // Smooth across the floor: no kink at the axis.
        let (axis, beside, next) = (tau[row + 20], tau[row + 19], tau[row + 18]);
        assert!(axis > beside && beside > next && (axis - beside) < 0.5 * (beside - next), "{axis} {beside} {next}");
        // A slot one cell wide and 200 m deep in a flat floor, full of ice.
        let slot: Vec<f64> = (0..n).map(|i| if i % 40 == 20 { 1000.0 } else { 1200.0 }).collect();
        let (ice, tau) = bear(&slot, 1200.0);
        assert!(tau[row + 20] < 0.3 * driving(ice[row + 20]), "slot floor {} vs {}", tau[row + 20], driving(ice[row + 20]));
    }

    #[test]
    fn supercooling_and_flotation_stop_erosion() {
        // No hollow, no limit; erosion tapers to nothing as the climb out of
        // a hollow reaches 1.5 times the surface slope.
        assert_eq!(supercooling(-0.1, 0.05), 1.0);
        assert!((supercooling(0.0375, 0.05) - 0.5).abs() < 1.0e-12);
        assert!(supercooling(0.075, 0.05) < 1.0e-12);
        assert_eq!(supercooling(0.2, 0.05), 0.0);
        // 300 m of ice stays grounded in up to 267 m of water.
        assert!(grounded(300.0, 0.0) && grounded(300.0, 260.0));
        assert!(!grounded(300.0, 275.0));
    }

    #[test]
    fn mass_balance_rises_with_height_up_to_a_cap() {
        assert_eq!(mass_balance(2000.0, 2000.0, 0.005, 2.0), 0.0);
        assert!((mass_balance(2200.0, 2000.0, 0.005, 2.0) - 1.0).abs() < 1.0e-12);
        assert_eq!(mass_balance(3000.0, 2000.0, 0.005, 2.0), 2.0);
        assert!((mass_balance(1800.0, 2000.0, 0.005, 2.0) + 1.0).abs() < 1.0e-12);
    }
}
