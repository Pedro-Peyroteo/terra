//! Rifting: stretching, cooling and normal faults.
//!
//! When a continent is pulled apart, its crust and the lithosphere beneath
//! thin. McKenzie's (1978) uniform-stretching model describes what follows
//! for a stretching factor `beta` (how many times longer the region has
//! become):
//!
//! * **During rifting** the land sinks, because light crust is replaced by
//!   denser mantle, partly offset by the hot, light asthenosphere that wells
//!   up beneath:
//!
//!   ```text
//!   S_i = a (1 - 1/beta) [(rho_m - rho_c)(t_c/a)(1 - alpha T1 t_c / 2a) - alpha T1 rho_m / 2]
//!         / (rho_m (1 - alpha T1))
//!   ```
//!
//! * **Afterwards** the lithosphere cools and thickens again, and the land
//!   keeps sinking, ever more slowly:
//!
//!   ```text
//!   S_t(t) = E0 (beta / pi) sin(pi / beta) (1 - exp(-t / tau)),
//!   E0 = 4 a alpha T1 / pi²,   tau = a² / (pi² kappa)
//!   ```
//!
//! Both are the *air-loaded* forms: the subsidence the stretching drives on
//! its own. Water and sediment that fill the sinking land weigh it down
//! further; the model gets that from its isostasy, so the familiar
//! water-loaded figures (about 2 km for beta = 2) emerge rather than being
//! imposed.
//!
//! **Necking and rift flanks** (Braun & Beaumont 1989; Kooi et al. 1992).
//! A lithosphere with strength does not thin evenly: it necks about a
//! strong level some 10 to 25 km down, which stays where it is, so the
//! crust above that level is thinned in place and the surface is first
//! pulled down by
//!
//! ```text
//! S_n = z_n (1 - 1/beta),
//! ```
//!
//! more than local isostasy would leave it. The difference, `S_n - S_i`,
//! is a column out of balance that pushes back up, and the plate answers it
//! by bending: over a rift much wider than the plate's flexural length the
//! push cancels the extra pull and the floor ends near `S_i`, but the push
//! is spread over that length, so the land beside the rift is lifted into
//! flanks. With a necking depth `z_n` given, the rift's motion is the pull
//! `S_n` and the push is handed to the plate (see [`Rift::rates`]); without
//! one, or where the plate cannot bend, the rift sinks by `S_i` locally.
//!
//! Rifting also breaks the brittle upper crust into tilted blocks along
//! normal faults. Each fault here drops its hanging wall and raises its
//! footwall by a fraction of that, both fading with distance from the fault:
//! a kinematic stand-in for flexural fault-block models (e.g. Kusznir et
//! al. 1991).

use rayon::prelude::*;
use crate::climate::SECONDS_PER_YEAR;
use crate::Grid;
use std::f64::consts::PI;

/// Constants of the stretching model (McKenzie 1978, as usually tabulated).
pub const LITHOSPHERE: f64 = 125_000.0;
pub const CRUST: f64 = 35_000.0;
pub const MANTLE_DENSITY: f64 = 3330.0;
pub const CRUST_DENSITY: f64 = 2800.0;
pub const EXPANSIVITY: f64 = 3.28e-5;
pub const BASAL_TEMPERATURE: f64 = 1333.0;
/// Thermal diffusivity of the lithosphere, m²/s.
pub const DIFFUSIVITY: f64 = 8.0e-7;

/// Air-loaded subsidence during rifting, m, for stretching factor `beta`.
pub fn initial_subsidence(beta: f64) -> f64 {
    if beta <= 1.0 {
        return 0.0;
    }
    let (a, tc) = (LITHOSPHERE, CRUST);
    let at = EXPANSIVITY * BASAL_TEMPERATURE;
    let bracket = (MANTLE_DENSITY - CRUST_DENSITY) * (tc / a) * (1.0 - at * tc / (2.0 * a))
        - at * MANTLE_DENSITY / 2.0;
    a * (1.0 - 1.0 / beta) * bracket / (MANTLE_DENSITY * (1.0 - at))
}

/// Thermal time constant, years.
pub fn thermal_time() -> f64 {
    LITHOSPHERE * LITHOSPHERE / (PI * PI * DIFFUSIVITY) / SECONDS_PER_YEAR
}

/// Air-loaded thermal subsidence that will eventually follow rifting, m.
pub fn thermal_subsidence(beta: f64) -> f64 {
    if beta <= 1.0 {
        return 0.0;
    }
    let e0 = 4.0 * LITHOSPHERE * EXPANSIVITY * BASAL_TEMPERATURE / (PI * PI);
    e0 * (beta / PI) * (PI / beta).sin()
}

/// A normal fault, given as a straight trace on the map.
#[derive(Clone, Copy, Debug)]
pub struct Fault {
    /// End points of its trace, metres.
    pub from: (f64, f64),
    pub to: (f64, f64),
    /// A map direction pointing into the hanging wall (it need not be a
    /// unit vector).
    pub hanging_wall: (f64, f64),
    /// Total drop of the hanging wall at the fault over the rifting, m.
    pub throw: f64,
    /// Footwall rise as a fraction of the hanging-wall drop.
    pub footwall_ratio: f64,
    /// Distance over which the motion fades, m.
    pub decay: f64,
}

impl Fault {
    /// Vertical motion at map point `(x, y)` as a fraction of the throw:
    /// negative on the hanging wall, positive on the footwall.
    pub fn profile(&self, x: f64, y: f64) -> f64 {
        let (ax, ay) = self.from;
        let (bx, by) = (self.to.0 - ax, self.to.1 - ay);
        let length2 = bx * bx + by * by;
        let along = if length2 > 0.0 {
            (((x - ax) * bx + (y - ay) * by) / length2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let (px, py) = (x - (ax + along * bx), y - (ay + along * by));
        let distance = (px * px + py * py).sqrt();
        let fade = (-distance / self.decay).exp();
        if px * self.hanging_wall.0 + py * self.hanging_wall.1 >= 0.0 {
            -fade
        } else {
            self.footwall_ratio * fade
        }
    }
}

/// A monocline: the land and its rocks bent down toward the sea beyond a
/// hinge line, as the Karoo rocks are along the KwaZulu-Natal coast (the
/// Natal monocline, an east-dipping flexure of Early Jurassic age; it may
/// instead be a set of seaward-tilted fault blocks, which at the model's
/// cell size is much the same). Like the faults, it is kinematic.
#[derive(Clone, Copy, Debug)]
pub struct Monocline {
    /// End points of the hinge line, metres.
    pub from: (f64, f64),
    pub to: (f64, f64),
    /// A map direction pointing seaward (it need not be a unit vector).
    pub seaward: (f64, f64),
    /// How far the land has gone down where the bend ends, m.
    pub drop: f64,
    /// Distance seaward of the hinge over which the bend takes place, m;
    /// beyond it the land is down by the whole drop.
    pub width: f64,
}

impl Monocline {
    /// Vertical motion at map point `(x, y)` as a fraction of the drop:
    /// 0 landward of the hinge, falling smoothly to -1 at `width` seaward.
    pub fn profile(&self, x: f64, y: f64) -> f64 {
        let (ax, ay) = self.from;
        let (bx, by) = (self.to.0 - ax, self.to.1 - ay);
        // Distance seaward of the hinge's line, along the seaward normal.
        let (mut nx, mut ny) = (-by, bx);
        if nx * self.seaward.0 + ny * self.seaward.1 < 0.0 {
            (nx, ny) = (-nx, -ny);
        }
        let length = (nx * nx + ny * ny).sqrt();
        let seaward = ((x - ax) * nx + (y - ay) * ny) / length;
        let t = (seaward / self.width).clamp(0.0, 1.0);
        -(t * t * (3.0 - 2.0 * t))
    }
}

/// A rifting episode over the map.
pub struct Rift {
    /// Rifting lasts from `start` to `end`, years of model time; cooling
    /// follows.
    pub start: f64,
    pub end: f64,
    /// Stretching factor at each cell (1 where the land is not stretched).
    pub beta: Vec<f64>,
    pub faults: Vec<Fault>,
    /// Depth of necking, m: 0 for local subsidence (see the module notes).
    pub necking: f64,
    /// For each cell: the air-loaded initial and eventual thermal
    /// subsidence, and the faults' combined motion per metre of throw.
    initial: Vec<f64>,
    thermal: Vec<f64>,
    faulting: Vec<f64>,
}

impl Rift {
    pub fn new(grid: &Grid, start: f64, end: f64, beta: Vec<f64>, faults: Vec<Fault>) -> Self {
        assert!(end > start);
        assert_eq!(beta.len(), grid.len());
        let initial = beta.iter().map(|&b| initial_subsidence(b)).collect();
        let thermal = beta.iter().map(|&b| thermal_subsidence(b)).collect();
        let faulting = (0..grid.len())
            .map(|i| {
                let (x, y) = ((i % grid.nx) as f64 * grid.dx, (i / grid.nx) as f64 * grid.dx);
                faults.iter().map(|f| f.throw * f.profile(x, y)).sum()
            })
            .collect();
        Self { start, end, beta, faults, necking: 0.0, initial, thermal, faulting }
    }

    /// The same rift with the land beside it bent down toward it as it
    /// rifts.
    pub fn with_monocline(mut self, grid: &Grid, monocline: Monocline) -> Self {
        for (i, motion) in self.faulting.iter_mut().enumerate() {
            let (x, y) = ((i % grid.nx) as f64 * grid.dx, (i / grid.nx) as f64 * grid.dx);
            *motion += monocline.drop * monocline.profile(x, y);
        }
        self
    }

    /// The same rift necking about a strong level `depth` metres down.
    pub fn with_necking(mut self, depth: f64) -> Self {
        assert!(depth >= 0.0);
        self.necking = depth;
        self
    }

    /// How far necking alone pulls a cell down over the rifting, m.
    pub fn necking_pull(&self, i: usize) -> f64 {
        self.necking * (1.0 - 1.0 / self.beta[i].max(1.0))
    }

    /// Mean vertical velocity of the rock at each cell over the step
    /// `[from, from + dt]`, m/yr (negative is sinking), written to `out`.
    ///
    /// With a necking depth and a plate that can bend (`flexural`), the
    /// rifting part of that velocity is the necking pull, and `push` is
    /// given the rate, m/yr, at which the column's imbalance pushes back
    /// up, for the plate to answer. Otherwise the rift sinks by McKenzie's
    /// subsidence on its own and `push` is zero.
    pub fn rates(&self, from: f64, dt: f64, flexural: bool, out: &mut [f64], push: &mut [f64]) {
        let duration = self.end - self.start;
        let rifting = ((from + dt).min(self.end) - from.max(self.start)).max(0.0) / dt;
        // Thermal subsidence so far, as a fraction of its total, at the
        // start and end of the step.
        let tau = thermal_time();
        let cooled = |t: f64| if t > self.end { 1.0 - (-(t - self.end) / tau).exp() } else { 0.0 };
        let cooling = (cooled(from + dt) - cooled(from)) / dt;
        let necks = flexural && self.necking > 0.0;
        out.par_iter_mut().zip(push.par_iter_mut()).enumerate().with_min_len(4096).for_each(|(i, (rate, push))| {
            let pull = if necks { self.necking_pull(i).max(self.initial[i]) } else { self.initial[i] };
            *rate = rifting * (self.faulting[i] - pull) / duration - cooling * self.thermal[i];
            *push = rifting * (pull - self.initial[i]) / duration;
        });
    }

    /// The faults' combined motion at each cell over the whole rifting, m.
    pub fn fault_motion(&self) -> &[f64] {
        &self.faulting
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn subsidence_matches_hand_calculations_from_the_formulas() {
        // alpha T1 = 0.04372; bracket = 530 * 0.28 * 0.99388 - 72.80 = 74.7;
        // S_i(2) = 125000 * 0.5 * 74.7 / (3330 * 0.95628) = 1466 m.
        assert!((initial_subsidence(2.0) / 1466.0 - 1.0).abs() < 0.005, "{}", initial_subsidence(2.0));
        // Loaded by water instead of air, the same stretching gives about
        // 2.1 km: rho_m (1 - alpha T1) / (rho_m (1 - alpha T1) - rho_w).
        let water_loaded = initial_subsidence(2.0) * 3184.4 / (3184.4 - 1000.0);
        assert!((water_loaded / 2137.0 - 1.0).abs() < 0.005, "{water_loaded}");
        // tau = a² / (pi² kappa) = 62 Myr; E0 (air) = 4 a alpha T1 / pi² = 2.2 km,
        // so for beta = 2 the eventual thermal subsidence is (2/pi) E0 = 1.41 km.
        assert!((thermal_time() / 62.4e6 - 1.0).abs() < 0.01, "{}", thermal_time());
        assert!((thermal_subsidence(2.0) / 1410.0 - 1.0).abs() < 0.005, "{}", thermal_subsidence(2.0));
        // No stretching, no subsidence; more stretching, more of both.
        assert_eq!(initial_subsidence(1.0), 0.0);
        assert!(initial_subsidence(4.0) > initial_subsidence(2.0));
        assert!(thermal_subsidence(4.0) > thermal_subsidence(2.0));
    }

    #[test]
    fn a_monocline_bends_the_land_down_seaward_of_its_hinge() {
        let monocline = Monocline {
            from: (100_000.0, 0.0),
            to: (100_000.0, 50_000.0),
            seaward: (1.0, 0.0),
            drop: 1000.0,
            width: 200_000.0,
        };
        // Landward of the hinge, and at it: no motion.
        assert_eq!(monocline.profile(50_000.0, 20_000.0), 0.0);
        assert_eq!(monocline.profile(100_000.0, 20_000.0), 0.0);
        // Halfway across the bend, half the drop; beyond it, all of it.
        assert!((monocline.profile(200_000.0, 20_000.0) + 0.5).abs() < 1.0e-12);
        assert_eq!(monocline.profile(300_000.0, 20_000.0), -1.0);
        assert_eq!(monocline.profile(400_000.0, 49_000.0), -1.0);
        // Steadily down from the hinge seaward.
        let profile: Vec<f64> = (0..=40).map(|k| monocline.profile(100_000.0 + 5_000.0 * k as f64, 0.0)).collect();
        assert!(profile.windows(2).all(|w| w[1] <= w[0]));
        // The same whichever way the hinge is drawn.
        let reversed = Monocline { from: monocline.to, to: monocline.from, ..monocline };
        assert_eq!(reversed.profile(150_000.0, 10_000.0), monocline.profile(150_000.0, 10_000.0));
        // Added to the rift's motion, scaled by the drop.
        let grid = Grid::new(100, 4, 4000.0);
        let rift = Rift::new(&grid, 0.0, 1.0e6, vec![1.0; grid.len()], vec![]).with_monocline(&grid, monocline);
        assert!((rift.fault_motion()[75] + 1000.0).abs() < 1.0e-9);
        assert_eq!(rift.fault_motion()[10], 0.0);
    }

    #[test]
    fn a_fault_drops_its_hanging_wall_and_raises_its_footwall() {
        let fault = Fault {
            from: (5000.0, 0.0),
            to: (5000.0, 10_000.0),
            hanging_wall: (1.0, 0.0),
            throw: 1000.0,
            footwall_ratio: 0.25,
            decay: 2000.0,
        };
        // Right at the trace: the full drop on one side, a quarter of it up
        // on the other.
        assert!((fault.profile(5000.0001, 5000.0) + 1.0).abs() < 1.0e-6);
        assert!((fault.profile(4999.9999, 5000.0) - 0.25).abs() < 1.0e-6);
        // Fading with distance.
        assert!((fault.profile(7000.0, 5000.0) + (-1.0f64).exp()).abs() < 1.0e-12);
        assert!((fault.profile(3000.0, 5000.0) - 0.25 * (-1.0f64).exp()).abs() < 1.0e-12);
    }

    #[test]
    fn rates_add_up_to_the_full_subsidence() {
        let grid = Grid::new(10, 10, 1000.0);
        let beta = vec![2.0; grid.len()];
        let rift = Rift::new(&grid, 1.0e6, 11.0e6, beta, Vec::new());
        let (mut rates, mut push) = (vec![0.0; grid.len()], vec![0.0; grid.len()]);
        let (mut sunk, mut t, dt) = (0.0, 0.0, 50_000.0);
        while t < 11.0e6 {
            rift.rates(t, dt, true, &mut rates, &mut push);
            assert_eq!(push[0], 0.0, "no necking, no push");
            sunk -= rates[0] * dt;
            t += dt;
        }
        assert!((sunk / initial_subsidence(2.0) - 1.0).abs() < 1.0e-9, "{sunk}");
        // A thermal time constant later, 1 - 1/e of the thermal subsidence.
        while t < 11.0e6 + thermal_time() {
            rift.rates(t, dt, true, &mut rates, &mut push);
            sunk -= rates[0] * dt;
            t += dt;
        }
        let expected = initial_subsidence(2.0) + (1.0 - (-1.0f64).exp()) * thermal_subsidence(2.0);
        assert!((sunk / expected - 1.0).abs() < 1.0e-3, "{sunk} vs {expected}");
    }

    /// Necking about a level 20 km down pulls a rift stretched by 2 down
    /// 10 km, and the column pushes back by all but McKenzie's 1.47 km of
    /// it. Where the plate cannot bend the rift simply sinks by that.
    #[test]
    fn necking_pulls_down_and_the_column_pushes_back() {
        let grid = Grid::new(10, 10, 1000.0);
        let rift = Rift::new(&grid, 0.0, 10.0e6, vec![2.0; grid.len()], Vec::new()).with_necking(20_000.0);
        assert!((rift.necking_pull(0) - 10_000.0).abs() < 1.0e-9);
        let (mut rates, mut push) = (vec![0.0; grid.len()], vec![0.0; grid.len()]);
        for flexural in [true, false] {
            let (mut pulled, mut pushed, mut t) = (0.0, 0.0, 0.0);
            while t < 10.0e6 {
                rift.rates(t, 50_000.0, flexural, &mut rates, &mut push);
                pulled -= rates[0] * 50_000.0;
                pushed += push[0] * 50_000.0;
                t += 50_000.0;
            }
            let net = pulled - pushed;
            assert!((net / initial_subsidence(2.0) - 1.0).abs() < 1.0e-9, "net {net}");
            if flexural {
                assert!((pulled - 10_000.0).abs() < 1.0e-6, "pulled {pulled}");
            } else {
                assert_eq!(pushed, 0.0);
            }
        }
    }
}
