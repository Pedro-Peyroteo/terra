//! Landscape evolution model.
//!
//! The model evolves a gridded land surface `z(x, y, t)` over geological time:
//!
//! ```text
//! dz/dt = U  -  K (A/A0)^m S^n  +  D laplacian(z)
//!         |     |                  +-- hillslope creep (linear diffusion)
//!         |     +-- river incision (stream-power law, detachment-limited)
//!         +-- rock uplift
//! ```
//!
//! * Flow is routed by steepest descent (D8) over a depression-filled copy of
//!   the surface (Priority-Flood+epsilon, Barnes et al. 2014), so every cell drains
//!   to a base-level cell.
//! * Incision is integrated implicitly in downstream-to-upstream order
//!   (Braun & Willett 2013), which is unconditionally stable and lets a step
//!   span tens of thousands of years.
//! * Erodibility `K` comes from the material at the top of each cell's
//!   column: beds deposited during the run, then bedrock layers tracked in a
//!   rock-fixed frame so they are exhumed as the surface erodes into them.
//! * Material moved by hillslope creep is laid down as sediment.
//!
//! Units are metres and years throughout.

pub mod climate;
mod coarse;
pub mod flexure;
pub mod flood;
pub mod flow;
pub mod glacier;
pub mod hillslope;
pub mod lava;
pub mod marine;
mod maths;
pub mod model;
pub mod rift;
pub mod noise;
pub mod scenario;
pub mod sea;
pub mod strat;

pub use flow::Flow;
pub use model::{Model, Params, Stats};
pub use scenario::Scenario;
pub use lava::{Fissure, Volcanism};
pub use strat::{Bed, Cover, Dyke, Layer, Material, Stratigraphy};

/// Reference drainage area (1 square km) used to normalise the stream-power law, so
/// erodibility has units of m/yr regardless of the exponent `m`.
///
/// For the common `m = 0.5`, a literature erodibility `K_lit` (per year) converts
/// as `K = K_lit * sqrt(A0) = 1000 * K_lit`.
pub const A0: f64 = 1.0e6;

/// A regular square grid. Cell `(x, y)` is stored at index `y * nx + x`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    pub nx: usize,
    pub ny: usize,
    /// Cell size in metres.
    pub dx: f64,
}

impl Grid {
    pub fn new(nx: usize, ny: usize, dx: f64) -> Self {
        assert!(nx >= 3 && ny >= 3, "grid must be at least 3x3");
        assert!(dx > 0.0);
        Self { nx, ny, dx }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.nx * self.ny
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        false
    }

    #[inline]
    pub fn idx(&self, x: usize, y: usize) -> usize {
        y * self.nx + x
    }

    #[inline]
    pub fn xy(&self, i: usize) -> (usize, usize) {
        (i % self.nx, i / self.nx)
    }

    /// Physical width and height in metres.
    pub fn extent(&self) -> (f64, f64) {
        (self.nx as f64 * self.dx, self.ny as f64 * self.dx)
    }
}
