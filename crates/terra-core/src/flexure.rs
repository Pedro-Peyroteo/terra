//! How the lithosphere answers a change in load.
//!
//! The crust floats on the mantle. Take weight off it and it rises; add
//! weight and it sinks. If the lithosphere had no strength each column would
//! answer on its own (Airy isostasy). In fact it behaves as an elastic plate
//! that bends: a load is carried partly by the plate, and the response is
//! spread over a wide area around it. The thin-plate equation,
//!
//! ```text
//! D * laplacian(laplacian(w)) + rho_m * g * w = q,   D = E * Te^3 / (12 (1 - nu^2))
//! ```
//!
//! turns into a simple filter when the load `q` is split into waves: a wave of
//! wavenumber `k` is answered with a fraction `1 / (1 + (alpha k)^4)` of the
//! Airy response, where `alpha = (D / (rho_m g))^(1/4)` is the flexural
//! parameter. Broad loads are fully compensated; loads narrower than a few
//! `alpha` are held up by the plate and hardly compensated at all.
//!
//! The map is extended by mirror images of itself, which amounts to assuming
//! that the land beyond each edge is, on average, like the land inside it.
//! The response is smooth, so it is solved on a coarse grid and interpolated.

use crate::Grid;

/// Young's modulus of the lithosphere, Pa.
pub const YOUNG: f64 = 7.0e10;
/// Poisson's ratio of the lithosphere.
pub const POISSON: f64 = 0.25;
/// Density of the mantle that flows in beneath the plate, kg/m³.
pub const MANTLE_DENSITY: f64 = 3300.0;
/// Gravity, m/s².
pub const GRAVITY: f64 = 9.81;

/// Most coarse cells along either side of the map.
const MAX_COARSE: usize = 64;

/// The flexural parameter `alpha` in metres for a plate of elastic thickness
/// `te` metres: the distance over which the plate spreads a load.
pub fn flexural_parameter(te: f64) -> f64 {
    let rigidity = YOUNG * te.powi(3) / (12.0 * (1.0 - POISSON * POISSON));
    (rigidity / (MANTLE_DENSITY * GRAVITY)).powf(0.25)
}

/// Fraction of the Airy response that a load of wavelength `wavelength`
/// metres draws from a plate of elastic thickness `te` metres.
pub fn compensation(te: f64, wavelength: f64) -> f64 {
    let ak = flexural_parameter(te) * 2.0 * std::f64::consts::PI / wavelength;
    1.0 / (1.0 + ak.powi(4))
}

/// Solves the plate's response on one grid; reusable from step to step.
pub struct Flexure {
    /// Coarse grid dimensions.
    cx: usize,
    cy: usize,
    /// `cos(pi p (i + 1/2) / n)` for each wave `p` and coarse cell `i`.
    cos_x: Vec<f64>,
    cos_y: Vec<f64>,
    /// Response fraction for each pair of waves, for elastic thickness `filter_te`.
    filter: Vec<f64>,
    filter_te: f64,
    coarse: Vec<f64>,
    count: Vec<f64>,
    work: Vec<f64>,
    spectrum: Vec<f64>,
}

impl Flexure {
    pub fn new(grid: &Grid) -> Self {
        let (cx, cy) = (grid.nx.min(MAX_COARSE), grid.ny.min(MAX_COARSE));
        let table = |n: usize| -> Vec<f64> {
            (0..n * n)
                .map(|k| {
                    let (p, i) = (k / n, k % n);
                    (std::f64::consts::PI * p as f64 * (i as f64 + 0.5) / n as f64).cos()
                })
                .collect()
        };
        Self {
            cx,
            cy,
            cos_x: table(cx),
            cos_y: table(cy),
            filter: vec![1.0; cx * cy],
            filter_te: f64::NAN,
            coarse: vec![0.0; cx * cy],
            count: vec![0.0; cx * cy],
            work: vec![0.0; cx * cy],
            spectrum: vec![0.0; cx * cy],
        }
    }

    /// The plate's response to a load, as a fraction of Airy isostasy.
    ///
    /// `load` gives the thickness of rock removed from each cell (negative
    /// where it was added). `out` receives the thickness of Airy response
    /// drawn at each cell: equal to `load` for a strengthless plate, and to
    /// the mean of `load` everywhere for a perfectly rigid one. Multiply by
    /// the crust-to-mantle density ratio for the actual uplift.
    pub fn respond(&mut self, grid: &Grid, te: f64, load: &[f64], out: &mut [f64]) {
        assert_eq!(load.len(), grid.len());
        assert_eq!(out.len(), grid.len());
        if te.is_infinite() {
            // A rigid plate moves as one.
            let mean = load.iter().sum::<f64>() / load.len() as f64;
            out.fill(mean);
            return;
        }
        let (nx, ny, cx, cy) = (grid.nx, grid.ny, self.cx, self.cy);
        if te != self.filter_te {
            let alpha = flexural_parameter(te.max(0.0));
            let (lx, ly) = grid.extent();
            for q in 0..cy {
                for p in 0..cx {
                    let kx = std::f64::consts::PI * p as f64 / lx;
                    let ky = std::f64::consts::PI * q as f64 / ly;
                    let ak2 = alpha * alpha * (kx * kx + ky * ky);
                    self.filter[q * cx + p] = 1.0 / (1.0 + ak2 * ak2);
                }
            }
            self.filter_te = te;
        }

        // Average the load onto the coarse grid.
        self.coarse.fill(0.0);
        self.count.fill(0.0);
        for j in 0..ny {
            let row = (j * cy / ny) * cx;
            for i in 0..nx {
                let c = row + i * cx / nx;
                self.coarse[c] += load[j * nx + i];
                self.count[c] += 1.0;
            }
        }
        for c in 0..cx * cy {
            self.coarse[c] /= self.count[c];
        }

        // Split into cosine waves (which mirror the map at its edges), scale
        // each wave by the plate's response to it, and put them back together.
        for j in 0..cy {
            for p in 0..cx {
                let wave = &self.cos_x[p * cx..(p + 1) * cx];
                let row = &self.coarse[j * cx..(j + 1) * cx];
                self.work[j * cx + p] = row.iter().zip(wave).map(|(f, c)| f * c).sum();
            }
        }
        for q in 0..cy {
            for p in 0..cx {
                let mut sum = 0.0;
                for j in 0..cy {
                    sum += self.work[j * cx + p] * self.cos_y[q * cy + j];
                }
                self.spectrum[q * cx + p] = sum * self.filter[q * cx + p];
            }
        }
        for q in 0..cy {
            for i in 0..cx {
                let mut sum = 0.5 * self.spectrum[q * cx];
                for p in 1..cx {
                    sum += self.spectrum[q * cx + p] * self.cos_x[p * cx + i];
                }
                self.work[q * cx + i] = sum * 2.0 / cx as f64;
            }
        }
        for j in 0..cy {
            for i in 0..cx {
                let mut sum = 0.5 * self.work[i];
                for q in 1..cy {
                    sum += self.work[q * cx + i] * self.cos_y[q * cy + j];
                }
                self.coarse[j * cx + i] = sum * 2.0 / cy as f64;
            }
        }

        // Interpolate back between coarse cell centres.
        let locate = |fine: usize, n: usize, c: usize| {
            let u = ((fine as f64 + 0.5) * c as f64 / n as f64 - 0.5).clamp(0.0, c as f64 - 1.0);
            let low = (u.floor() as usize).min(c.saturating_sub(2));
            (low, (low + 1).min(c - 1), u - low as f64)
        };
        for j in 0..ny {
            let (j0, j1, ty) = locate(j, ny, cy);
            for i in 0..nx {
                let (i0, i1, tx) = locate(i, nx, cx);
                let north = self.coarse[j0 * cx + i0] * (1.0 - tx) + self.coarse[j0 * cx + i1] * tx;
                let south = self.coarse[j1 * cx + i0] * (1.0 - tx) + self.coarse[j1 * cx + i1] * tx;
                out[j * nx + i] = north * (1.0 - ty) + south * ty;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn respond(grid: &Grid, te: f64, load: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; grid.len()];
        Flexure::new(grid).respond(grid, te, load, &mut out);
        out
    }

    #[test]
    fn the_flexural_parameter_matches_a_hand_calculation() {
        // Te = 20 km: D = 7e10 * 8e12 / 11.25 = 4.98e22 N m;
        // alpha = (4.98e22 / (3300 * 9.81))^(1/4) = 35.2 km.
        let alpha = flexural_parameter(20_000.0);
        assert!((alpha / 35_200.0 - 1.0).abs() < 0.01, "alpha = {alpha}");
        assert_eq!(flexural_parameter(0.0), 0.0);
    }

    #[test]
    fn a_uniform_load_is_fully_compensated_whatever_the_plate() {
        let grid = Grid::new(96, 80, 500.0);
        let load = vec![3.5; grid.len()];
        for te in [0.0, 5_000.0, 40_000.0, f64::INFINITY] {
            for value in respond(&grid, te, &load) {
                assert!((value - 3.5).abs() < 1.0e-9, "Te {te}: {value}");
            }
        }
    }

    #[test]
    fn a_rigid_plate_moves_as_one() {
        let grid = Grid::new(40, 40, 1000.0);
        let load: Vec<f64> = (0..grid.len()).map(|i| (i % 40) as f64).collect();
        for value in respond(&grid, f64::INFINITY, &load) {
            assert_eq!(value, 19.5);
        }
    }

    /// A load in the shape of a single wave is answered by the same wave,
    /// scaled by `1 / (1 + (alpha k)^4)`: the textbook plate response.
    #[test]
    fn a_wave_is_compensated_by_the_analytic_fraction() {
        // 64 cells, so the coarse grid is the grid itself.
        let grid = Grid::new(64, 64, 2000.0);
        let (lx, _) = grid.extent();
        for te in [0.0, 3_000.0, 10_000.0, 30_000.0] {
            for waves in [1usize, 2, 5] {
                // `waves` half-wavelengths across the map: mirror-symmetric.
                let shape = |i: usize| {
                    let x = ((i % 64) as f64 + 0.5) * grid.dx;
                    (std::f64::consts::PI * waves as f64 * x / lx).cos()
                };
                let load: Vec<f64> = (0..grid.len()).map(|i| 10.0 + 4.0 * shape(i)).collect();
                let expected = compensation(te, 2.0 * lx / waves as f64);
                let out = respond(&grid, te, &load);
                for i in 0..grid.len() {
                    let want = 10.0 + 4.0 * expected * shape(i);
                    assert!(
                        (out[i] - want).abs() < 1.0e-9,
                        "Te {te}, {waves} half-waves, cell {i}: {} vs {want}",
                        out[i]
                    );
                }
            }
        }
        // A sanity check on the numbers themselves: a 30 km plate barely
        // answers a 50 km wave but almost fully answers a 1000 km one.
        assert!(compensation(30_000.0, 50_000.0) < 0.01);
        assert!(compensation(30_000.0, 1_000_000.0) > 0.95);
    }

    #[test]
    fn a_strengthless_plate_answers_each_place_on_its_own() {
        let grid = Grid::new(64, 48, 1500.0);
        let load: Vec<f64> = (0..grid.len())
            .map(|i| ((i % 64) as f64 * 0.37).sin() * 5.0 + (i / 64) as f64 * 0.2)
            .collect();
        let out = respond(&grid, 0.0, &load);
        for i in 0..grid.len() {
            assert!((out[i] - load[i]).abs() < 1.0e-9);
        }
    }

    #[test]
    fn a_narrow_load_is_spread_wide_and_nothing_is_lost() {
        // Finer than the coarse grid, so this also exercises the averaging
        // down and interpolating back.
        let grid = Grid::new(256, 256, 800.0);
        let centre = grid.idx(128, 128);
        let mut load = vec![0.0; grid.len()];
        for dy in 0..16 {
            for dx in 0..16 {
                load[centre + dy * 256 + dx] = 100.0;
            }
        }
        let out = respond(&grid, 25_000.0, &load);
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        assert!((mean(&out) / mean(&load) - 1.0).abs() < 1.0e-3);
        // Under the load the plate gives far less than Airy would, and far
        // away it still gives something.
        assert!(out[centre + 8 * 256 + 8] < 10.0, "under the load: {}", out[centre + 8 * 256 + 8]);
        assert!(out[grid.idx(20, 20)] > 0.0);
        let (lowest, highest) =
            out.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| (lo.min(v), hi.max(v)));
        assert!(highest - lowest < 5.0, "the response should be smooth: {lowest} to {highest}");
    }
}
