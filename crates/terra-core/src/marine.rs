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
//! over the sea cells, solved by conjugate gradients. Land cells and the
//! edges of the map are walls that nothing crosses; open-ocean cells keep
//! their floor, and whatever diffuses into them leaves the map. The sum of
//! the equations shows that the sediment added is exactly what the sea floor
//! gained plus what reached the open ocean, which is how the model accounts
//! for it.

use crate::Grid;

/// The four neighbours used by the sea-floor Laplacian.
const SIDES: [(i32, i32); 4] = [(1, 0), (-1, 0), (0, 1), (0, -1)];

/// The conjugate-gradient solve stops when the residual has fallen to this
/// fraction of the right-hand side.
const TOLERANCE: f64 = 1.0e-13;
const MAX_ITERATIONS: usize = 20_000;

/// Scratch space for the marine step, reusable from step to step.
pub struct Marine {
    /// For each cell, its place among the unknowns, or `u32::MAX`.
    index: Vec<u32>,
    cells: Vec<u32>,
    diagonal: Vec<f64>,
    rhs: Vec<f64>,
    x: Vec<f64>,
    residual: Vec<f64>,
    direction: Vec<f64>,
    product: Vec<f64>,
    preconditioned: Vec<f64>,
    /// Iterations the last solve took.
    pub iterations: usize,
}

impl Marine {
    pub fn new(cells: usize) -> Self {
        Self {
            index: vec![u32::MAX; cells],
            cells: Vec::new(),
            diagonal: Vec::new(),
            rhs: Vec::new(),
            x: Vec::new(),
            residual: Vec::new(),
            direction: Vec::new(),
            product: Vec::new(),
            preconditioned: Vec::new(),
            iterations: 0,
        }
    }

    /// One implicit step of sea-floor diffusion with `r = D dt / dx²`.
    ///
    /// `sea` marks cells under the sea, `open` the open-ocean cells among
    /// them (whose floor is held), and `supply` the thickness of sediment
    /// arriving at each cell this step. Sea cells that are not open are
    /// updated in `z`. Returns the thickness, summed over cells, that left
    /// through the open ocean, including any supply delivered straight to it.
    pub fn step(
        &mut self,
        grid: &Grid,
        z: &mut [f64],
        sea: &[bool],
        open: &[bool],
        supply: &[f64],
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
        if m == 0 {
            return out;
        }
        if r <= 0.0 {
            // No spreading: sediment stays where it arrives.
            for &c in &self.cells {
                z[c as usize] += supply[c as usize];
            }
            self.iterations = 0;
            return out;
        }

        // Diagonal and right-hand side.
        self.diagonal.clear();
        self.rhs.clear();
        for &c in &self.cells {
            let c = c as usize;
            let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
            let mut diagonal = 1.0;
            let mut rhs = z[c] + supply[c];
            for &(dx, dy) in &SIDES {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    continue;
                }
                let j = (y * nx + x) as usize;
                if sea[j] {
                    diagonal += r;
                    if open[j] {
                        rhs += r * z[j];
                    }
                }
            }
            self.diagonal.push(diagonal);
            self.rhs.push(rhs);
        }

        // Jacobi-preconditioned conjugate gradients, from the sea floor
        // plus its supply.
        self.x.clear();
        self.x.extend(self.cells.iter().map(|&c| z[c as usize] + supply[c as usize]));
        self.resize(m);
        self.apply(grid, sea, r);
        for k in 0..m {
            self.residual[k] = self.rhs[k] - self.product[k];
            self.preconditioned[k] = self.residual[k] / self.diagonal[k];
        }
        self.direction.copy_from_slice(&self.preconditioned);
        let target = TOLERANCE * dot(&self.rhs, &self.rhs).sqrt();
        let mut rz = dot(&self.residual, &self.preconditioned);
        self.iterations = 0;
        while dot(&self.residual, &self.residual).sqrt() > target && self.iterations < MAX_ITERATIONS {
            self.iterations += 1;
            let saved = std::mem::take(&mut self.x);
            self.x = self.direction.clone();
            self.apply(grid, sea, r);
            self.x = saved;
            let alpha = rz / dot(&self.direction, &self.product);
            for k in 0..m {
                self.x[k] += alpha * self.direction[k];
                self.residual[k] -= alpha * self.product[k];
                self.preconditioned[k] = self.residual[k] / self.diagonal[k];
            }
            let next = dot(&self.residual, &self.preconditioned);
            let beta = next / rz;
            rz = next;
            for k in 0..m {
                self.direction[k] = self.preconditioned[k] + beta * self.direction[k];
            }
        }

        // What crossed into the open ocean, then the new sea floor.
        for (k, &c) in self.cells.iter().enumerate() {
            let c = c as usize;
            let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
            for &(dx, dy) in &SIDES {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    continue;
                }
                let j = (y * nx + x) as usize;
                if open[j] {
                    out += r * (self.x[k] - z[j]);
                }
            }
        }
        for (k, &c) in self.cells.iter().enumerate() {
            z[c as usize] = self.x[k];
        }
        out
    }

    fn resize(&mut self, m: usize) {
        for v in [&mut self.residual, &mut self.direction, &mut self.product, &mut self.preconditioned] {
            v.clear();
            v.resize(m, 0.0);
        }
    }

    /// `product = A x` over the unknowns: the diagonal, minus `r` for each
    /// neighbouring unknown.
    fn apply(&mut self, grid: &Grid, sea: &[bool], r: f64) {
        let (nx, ny) = (grid.nx as i32, grid.ny as i32);
        for (k, &c) in self.cells.iter().enumerate() {
            let c = c as usize;
            let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
            let mut sum = self.diagonal[k] * self.x[k];
            for &(dx, dy) in &SIDES {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    continue;
                }
                let j = (y * nx + x) as usize;
                if sea[j] {
                    let l = self.index[j];
                    if l != u32::MAX {
                        sum -= r * self.x[l as usize];
                    }
                }
            }
            self.product[k] = sum;
        }
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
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
            let out = marine.step(&grid, &mut z, &sea, &open, &supply, r);
            let eigen = 2.0 * (1.0 - (std::f64::consts::PI * waves as f64 / 64.0).cos());
            let factor = 1.0 / (1.0 + r * eigen);
            for i in 0..n {
                let want = -200.0 + 30.0 * factor * shape(i);
                assert!((z[i] - want).abs() < 1.0e-8, "{waves} waves, r {r}, cell {i}: {} vs {want}", z[i]);
            }
            assert_eq!(out, 0.0, "nothing leaves a sea with no open ocean");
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
        let out = marine.step(&grid, &mut z, &sea, &open, &supply, 25.0);

        let gained: f64 = (0..n).filter(|&i| sea[i] && !open[i]).map(|i| z[i] - before[i]).sum();
        let supplied: f64 = supply.iter().sum();
        assert!(out > 0.0 && out < supplied);
        assert!(((gained + out) / supplied - 1.0).abs() < 1.0e-10, "gained {gained} + out {out} vs {supplied}");
        for i in 0..n {
            if !sea[i] || open[i] {
                assert_eq!(z[i], before[i], "land and open ocean keep their floor");
            }
        }
        // Spread well away from the mouths, deepest change nearest them.
        assert!(z[15 * 40 + 9] - before[15 * 40 + 9] > z[15 * 40 + 20] - before[15 * 40 + 20]);
        assert!(z[15 * 40 + 20] > before[15 * 40 + 20]);
    }
}
