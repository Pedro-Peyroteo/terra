//! Hillslopes: landslides, and the texture of the rock they are cut in.
//!
//! Where rock is uplifted or undercut faster than soil creep can carry it
//! away, slopes steepen until they fail. Across rapidly rising ranges this
//! holds mean hillslope angles near a threshold of about 30 to 35 degrees,
//! whatever the erosion rate (Burbank et al. 1996; Montgomery & Brandon
//! 2002). The model enforces that threshold directly: after uplift, any
//! slope between neighbouring cells steeper than the critical gradient fails,
//! and its debris is handed to the rivers.
//!
//! The lowered surface is the highest one lying nowhere above the old
//! surface and nowhere steeper than the threshold. It is found exactly, in
//! one pass, by growing outward from the lowest cells in order of height
//! (Dijkstra's method), much as the depression filling grows from the
//! outlets.

use crate::flow::NEIGHBOURS;
use crate::noise;
use crate::Grid;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

#[derive(Clone, Copy, PartialEq)]
struct Low {
    z: f64,
    i: u32,
}

impl Eq for Low {}

impl Ord for Low {
    // Reversed so `BinaryHeap` pops the lowest first.
    fn cmp(&self, other: &Self) -> Ordering {
        other.z.total_cmp(&self.z).then_with(|| other.i.cmp(&self.i))
    }
}

impl PartialOrd for Low {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Scratch space for [`Landslides::trim`], reusable from step to step.
pub struct Landslides {
    heap: BinaryHeap<Low>,
    done: Vec<bool>,
}

impl Landslides {
    pub fn new(cells: usize) -> Self {
        Self { heap: BinaryHeap::with_capacity(cells), done: vec![false; cells] }
    }

    /// Lower `z` so that no slope between neighbours exceeds `critical`
    /// (rise over run), keeping every cell as high as that allows. `fixed`
    /// cells never move but still hold up their neighbours. The depth
    /// removed from each cell is written to `removed`.
    ///
    /// Cells are settled from the lowest up, each lowering any neighbour
    /// standing more than the threshold above it. Only a cell at the foot
    /// of a link already too steep, or one that has just been lowered, can
    /// lower a neighbour, so the queue starts from those feet alone and
    /// reaches only the cells it lowers: the same result as settling every
    /// cell, at a fraction of the cost where few slopes fail.
    pub fn trim(
        &mut self,
        grid: &Grid,
        z: &mut [f64],
        fixed: &[bool],
        critical: f64,
        removed: &mut [f64],
    ) {
        removed.fill(0.0);
        if !(critical.is_finite() && critical > 0.0) {
            return;
        }
        let (nx, ny) = (grid.nx as i32, grid.ny as i32);
        self.done.fill(false);
        self.heap.clear();
        for c in 0..z.len() {
            let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
            let foot = NEIGHBOURS.iter().any(|&(dx, dy, len, _)| {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    return false;
                }
                let j = (y * nx + x) as usize;
                !fixed[j] && z[j] > z[c] + critical * len * grid.dx
            });
            if foot {
                self.heap.push(Low { z: z[c], i: c as u32 });
            }
        }
        while let Some(Low { z: level, i }) = self.heap.pop() {
            let c = i as usize;
            if self.done[c] || level > z[c] {
                continue;
            }
            self.done[c] = true;
            let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
            for &(dx, dy, len, _) in &NEIGHBOURS {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    continue;
                }
                let j = (y * nx + x) as usize;
                if self.done[j] || fixed[j] {
                    continue;
                }
                let highest = level + critical * len * grid.dx;
                if highest < z[j] {
                    removed[j] += z[j] - highest;
                    z[j] = highest;
                    self.heap.push(Low { z: highest, i: j as u32 });
                }
            }
        }
    }
}

/// A multiplier on erodibility for each cell: rock that is more fractured or
/// weathered in some places than others. Its natural log is a smooth random
/// field with zero mean and standard deviation `strength` over the map,
/// varying over distances of about `scale` metres. `strength` 0 gives 1
/// everywhere.
pub fn texture(grid: &Grid, strength: f64, scale: f64, seed: u64) -> Vec<f64> {
    let n = grid.len();
    if strength <= 0.0 || scale <= 0.0 {
        return vec![1.0; n];
    }
    let cells = scale / grid.dx;
    let field: Vec<f64> = (0..n)
        .map(|i| {
            let (x, y) = ((i % grid.nx) as f64, (i / grid.nx) as f64);
            noise::fbm(x / cells, y / cells, 4, seed ^ 0x7E57_0000)
        })
        .collect();
    let mean = field.iter().sum::<f64>() / n as f64;
    let spread = (field.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / n as f64).sqrt();
    if spread == 0.0 {
        return vec![1.0; n];
    }
    field.iter().map(|v| (strength * (v - mean) / spread).exp()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The plain algorithm, settling every cell from the lowest up: the
    /// reference the seeded one must match.
    fn trim_everywhere(grid: &Grid, z: &mut [f64], fixed: &[bool], critical: f64) {
        let (nx, ny) = (grid.nx as i32, grid.ny as i32);
        let mut done = vec![false; z.len()];
        let mut heap: BinaryHeap<Low> = z.iter().enumerate().map(|(i, &h)| Low { z: h, i: i as u32 }).collect();
        while let Some(Low { z: level, i }) = heap.pop() {
            let c = i as usize;
            if done[c] || level > z[c] {
                continue;
            }
            done[c] = true;
            let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
            for &(dx, dy, len, _) in &NEIGHBOURS {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    continue;
                }
                let j = (y * nx + x) as usize;
                if done[j] || fixed[j] {
                    continue;
                }
                let highest = level + critical * len * grid.dx;
                if highest < z[j] {
                    z[j] = highest;
                    heap.push(Low { z: highest, i: j as u32 });
                }
            }
        }
    }

    /// Starting only from the feet of steep links gives exactly what
    /// settling every cell gives, on rough ground with some cells fixed.
    #[test]
    fn starting_from_steep_links_matches_settling_every_cell() {
        let grid = Grid::new(80, 60, 100.0);
        let n = grid.len();
        let rough: Vec<f64> = (0..n)
            .map(|i| {
                let (x, y) = ((i % 80) as f64, (i / 80) as f64);
                600.0 * noise::fbm(x / 15.0, y / 15.0, 5, 9) + 40.0 * noise::white(i % 80, i / 80, 3)
            })
            .collect();
        let fixed: Vec<bool> = (0..n).map(|i| i % 80 == 0 || i / 80 == 59).collect();
        for critical in [0.3, 0.65, 2.0] {
            let mut reference = rough.clone();
            trim_everywhere(&grid, &mut reference, &fixed, critical);
            let mut z = rough.clone();
            let mut removed = vec![0.0; n];
            Landslides::new(n).trim(&grid, &mut z, &fixed, critical, &mut removed);
            assert_eq!(z, reference, "threshold {critical}");
            assert!(z.iter().zip(&rough).zip(&removed).all(|((a, b), r)| (b - a - r).abs() < 1.0e-9));
        }
    }

    /// No slope steeper than `critical`, except down from a fixed cell,
    /// which landslides cannot lower.
    fn slopes_ok(grid: &Grid, z: &[f64], fixed: &[bool], critical: f64) -> bool {
        let (nx, ny) = (grid.nx as i32, grid.ny as i32);
        (0..grid.len()).filter(|&i| !fixed[i]).all(|i| {
            let (cx, cy) = ((i as i32) % nx, (i as i32) / nx);
            NEIGHBOURS.iter().all(|&(dx, dy, len, _)| {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    return true;
                }
                let j = (y * nx + x) as usize;
                (z[i] - z[j]) <= critical * len * grid.dx + 1.0e-9
            })
        })
    }

    #[test]
    fn landslides_leave_no_slope_steeper_than_the_threshold() {
        let grid = Grid::new(60, 50, 100.0);
        let n = grid.len();
        // Rough, steep ground: a spike, a cliff, and noise.
        let original: Vec<f64> = (0..n)
            .map(|i| {
                let (x, y) = (i % 60, i / 60);
                let mut h = 500.0 * noise::fbm(x as f64 / 6.0, y as f64 / 6.0, 4, 3);
                if x > 40 {
                    h += 400.0;
                }
                if (x, y) == (20, 20) {
                    h += 3000.0;
                }
                h
            })
            .collect();
        let fixed: Vec<bool> = (0..n).map(|i| i % 60 == 0).collect();
        let critical = 0.7;
        let mut z = original.clone();
        let mut removed = vec![0.0; n];
        Landslides::new(n).trim(&grid, &mut z, &fixed, critical, &mut removed);

        assert!(!slopes_ok(&grid, &original, &fixed, critical), "the test needs steep ground");
        assert!(slopes_ok(&grid, &z, &fixed, critical));
        for i in 0..n {
            assert!(z[i] <= original[i]);
            assert!((original[i] - z[i] - removed[i]).abs() < 1.0e-9);
            if fixed[i] {
                assert_eq!(z[i], original[i]);
            }
        }
        // As high as the threshold allows: every lowered cell sits exactly
        // at the threshold above some neighbour.
        let (nx, ny) = (60i32, 50i32);
        for i in 0..n {
            if removed[i] > 1.0e-9 {
                let (cx, cy) = ((i as i32) % nx, (i as i32) / nx);
                let resting = NEIGHBOURS.iter().any(|&(dx, dy, len, _)| {
                    let (x, y) = (cx + dx, cy + dy);
                    x >= 0 && y >= 0 && x < nx && y < ny && {
                        let j = (y * nx + x) as usize;
                        (z[i] - z[j] - critical * len * grid.dx).abs() < 1.0e-9
                    }
                });
                assert!(resting, "cell {i} was lowered further than it needed to be");
            }
        }
    }

    #[test]
    fn gentle_ground_is_left_alone() {
        let grid = Grid::new(30, 30, 200.0);
        let original: Vec<f64> = (0..grid.len()).map(|i| 0.1 * 200.0 * (i % 30) as f64).collect();
        let mut z = original.clone();
        let mut removed = vec![0.0; grid.len()];
        Landslides::new(grid.len()).trim(&grid, &mut z, &vec![false; grid.len()], 0.7, &mut removed);
        assert_eq!(z, original);
        assert!(removed.iter().all(|&r| r == 0.0));
        // And an infinite threshold switches landslides off.
        let mut steep: Vec<f64> = (0..grid.len()).map(|i| 1000.0 * (i % 30) as f64).collect();
        let copy = steep.clone();
        Landslides::new(grid.len()).trim(&grid, &mut steep, &vec![false; grid.len()], f64::INFINITY, &mut removed);
        assert_eq!(steep, copy);
    }

    #[test]
    fn rock_texture_has_the_requested_spread() {
        let grid = Grid::new(128, 96, 250.0);
        let t = texture(&grid, 0.5, 3000.0, 9);
        let logs: Vec<f64> = t.iter().map(|v| v.ln()).collect();
        let mean = logs.iter().sum::<f64>() / logs.len() as f64;
        let sd = (logs.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / logs.len() as f64).sqrt();
        assert!(mean.abs() < 1.0e-12, "geometric mean should be 1: log mean {mean}");
        assert!((sd - 0.5).abs() < 1.0e-12, "spread {sd}");
        // Smooth: neighbours are far more alike than cells far apart.
        let near: f64 = (0..grid.len() - 1).map(|i| (logs[i] - logs[i + 1]).abs()).sum::<f64>();
        let far: f64 = (0..grid.len() - 60).map(|i| (logs[i] - logs[i + 60]).abs()).sum::<f64>();
        assert!(near * 3.0 < far, "near {near}, far {far}");
        assert!(texture(&grid, 0.0, 3000.0, 9).iter().all(|&v| v == 1.0));
    }
}
