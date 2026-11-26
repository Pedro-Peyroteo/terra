//! The sea: its level through time, and which land it covers.
//!
//! Sea level is built from three parts:
//!
//! * a constant level relative to the starting coastline;
//! * a long-term highstand, a bell-shaped rise and fall over tens of
//!   millions of years, of the kind long-term reconstructions show for the
//!   Late Cretaceous (estimates of its height range from about 100 to 250 m
//!   above today, depending on the study);
//! * glacial cycles, in which sea level falls as ice sheets grow and rises
//!   as they melt.
//!
//! A model step is often longer than a glacial cycle (100 kyr). Sampling a
//! cycle once per step would alias it into a false, slower pattern, so the
//! cycle is averaged over each step instead: with long steps the land sees
//! the cycle's mean, and only steps much shorter than the cycle resolve it.

use crate::flow::NEIGHBOURS;

/// Density of sea water, kg/m³ (lake water is counted the same).
pub const WATER_DENSITY: f64 = 1030.0;
use crate::Grid;
use std::f64::consts::TAU;

/// Mean, over the interval `[from, from + dt]`, of the glacial phase
///
/// ```text
/// g(t) = (1 - cos(2 pi (t - start) / period)) / 2
/// ```
///
/// which is 0 in an interglacial and 1 at a glacial maximum. Cycles begin at
/// model time `start`; before then `g` is 0.
pub fn glacial_phase_mean(from: f64, dt: f64, start: f64, period: f64) -> f64 {
    if period <= 0.0 || dt <= 0.0 {
        return 0.0;
    }
    let (a, b) = (from.max(start) - start, from + dt - start);
    if b <= a {
        return 0.0;
    }
    let w = TAU / period;
    let integral = 0.5 * ((b - a) - ((w * b).sin() - (w * a).sin()) / w);
    integral / dt
}

/// A bell-shaped highstand of `height` metres, peaking at model time `peak`
/// with standard deviation `width` years.
pub fn highstand(t: f64, height: f64, peak: f64, width: f64) -> f64 {
    if height == 0.0 || width <= 0.0 {
        return 0.0;
    }
    let d = (t - peak) / width;
    height * (-0.5 * d * d).exp()
}

/// Mark as sea every `ocean` cell, and every cell joined to one through
/// cells lying below sea `level`. Land below sea level that the sea cannot
/// reach stays land: a basin or a lake.
pub fn flood(
    grid: &Grid,
    z: &[f64],
    ocean: &[bool],
    level: f64,
    sea: &mut [bool],
    stack: &mut Vec<u32>,
) {
    let (nx, ny) = (grid.nx as i32, grid.ny as i32);
    stack.clear();
    for i in 0..grid.len() {
        sea[i] = ocean[i];
        if ocean[i] {
            stack.push(i as u32);
        }
    }
    while let Some(c) = stack.pop() {
        let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
        for &(dx, dy, _, _) in &NEIGHBOURS {
            let (x, y) = (cx + dx, cy + dy);
            if x < 0 || y < 0 || x >= nx || y >= ny {
                continue;
            }
            let j = (y * nx + x) as usize;
            if !sea[j] && z[j] < level {
                sea[j] = true;
                stack.push(j as u32);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_step_mean_of_the_cycle_matches_numerical_averaging() {
        let period = 100_000.0;
        for (from, dt, start) in [
            (0.0, 1_000.0, 0.0),
            (23_000.0, 7_000.0, 0.0),
            (40_000.0, 250_000.0, 0.0),
            (90_000.0, 30_000.0, 100_000.0),
            (0.0, 50_000.0, 1.0e6),
        ] {
            let steps = 200_000;
            let mut sum = 0.0;
            for s in 0..steps {
                let t = from + dt * (s as f64 + 0.5) / steps as f64;
                if t >= start {
                    sum += 0.5 * (1.0 - (TAU * (t - start) / period).cos());
                }
            }
            let numeric = sum / steps as f64;
            let exact = glacial_phase_mean(from, dt, start, period);
            assert!((exact - numeric).abs() < 1.0e-6, "{from} + {dt}: {exact} vs {numeric}");
        }
        // Over whole cycles the mean is a half, and a step exactly as long as
        // the cycle sees no cycle at all.
        for k in 0..5 {
            let from = 12_345.0 * k as f64;
            assert!((glacial_phase_mean(from, period, 0.0, period) - 0.5).abs() < 1.0e-12);
        }
        // Short steps follow the curve: a glacial maximum at half a period.
        assert!(glacial_phase_mean(49_500.0, 1_000.0, 0.0, period) > 0.999);
        assert!(glacial_phase_mean(0.0, 1_000.0, 0.0, period) < 0.001);
    }

    #[test]
    fn a_highstand_is_a_bell() {
        assert_eq!(highstand(60.0e6, 150.0, 60.0e6, 20.0e6), 150.0);
        let one_width = highstand(80.0e6, 150.0, 60.0e6, 20.0e6);
        assert!((one_width / 150.0 - (-0.5f64).exp()).abs() < 1.0e-12);
        assert_eq!(highstand(0.0, 0.0, 60.0e6, 20.0e6), 0.0);
    }

    #[test]
    fn the_sea_floods_what_it_can_reach_and_nothing_else() {
        // A coast on the east edge, a low coastal plain, a ridge, and behind
        // the ridge a basin below sea level that the sea cannot reach.
        let grid = Grid::new(12, 5, 100.0);
        let profile = [-30.0, -40.0, -35.0, 50.0, 60.0, 50.0, 20.0, 10.0, 5.0, -5.0, -10.0, 0.0];
        let z: Vec<f64> = (0..grid.len()).map(|i| profile[i % 12]).collect();
        let ocean: Vec<bool> = (0..grid.len()).map(|i| i % 12 == 11).collect();
        let mut sea = vec![false; grid.len()];
        let mut stack = Vec::new();

        flood(&grid, &z, &ocean, 0.0, &mut sea, &mut stack);
        for i in 0..grid.len() {
            let x = i % 12;
            assert_eq!(sea[i], x >= 9, "column {x} at sea level 0");
        }
        // Raise the sea by 30 m: the plain floods up to the ridge, and the
        // basin behind it still stays dry.
        flood(&grid, &z, &ocean, 30.0, &mut sea, &mut stack);
        for i in 0..grid.len() {
            let x = i % 12;
            assert_eq!(sea[i], x >= 6, "column {x} at sea level 30");
        }
        // Over the ridge, the basin floods too.
        flood(&grid, &z, &ocean, 70.0, &mut sea, &mut stack);
        assert!(sea.iter().all(|&s| s));
    }
}
