//! Checks of the numerics against results that are known in closed form.

use terra_core::flow::Flow;
use terra_core::model::diffuse;
use terra_core::{noise, Grid, Model, Params, Scenario, Stratigraphy, A0};

fn block(n: usize, slope_exponent: f64, diffusivity: f64) -> Model {
    let grid = Grid::new(n, n, 200.0);
    let cells = grid.len();
    let mut z = vec![0.0; cells];
    let mut base = vec![false; cells];
    for y in 0..n {
        for x in 0..n {
            let i = grid.idx(x, y);
            if x == 0 || y == 0 || x == n - 1 || y == n - 1 {
                base[i] = true;
            } else {
                z[i] = 1.0 + noise::white(x, y, 7);
            }
        }
    }
    let params = Params {
        dt: 20_000.0,
        n: slope_exponent,
        diffusivity,
        uplift_rate: 2.0e-4,
        ..Params::default()
    };
    Model::new(grid, z, base, vec![1.0; cells], Stratigraphy::uniform(4.0e-3), params)
}

/// At steady state erosion balances uplift, which fixes every channel's slope:
/// `S = (U / K)^(1/n) (A / A0)^(-m/n)`.
fn assert_steady_state_slope_area(slope_exponent: f64, steps: usize) {
    let mut model = block(48, slope_exponent, 0.0);
    for _ in 0..steps {
        model.step();
    }
    let Params { m, n, uplift_rate, .. } = model.params;
    let k = model.strat.layers[0].erodibility;
    let mut checked = 0;
    for i in 0..model.grid.len() {
        let r = model.flow.receiver[i] as usize;
        if r == i {
            continue;
        }
        let rate = model.erosion_rate[i];
        assert!(
            (rate - uplift_rate).abs() < 1.0e-3 * uplift_rate,
            "cell {i}: erosion {rate:e} has not converged to uplift {uplift_rate:e}"
        );
        let slope = (model.z[i] - model.z[r]) / model.flow.dist[i];
        let expected = (uplift_rate / k).powf(1.0 / n) * (model.flow.area[i] / A0).powf(-m / n);
        assert!(
            (slope / expected - 1.0).abs() < 1.0e-2,
            "cell {i}: slope {slope} vs predicted {expected}"
        );
        checked += 1;
    }
    assert!(checked > 2000);
}

#[test]
fn steady_state_matches_slope_area_law_linear() {
    assert_steady_state_slope_area(1.0, 1500);
}

#[test]
fn steady_state_matches_slope_area_law_nonlinear() {
    assert_steady_state_slope_area(2.0, 8000);
}

#[test]
fn every_cell_drains_to_an_outlet_and_area_is_conserved() {
    // A bowl: the interior is a closed depression well below the rim.
    let grid = Grid::new(64, 48, 100.0);
    let mut z = vec![0.0; grid.len()];
    let mut base = vec![false; grid.len()];
    for y in 0..grid.ny {
        for x in 0..grid.nx {
            let i = grid.idx(x, y);
            let (u, v) = (x as f64 / 63.0 - 0.5, y as f64 / 47.0 - 0.5);
            z[i] = 100.0 + 400.0 * (u * u + v * v) + noise::white(x, y, 3);
            base[i] = x == 0;
        }
    }
    let mut flow = Flow::new(grid.len());
    flow.route(&grid, &z, &base, 1.0);

    assert_eq!(flow.stack.len(), grid.len());
    let mut seen = vec![false; grid.len()];
    for &i in &flow.stack {
        let i = i as usize;
        let r = flow.receiver[i] as usize;
        assert!(r == i || seen[r], "receiver must come before its donor");
        assert!(flow.filled[i] >= z[i]);
        if r != i {
            assert!(flow.filled[r] < flow.filled[i], "flow must run downhill");
        }
        seen[i] = true;
    }

    let outlet_area: f64 =
        (0..grid.len()).filter(|&i| flow.receiver[i] as usize == i).map(|i| flow.area[i]).sum();
    let total = grid.len() as f64 * grid.dx * grid.dx;
    assert!((outlet_area / total - 1.0).abs() < 1.0e-12);

    let lakes = (0..grid.len()).filter(|&i| flow.lake[i]).count();
    assert!(lakes > grid.len() / 4, "the bowl should hold a large lake, found {lakes} cells");
}

#[test]
fn a_basin_without_outlets_drains_to_its_lowest_cell() {
    let grid = Grid::new(16, 16, 100.0);
    let z: Vec<f64> = (0..grid.len()).map(|i| 10.0 + noise::white(i % 16, i / 16, 1)).collect();
    let lowest = (0..z.len()).min_by(|&a, &b| z[a].total_cmp(&z[b])).unwrap();
    let mut flow = Flow::new(grid.len());
    flow.route(&grid, &z, &vec![false; grid.len()], 1.0);
    let outlets: Vec<usize> =
        (0..grid.len()).filter(|&i| flow.receiver[i] as usize == i).collect();
    assert_eq!(outlets, vec![lowest]);
}

/// A cosine hill decays as `exp(-D kÃ‚Â² t)` and its volume never changes.
#[test]
fn diffusion_matches_analytic_decay_and_conserves_mass() {
    let grid = Grid::new(128, 8, 50.0);
    let length = grid.nx as f64 * grid.dx;
    let wavenumber = std::f64::consts::PI / length;
    // Cell centres, so the no-flux edges sit at the cosine's crests.
    let profile = |x: usize| (wavenumber * (x as f64 + 0.5) * grid.dx).cos();
    let mut z: Vec<f64> = (0..grid.len()).map(|i| 500.0 + 100.0 * profile(i % grid.nx)).collect();
    let before: f64 = z.iter().sum();

    let (diffusivity, dt, steps) = (0.05, 20_000.0, 2000);
    let mut scratch = vec![0.0; grid.len()];
    let fixed = vec![false; grid.len()];
    for _ in 0..steps {
        diffuse(&grid, &mut z, &fixed, diffusivity, dt, &mut scratch);
    }

    let after: f64 = z.iter().sum();
    assert!((after - before).abs() < 1.0e-6 * before);

    let decay = (-diffusivity * wavenumber * wavenumber * dt * steps as f64).exp();
    assert!(decay < 0.9 && decay > 0.1, "test should exercise real decay, got {decay}");
    for x in 0..grid.nx {
        let expected = 500.0 + 100.0 * decay * profile(x);
        assert!((z[x] - expected).abs() < 0.2, "x={x}: {} vs {expected}", z[x]);
    }
}

#[test]
fn erosion_exhumes_deeper_layers() {
    let mut model = Scenario::Escarpment.build(96, 64, 1);
    let deepest = (model.strat.layers.len() - 1) as u8;
    let plateau = model.grid.idx(20, 32);
    assert_eq!(model.layer[plateau], 0, "the plateau starts capped by the top layer");
    let exposed_before = model.layer.iter().filter(|&&l| l == deepest).count();
    for _ in 0..200 {
        model.step();
    }
    let exposed_after = model.layer.iter().filter(|&&l| l == deepest).count();
    assert!(exposed_after > exposed_before);
    assert!(model.z.iter().all(|z| z.is_finite()));
}

#[test]
fn scenarios_run_and_stay_finite() {
    for scenario in Scenario::ALL {
        let mut model = scenario.build(64, 64, 42);
        for _ in 0..50 {
            model.step();
        }
        let stats = model.stats();
        assert!(stats.max_elevation.is_finite() && stats.min_elevation >= -1.0e-6, "{scenario:?}");
        assert!((model.time - 50.0 * model.params.dt).abs() < 1.0);
    }
}

/// Rebound restores a fixed fraction of the mean eroded thickness, one step
/// later, as uniform rock uplift.
#[test]
fn isostatic_rebound_tracks_mean_erosion() {
    let mut model = Scenario::Escarpment.build(64, 64, 5);
    model.params.isostasy = 0.8;
    let land: Vec<usize> = (0..model.grid.len()).filter(|&i| !model.base_level[i]).collect();
    let mut expected = 0.0;
    for _ in 0..100 {
        // Uplift applied in this step was set by the previous step's erosion.
        expected += model.rebound_rate * model.params.dt;
        model.step();
        let mean: f64 = land.iter().map(|&i| model.erosion_rate[i]).sum::<f64>() / land.len() as f64;
        assert!((model.rebound_rate - 0.8 * mean.max(0.0)).abs() < 1.0e-15);
    }
    assert!(expected > 10.0, "the test should see real rebound, got {expected} m");
    for &i in &[land[0], land[land.len() / 2], land[land.len() - 1]] {
        assert!((model.rock_uplift[i] - expected).abs() < 1.0e-6 * expected);
    }
}
