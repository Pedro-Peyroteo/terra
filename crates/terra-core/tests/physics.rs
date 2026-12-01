//! Checks of the numerics against results that are known in closed form.

use terra_core::flood::FloodLaw;
use terra_core::rift::{self, Fault, Rift};
use terra_core::sea;
use terra_core::flow::{Flow, Routing};
use terra_core::model::{diffuse, diffuse_varying};
use terra_core::{noise, Dyke, Grid, Material, Model, Params, Scenario, Stratigraphy, A0};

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
    let k = model.strat.materials[0].erodibility;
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
    flow.route(&grid, &z, &base, 1.0, Routing::Steepest);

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
    flow.route(&grid, &z, &vec![false; grid.len()], 1.0, Routing::Steepest);
    let outlets: Vec<usize> =
        (0..grid.len()).filter(|&i| flow.receiver[i] as usize == i).collect();
    assert_eq!(outlets, vec![lowest]);
}

/// Creep that varies from rock to rock: with the same rate everywhere it is
/// the plain diffusion; with a strong rock creeping at a twentieth of the
/// rate, slopes on it hardly soften while the rest do, and no volume is
/// made or lost.
#[test]
fn creep_varies_with_the_rock_and_conserves_volume() {
    let grid = Grid::new(60, 40, 400.0);
    let n = grid.len();
    let hills: Vec<f64> = (0..n)
        .map(|i| {
            let (x, y) = ((i % 60) as f64, (i / 60) as f64);
            500.0 + 200.0 * (x * 0.4).sin() * (y * 0.3).cos()
        })
        .collect();
    let fixed = vec![false; n];
    let (dt, d) = (50_000.0, 0.5);
    let mut scratch = vec![0.0; n];
    let (mut plain, mut same) = (hills.clone(), hills.clone());
    diffuse(&grid, &mut plain, &fixed, d, dt, &mut scratch);
    diffuse_varying(&grid, &mut same, &fixed, d, &vec![1.0; n], dt, &mut scratch);
    assert!(plain.iter().zip(&same).all(|(a, b)| (a - b).abs() < 1.0e-9));

    // The west half is strong rock.
    let factor: Vec<f64> = (0..n).map(|i| if i % 60 < 30 { 0.05 } else { 1.0 }).collect();
    let mut z = hills.clone();
    for _ in 0..40 {
        diffuse_varying(&grid, &mut z, &fixed, d, &factor, dt, &mut scratch);
    }
    let volume = |v: &[f64]| v.iter().sum::<f64>();
    assert!((volume(&z) - volume(&hills)).abs() < 1.0e-6 * volume(&hills));
    let relief = |v: &[f64], west: bool| {
        let cells: Vec<f64> = (0..n).filter(|&i| ((i % 60) < 25) == west && (i % 60 < 25 || i % 60 >= 35)).map(|i| v[i]).collect();
        cells.iter().cloned().fold(f64::MIN, f64::max) - cells.iter().cloned().fold(f64::MAX, f64::min)
    };
    assert!(relief(&z, true) > 0.8 * relief(&hills, true), "the strong rock keeps its relief");
    assert!(relief(&z, false) < 0.5 * relief(&hills, false), "the soft rock loses its");
}

/// A cosine hill decays as `exp(-D k^2 t)` and its volume never changes.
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
    // The rocks beneath the red mudstone, the third layer down.
    let deep: Vec<u8> = model.strat.layers[3..].iter().map(|l| l.material).collect();
    let plateau = model.grid.idx(20, 32);
    assert_eq!(model.material[plateau], 0, "the plateau starts capped by the top layer");
    let exposed = |model: &Model| model.material.iter().filter(|l| deep.contains(l)).count();
    let exposed_before = exposed(&model);
    // Rivers five times as vigorous, so that 10 Myr cut through the column.
    model.params.k_scale *= 5.0;
    for _ in 0..200 {
        model.step();
    }
    let exposed_after = exposed(&model);
    assert!(exposed_after > exposed_before, "{exposed_before} cells of the deep rocks before, {exposed_after} after");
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
        assert!(stats.max_elevation.is_finite(), "{scenario:?}");
        assert!(stats.min_elevation >= stats.sea_level - 1.0e-6, "{scenario:?}: land below the sea");
        assert!((model.time - 50.0 * model.params.dt).abs() < 1.0);
    }
}

/// Rebound restores a fixed fraction of the mean eroded thickness, one step
/// later, as uniform rock uplift.
#[test]
fn isostatic_rebound_tracks_mean_erosion() {
    // Uniform rock of crustal density and nothing deposited, so the load
    // removed is the rock eroded, less any water gained in lakes.
    let mut model = block(40, 1.0, 0.0);
    model.params.isostasy = 0.8;
    model.params.elastic_thickness = f64::INFINITY;
    let land: Vec<usize> = (0..model.grid.len()).filter(|&i| !model.base_level[i]).collect();
    let mean = |v: &dyn Fn(usize) -> f64| land.iter().map(|&i| v(i)).sum::<f64>() / land.len() as f64;
    let mut expected = 0.0;
    for _ in 0..100 {
        // Uplift applied in this step was set by the previous step's erosion.
        expected += (model.rebound_rate + model.params.uplift_rate) * model.params.dt;
        let water_before = mean(&|i| model.water[i]);
        model.step();
        let eroded = mean(&|i| model.erosion_rate[i]);
        let flooded = (mean(&|i| model.water[i]) - water_before) / model.params.dt;
        let unloading = eroded - flooded * sea::WATER_DENSITY / 2700.0;
        assert!((model.rebound_rate - 0.8 * unloading).abs() < 1.0e-9 * unloading.abs().max(1.0e-12));
    }
    assert!(expected > 2.0, "the test should see real rebound, got {expected} m");
    for &i in &[land[0], land[land.len() / 2], land[land.len() - 1]] {
        assert!((model.rock_uplift[i] - expected).abs() < 1.0e-6 * expected);
    }
}

/// With deposition, a river must erode `1 + G` times the uplift to keep pace,
/// because a fraction of what comes down from upstream settles on its bed. Its
/// steady-state slope steepens accordingly (Yuan et al. 2019):
/// `S = ((1 + G) U / K)^(1/n) (A / A0)^(-m/n)`.
#[test]
fn steady_state_with_deposition_steepens_by_one_plus_g() {
    let deposition = 1.5;
    let mut model = block(40, 1.0, 0.0);
    model.params.deposition = deposition;
    for _ in 0..4000 {
        model.step();
    }
    let Params { m, uplift_rate, .. } = model.params;
    let k = model.strat.materials[0].erodibility;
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
        assert!(model.cover.total(i) < 1.0e-6, "no sediment is stored at steady state");
        let slope = (model.z[i] - model.z[r]) / model.flow.dist[i];
        let expected =
            (1.0 + deposition) * uplift_rate / k * (model.flow.area[i] / A0).powf(-m);
        assert!(
            (slope / expected - 1.0).abs() < 1.0e-2,
            "cell {i}: slope {slope} vs predicted {expected}"
        );
        checked += 1;
    }
    assert!(checked > 1400);
}

/// Rivers neither create nor destroy rock: what the land loses in a step is
/// exactly what leaves through the outlets, and whatever is laid down on the
/// way is recorded as sediment.
#[test]
fn river_sediment_is_conserved() {
    let mut model = Scenario::Escarpment.build(72, 72, 3);
    model.params.deposition = 1.0;
    model.params.isostasy = 0.0;
    model.params.inland_lowering = 0.0;
    model.params.diffusivity = 0.0;
    let cell_area = model.grid.dx * model.grid.dx;
    let mut deposited_somewhere = false;
    for _ in 0..40 {
        let before = model.z.clone();
        let cover_before: Vec<f64> = (0..before.len()).map(|i| model.cover.total(i)).collect();
        model.step();
        // The land only: the ocean cells follow sea level, which changes.
        let lost: f64 = (0..before.len())
            .filter(|&i| !model.base_level[i])
            .map(|i| before[i] - model.z[i])
            .sum::<f64>()
            * cell_area
            / model.params.dt;
        let exported = model.stats().sediment_export;
        assert!(lost > 0.0);
        assert!((lost / exported - 1.0).abs() < 1.0e-9, "land lost {lost}, outlets passed {exported}");
        for i in 0..before.len() {
            let rise = model.z[i] - before[i];
            if rise > 1.0e-9 && !model.base_level[i] {
                deposited_somewhere = true;
                let gained = model.cover.total(i) - cover_before[i];
                assert!((gained - rise).abs() < 1.0e-9, "cell {i} rose {rise} but gained {gained}");
            }
        }
    }
    assert!(deposited_somewhere, "the scarp foot should collect sediment");
}

/// A valley with a deep trench across it: the trench floods, and with
/// deposition on, the river fills it with sediment and never overfills it.
#[test]
fn lakes_trap_sediment_until_they_are_full() {
    let build = |deposition: f64| {
        let grid = Grid::new(60, 7, 200.0);
        let n = grid.len();
        let mut z = vec![0.0; n];
        let mut base = vec![false; n];
        for i in 0..n {
            let x = i % grid.nx;
            z[i] = 200.0 - 2.0 * x as f64 + 0.01 * noise::white(x, i / grid.nx, 2);
            if (30..40).contains(&x) {
                z[i] -= 25.0;
            }
            base[i] = x == grid.nx - 1;
        }
        let params =
            Params { dt: 2_000.0, diffusivity: 0.0, deposition, ..Params::default() };
        Model::new(grid, z, base, vec![0.0; n], Stratigraphy::uniform(4.0e-3), params)
    };
    let trench = |model: &Model| -> f64 {
        (0..model.grid.len())
            .filter(|i| (30..40).contains(&(i % model.grid.nx)))
            .map(|i| model.cover.total(i))
            .sum()
    };

    let mut with = build(1.0);
    let mut without = build(0.0);
    let lakes = |model: &Model| model.flow.lake.iter().filter(|&&l| l).count();
    assert!(lakes(&with) > 50, "the trench should start flooded");
    // Where the fill is thick enough to count, it shows as sediment.
    let mut shown_as_sediment = false;
    for _ in 0..25 {
        with.step();
        without.step();
        for i in 0..with.grid.len() {
            if with.cover.total(i) > 6.0 {
                assert_eq!(with.material[i], with.strat.sediment);
                shown_as_sediment = true;
            }
        }
        for i in 0..with.grid.len() {
            if with.flow.lake[i] {
                assert!(with.z[i] <= with.flow.filled[i] + 1.0e-9, "cell {i} was overfilled");
            }
        }
    }
    assert!(trench(&with) > 100.0, "sediment in the trench: {} m in total", trench(&with));
    assert_eq!(trench(&without), 0.0);
    assert!(lakes(&with) < lakes(&without), "{} vs {}", lakes(&with), lakes(&without));
    assert!(shown_as_sediment, "the trench fill should grow thick enough to show as sediment");
}

/// The sea never moves; an inland outlet rises with rebound and wears down at
/// the prescribed interior rate.
#[test]
fn inland_outlets_float_and_wear_down_while_the_sea_stays_put() {
    let mut model = Scenario::Escarpment.build(64, 64, 5);
    model.params.isostasy = 0.8;
    model.params.elastic_thickness = f64::INFINITY;
    model.params.inland_lowering = 4.0e-6;
    let coast = model.grid.idx(63, 30);
    let inland = model.grid.idx(0, 30);
    assert!(model.base_level[coast] && model.base_level[inland]);
    let start = model.z[inland];
    let mut expected = start;
    for _ in 0..100 {
        expected += (model.rebound_rate - 4.0e-6) * model.params.dt;
        model.step();
        // The open ocean sits at sea level unless the plate has carried its
        // floor lower.
        let floor = model.ocean_floor[coast];
        assert_eq!(model.z[coast], floor.min(model.stats().sea_level));
    }
    assert!((model.z[inland] - expected).abs() < 1.0e-9);
    assert!((model.z[inland] - start).abs() > 1.0, "the outlet should have moved");
}

/// Uplift that stops part-way through a step lifts the rock for the part of
/// the step before, and not at all after.
#[test]
fn uplift_stops_when_it_is_set_to() {
    let mut params = Params { uplift_rate: 1.0e-3, uplift_end: 1.03e6, ..Params::default() };
    let dt = 5.0e4;
    assert_eq!(params.uplift_over(0.0, dt), 1.0e-3);
    assert!((params.uplift_over(1.0e6, dt) - 1.0e-3 * 0.03e6 / dt).abs() < 1.0e-15);
    assert_eq!(params.uplift_over(1.05e6, dt), 0.0);
    params.uplift_end = f64::INFINITY;
    assert_eq!(params.uplift_over(5.0e8, dt), 1.0e-3);

    // On a model: the rock rises 1030 m in all, then no more.
    let mut model = Scenario::UpliftingBlock.build(32, 32, 3);
    model.params.uplift_rate = 1.0e-3;
    model.params.uplift_end = 1.03e6;
    model.params.isostasy = 0.0;
    let middle = model.grid.idx(16, 16);
    let dt = model.params.dt;
    let steps = (2.0e6 / dt).round() as usize;
    for _ in 0..steps {
        model.step();
    }
    let risen = model.rock_uplift[middle];
    let expected = 1.0e-3 * 1.03e6 * model.uplift_pattern[middle];
    assert!((risen - expected).abs() < 1.0e-6, "rose {risen} m, expected {expected}");
}

/// A burst of lowering of the interior comes on top of its steady rate, and
/// a step that takes in only part of the burst gets only that part.
#[test]
fn the_interior_lowers_faster_in_a_burst() {
    let mut model = Scenario::Escarpment.build(64, 64, 5);
    model.params.isostasy = 0.0;
    model.params.inland_lowering = 4.0e-6;
    // 300 m between 1.03 and 3.51 Myr: neither end falls between steps.
    model.params.inland_burst = 300.0;
    model.params.inland_burst_start = 1.03e6;
    model.params.inland_burst_end = 3.51e6;
    let dt = model.params.dt;
    assert_eq!(model.params.inland_rate(0.0, dt), 4.0e-6);
    assert!((model.params.inland_rate(2.0e6, dt) - (4.0e-6 + 300.0 / 2.48e6)).abs() < 1.0e-15);
    let first = 1.0e6;
    assert!((model.params.inland_rate(first, dt) - (4.0e-6 + 300.0 / 2.48e6 * 0.02e6 / dt)).abs() < 1.0e-15);
    let inland = model.grid.idx(0, 30);
    let start = model.z[inland];
    for _ in 0..100 {
        model.step();
    }
    let lowered = start - model.z[inland];
    let expected = 4.0e-6 * 100.0 * dt + 300.0;
    assert!((lowered - expected).abs() < 1.0e-9, "lowered {lowered} m, expected {expected}");
}

/// A river that cuts through a thin soft bed part-way into a step spends the
/// rest of the step on the hard rock beneath.
#[test]
fn incision_cuts_through_a_thin_bed_within_one_step() {
    let (soft_k, hard_k, bed) = (40.0e-3, 4.0e-3, 0.5);
    let build = |cover: f64| {
        let mut model = block(24, 1.0, 0.0);
        model.params.uplift_rate = 0.0;
        model.strat.materials[model.strat.sediment as usize].erodibility = soft_k;
        for i in 0..model.grid.len() {
            if !model.base_level[i] {
                model.z[i] += 20.0;
                if cover > 0.0 {
                    model.cover.deposit(i, model.strat.sediment, cover);
                }
            }
        }
        model
    };
    let mut model = build(bed);
    // A cell draining straight into the fixed boundary, whose receiver
    // therefore does not move.
    model.step();
    let cell = (0..model.grid.len())
        .find(|&i| !model.base_level[i] && model.base_level[model.flow.receiver[i] as usize])
        .unwrap();

    let mut reference = build(bed);
    let z_old = reference.z[cell];
    reference.flow.route(
        &reference.grid,
        &reference.z,
        &reference.base_level,
        1.0,
        Routing::Steepest,
    );
    let c = |k: f64, time: f64| {
        k * (reference.flow.area[cell] / A0).sqrt() * time / reference.flow.dist[cell]
    };
    let dt = reference.params.dt;
    let all_soft = z_old / (1.0 + c(soft_k, dt));
    assert!(z_old - all_soft > bed, "the step must be long enough to cut through the bed");
    // The implicit update, inverted: time needed to lower the cell by `bed`.
    let time_to_cut = bed / (c(soft_k, 1.0) * (z_old - bed));
    assert!(time_to_cut < dt);
    let expected = (z_old - bed) / (1.0 + c(hard_k, dt - time_to_cut));

    assert!((model.z[cell] - expected).abs() < 1.0e-9, "{} vs {expected}", model.z[cell]);
    assert_eq!(model.cover.total(cell), 0.0, "the bed is gone");
    assert!(model.bedrock_height(cell) < z_old - bed, "and the bedrock below it was cut");
    // It lies between the answers for a column of all-hard and all-soft rock.
    let all_hard = z_old / (1.0 + c(hard_k, dt));
    assert!(model.z[cell] < all_hard && model.z[cell] > all_soft);
}

/// Creep moves material downhill without creating or destroying any, and
/// what it lays down is recorded as sediment on top of the bedrock.
#[test]
fn hillslope_creep_deposits_sediment_and_conserves_volume() {
    let grid = Grid::new(48, 8, 100.0);
    let n = grid.len();
    // A step in the land surface: high in the west, low in the east.
    let z: Vec<f64> = (0..n).map(|i| if i % grid.nx < 24 { 300.0 } else { 100.0 }).collect();
    let params = Params { k_scale: 0.0, diffusivity: 0.05, dt: 10_000.0, ..Params::default() };
    let mut model =
        Model::new(grid, z.clone(), vec![false; n], vec![0.0; n], Stratigraphy::uniform(1.0e-3), params);
    let bedrock_before: Vec<f64> = (0..n).map(|i| model.bedrock_height(i)).collect();
    for _ in 0..50 {
        model.step();
    }

    let volume = |v: &[f64]| v.iter().sum::<f64>();
    assert!((volume(&model.z) - volume(&z)).abs() < 1.0e-6);
    let cover: f64 = (0..n).map(|i| model.cover.total(i)).sum();
    let bedrock_lost: f64 = (0..n).map(|i| bedrock_before[i] - model.bedrock_height(i)).sum();
    assert!(cover > 1000.0, "creep should have built a real apron, got {cover} m in total");
    assert!((cover - bedrock_lost).abs() < 1.0e-6, "sediment {cover} vs bedrock lost {bedrock_lost}");

    // Sediment sits at the foot of the step, on the low side, and shows there.
    let foot = model.grid.idx(25, 4);
    let top = model.grid.idx(22, 4);
    assert!(model.cover.total(foot) > 10.0);
    assert_eq!(model.cover.total(top), 0.0);
    assert_eq!(model.material[foot], model.strat.sediment);
    assert_eq!(model.material[top], 0);
}

/// Deposition adds cover, never bedrock: the bedrock surface only goes down.
#[test]
fn bedrock_never_grows() {
    for scenario in Scenario::ALL {
        let mut model = scenario.build(64, 64, 9);
        let before: Vec<f64> = (0..model.grid.len()).map(|i| model.bedrock_height(i)).collect();
        for _ in 0..150 {
            model.step();
        }
        for i in 0..model.grid.len() {
            assert!(model.cover.total(i) >= 0.0);
            let beds: f64 = model.cover.beds(i).iter().map(|b| b.thickness).sum();
            assert!((beds - model.cover.total(i)).abs() < 1.0e-9);
            assert!(
                model.bedrock_height(i) <= before[i] + 1.0e-6,
                "{scenario:?} cell {i}: bedrock rose from {} to {}",
                before[i],
                model.bedrock_height(i)
            );
        }
    }
}

/// Shared flow: every cell's shares sum to one, flow only runs downhill and
/// toward cells earlier in the drainage order, and no area is lost.
#[test]
fn shared_flow_is_downhill_and_conserves_area() {
    let grid = Grid::new(72, 56, 100.0);
    let mut z = vec![0.0; grid.len()];
    let mut base = vec![false; grid.len()];
    for y in 0..grid.ny {
        for x in 0..grid.nx {
            let i = grid.idx(x, y);
            // A tilted, bumpy surface with a closed hollow in the middle.
            let (u, v) = (x as f64 / 71.0 - 0.5, y as f64 / 55.0 - 0.5);
            z[i] = 50.0 + 3.0 * x as f64 - 80.0 * (-(u * u + v * v) * 40.0).exp()
                + 4.0 * noise::fbm(x as f64 / 9.0, y as f64 / 9.0, 3, 11);
            base[i] = x == 0;
        }
    }
    let mut flow = Flow::new(grid.len());
    flow.route(&grid, &z, &base, 1.0, Routing::Multiple { exponent: 1.0 });

    let mut place = vec![0usize; grid.len()];
    for (k, &i) in flow.stack.iter().enumerate() {
        place[i as usize] = k;
    }
    assert_eq!(flow.stack.len(), grid.len());
    let mut shared = 0;
    for i in 0..grid.len() {
        let links = flow.links(i);
        if flow.outlet[i] {
            assert!(links.is_empty());
            continue;
        }
        assert!(!links.is_empty(), "cell {i} drains nowhere");
        let total: f64 = links.iter().map(|l| l.weight).sum();
        assert!((total - 1.0).abs() < 1.0e-12, "cell {i}: shares sum to {total}");
        for link in links {
            let to = link.to as usize;
            assert!(flow.filled[to] < flow.filled[i], "flow must run downhill");
            assert!(place[to] < place[i], "a cell must come after the cells it drains to");
            assert!(link.weight >= 0.01, "negligible links should have been dropped");
        }
        shared += (links.len() > 1) as usize;
    }
    assert!(shared > grid.len() / 2, "most cells should split their flow, got {shared}");

    let outlet_area: f64 = (0..grid.len()).filter(|&i| flow.outlet[i]).map(|i| flow.area[i]).sum();
    let total = grid.len() as f64 * grid.dx * grid.dx;
    assert!((outlet_area / total - 1.0).abs() < 1.0e-12);
}

/// On a smooth cone, flow should spread evenly in every direction. Single-
/// direction routing can only send it along the eight grid directions, which
/// concentrates area into spokes; shared flow keeps it close to the exact
/// answer for a cone, `area = pi (R^2 - r^2) * (arc / circumference)`.
#[test]
fn shared_flow_spreads_evenly_down_a_cone() {
    let size = 121;
    let grid = Grid::new(size, size, 10.0);
    let centre = (size / 2) as f64;
    let radius_of = |i: usize| {
        let (x, y) = ((i % size) as f64 - centre, (i / size) as f64 - centre);
        (x * x + y * y).sqrt()
    };
    let z: Vec<f64> = (0..grid.len()).map(|i| 1000.0 - radius_of(i)).collect();
    let base: Vec<bool> = (0..grid.len()).map(|i| radius_of(i) > 58.0).collect();

    // Area crossing a ring 40 cells out, as a spread across the ring's cells:
    // the ratio of the largest to the smallest.
    let unevenness = |routing: Routing| {
        let mut flow = Flow::new(grid.len());
        flow.route(&grid, &z, &base, 1.0, routing);
        let mut ring: Vec<f64> = (0..grid.len())
            .filter(|&i| (radius_of(i) - 40.0).abs() < 0.5)
            .map(|i| flow.area[i])
            .collect();
        ring.sort_by(f64::total_cmp);
        ring[ring.len() - 1] / ring[0]
    };
    let single = unevenness(Routing::Steepest);
    let shared = unevenness(Routing::Multiple { exponent: 1.0 });
    assert!(single > 10.0, "single-direction flow should form spokes, got {single}");
    assert!(shared < 1.25, "shared flow should be nearly even, got {shared}");
}

/// With shared flow the river law uses the flow-weighted mean of `slope^n`
/// over a cell's downhill links. The implicit update makes that hold exactly
/// for every cell in every step, steady or not:
/// `erosion = K (A/A0)^m * sum_j w_j S_j^n`, slopes taken after the step.
#[test]
fn shared_flow_erosion_equals_the_weighted_stream_power_every_step() {
    for slope_exponent in [1.0, 2.0] {
        let mut model = block(40, slope_exponent, 0.0);
        model.params.multiple_flow = true;
        model.params.flow_exponent = 1.5;
        for _ in 0..300 {
            model.step();
        }
        let Params { m, n, .. } = model.params;
        let k = model.strat.materials[0].erodibility;
        let mut split = 0;
        for i in 0..model.grid.len() {
            if model.flow.outlet[i] {
                continue;
            }
            let links = model.flow.links(i);
            let mean_slope: f64 = links
                .iter()
                .map(|l| {
                    let drop = (model.z[i] - model.z[l.to as usize]).max(0.0);
                    l.weight * (drop / l.len).powf(n)
                })
                .sum();
            let predicted = k * (model.flow.area[i] / A0).powf(m) * mean_slope;
            let rate = model.erosion_rate[i];
            assert!(
                (rate - predicted).abs() < 1.0e-9 * predicted.max(1.0e-6),
                "n={n} cell {i}: eroded at {rate:e}, stream power gives {predicted:e}"
            );
            split += (links.len() > 1) as usize;
        }
        assert!(split > 500, "the test should exercise split flow, got {split} cells");
    }
}

/// Given time, a landscape with shared flow and deposition settles to the
/// same balance as before: every cell erodes at the uplift rate, and its
/// weighted slope is `(1 + G) U / K * (A/A0)^-m`. The drainage network keeps
/// adjusting for a long while, so the match is looser than for single flow.
#[test]
fn steady_state_with_shared_flow_and_deposition() {
    let deposition = 1.0;
    let mut model = block(32, 1.0, 0.0);
    model.params.multiple_flow = true;
    model.params.flow_exponent = 1.5;
    model.params.deposition = deposition;
    for _ in 0..16_000 {
        model.step();
    }
    let Params { m, uplift_rate, .. } = model.params;
    let k = model.strat.materials[0].erodibility;
    for i in 0..model.grid.len() {
        if model.flow.outlet[i] {
            continue;
        }
        let rate = model.erosion_rate[i];
        assert!(
            (rate / uplift_rate - 1.0).abs() < 2.0e-2,
            "cell {i}: erosion {rate:e} vs uplift {uplift_rate:e}"
        );
        let mean_slope: f64 = model
            .flow
            .links(i)
            .iter()
            .map(|l| l.weight * (model.z[i] - model.z[l.to as usize]).max(0.0) / l.len)
            .sum();
        let expected = (1.0 + deposition) * uplift_rate / k * (model.flow.area[i] / A0).powf(-m);
        assert!(
            (mean_slope / expected - 1.0).abs() < 3.0e-2,
            "cell {i}: weighted slope {mean_slope} vs predicted {expected}"
        );
    }
}
/// With erosion switched off, every cubic metre erupted is either in a lava
/// bed on the map or was counted as flowing off it.
#[test]
fn eruptions_build_lava_beds_and_conserve_volume() {
    let mut model = Scenario::LavaPlateau.build(64, 64, 4);
    model.params.k_scale = 0.0;
    model.params.diffusivity = 0.0;
    model.params.isostasy = 0.0;
    model.params.inland_lowering = 0.0;
    let (lava, end, rate, start) = {
        let v = model.volcanism.as_ref().unwrap();
        (v.lava, v.end, v.rate, v.start)
    };
    assert!(!model.stats().erupting);
    let mut seen_erupting = false;
    while model.time < end + 4.0 * model.params.dt {
        model.step();
        seen_erupting |= model.stats().erupting;
    }
    assert!(seen_erupting);
    assert!(!model.stats().erupting, "the episode is over");

    let cell_area = model.grid.dx * model.grid.dx;
    let episode = model.volcanism.as_ref().unwrap();
    let on_the_map: f64 = (0..model.grid.len())
        .filter(|&i| !model.base_level[i])
        .flat_map(|i| model.cover.beds(i).iter())
        .filter(|bed| bed.material == lava)
        .map(|bed| bed.thickness)
        .sum::<f64>()
        * cell_area;
    // Feeder dykes turn the lava they cut into dyke rock, so count that too.
    let dyke = episode.dyke.unwrap();
    let in_dykes: f64 = (0..model.grid.len())
        .filter(|&i| !model.base_level[i])
        .flat_map(|i| model.cover.beds(i).iter())
        .filter(|bed| bed.material == dyke)
        .map(|bed| bed.thickness)
        .sum::<f64>()
        * cell_area;
    let accounted = on_the_map + in_dykes + episode.lost;
    assert!((accounted / episode.erupted - 1.0).abs() < 1.0e-9, "{accounted} of {}", episode.erupted);
    // All that was due has erupted, to within one flow unit.
    let due = rate * (end - start);
    assert!((episode.erupted - due).abs() <= episode.flow_volume);
    assert!(on_the_map > 0.3 * episode.erupted, "a good share of the lava should stay on the map");

    // The plain is buried: lava at the surface nearly everywhere, and every
    // fissure has left its feeder dyke.
    let buried = model.material.iter().filter(|&&m| m == lava).count();
    assert!(buried > model.grid.len() * 9 / 10, "only {buried} cells show lava");
    assert_eq!(model.strat.dykes.len(), episode.fissures.len());
}

/// New lava weighs the plate down: with nothing eroding, a rigid plate sinks
/// by the compensation factor times the mean thickness of lava added.
#[test]
fn the_plate_sinks_under_the_weight_of_lava() {
    let mut model = Scenario::LavaPlateau.build(64, 64, 4);
    model.params.k_scale = 0.0;
    model.params.diffusivity = 0.0;
    model.params.inland_lowering = 0.0;
    model.params.isostasy = 0.8;
    model.params.elastic_thickness = f64::INFINITY;
    // One density for every rock, so that feeder dykes cutting the lava do
    // not change its weight.
    let density = 2900.0;
    for material in &mut model.strat.materials {
        material.density = density;
    }
    let land: Vec<usize> = (0..model.grid.len()).filter(|&i| !model.base_level[i]).collect();
    let mean_water = |m: &Model| land.iter().map(|&i| m.water[i]).sum::<f64>() / land.len() as f64;
    // Each step's load is felt in the next step. Lava fills and empties
    // lakes as it goes, and their water weighs on the plate too.
    let (mut loaded, mut last) = (0.0, 0.0);
    for _ in 0..100 {
        let water_before = mean_water(&model);
        model.step();
        loaded += last;
        last = model.lava_added * density / 2700.0
            + (mean_water(&model) - water_before) * sea::WATER_DENSITY / 2700.0;
    }
    assert!(loaded > 100.0, "the test should see real loading, got {loaded} m");
    let cell = model.grid.idx(30, 30);
    assert!((model.rock_uplift[cell] + 0.8 * loaded).abs() < 1.0e-6 * loaded);
    assert!(model.rebound_rate < 0.0);
}

/// A dyke of hard rock cuts every layer, and erosion leaves it standing as
/// a ridge above the softer rock on either side.
#[test]
fn a_hard_dyke_weathers_out_as_a_ridge() {
    let grid = Grid::new(48, 48, 200.0);
    let n = grid.len();
    let mut z = vec![0.0; n];
    let mut base = vec![false; n];
    for i in 0..n {
        let (x, y) = (i % 48, i / 48);
        if x == 0 || y == 0 || x == 47 || y == 47 {
            base[i] = true;
        } else {
            z[i] = 1.0 + noise::white(x, y, 3);
        }
    }
    let mut strat = Stratigraphy::uniform(4.0e-3);
    let hard = strat.add_material(Material::new("Dolerite", 0.4e-3, [0.1, 0.2, 0.2]));
    let dyke = Dyke { from: (2000.0, 1400.0), to: (7400.0, 8200.0), half_width: 0.0, material: hard };
    strat.dykes.push(dyke);
    let params =
        Params { dt: 10_000.0, diffusivity: 0.0, uplift_rate: 2.0e-4, ..Params::default() };
    let mut model = Model::new(grid, z, base, vec![1.0; n], strat, params);
    for _ in 0..400 {
        model.step();
    }

    let position = |i: usize| ((i % 48) as f64 * 200.0, (i / 48) as f64 * 200.0);
    let on_dyke: Vec<usize> =
        (0..n).filter(|&i| dyke.distance(position(i).0, position(i).1) < 100.0).collect();
    assert!(on_dyke.len() > 30, "the dyke should cross many cells, got {}", on_dyke.len());
    let mut higher = 0;
    for &i in &on_dyke {
        assert_eq!(model.material[i], hard);
        // Compare with the ground three cells away on either side.
        let (x, y) = (i % 48, i / 48);
        let beside = 0.5 * (model.z[model.grid.idx(x + 3, y)] + model.z[model.grid.idx(x - 3, y)]);
        higher += (model.z[i] > beside) as usize;
    }
    assert!(
        higher * 10 >= on_dyke.len() * 9,
        "the dyke stands above its surroundings at only {higher} of {} cells",
        on_dyke.len()
    );
}
/// With a plate that bends, the land rises most where most rock has been
/// removed. On the escarpment that is the coastal side, which tilts the
/// plateau up toward its rim, while the total response stays what a rigid
/// plate would give.
#[test]
fn a_bending_plate_lifts_the_eroding_margin_most() {
    let mut model = Scenario::Escarpment.build(128, 128, 2);
    assert!(model.params.elastic_thickness.is_finite(), "the scenario should use a bending plate");
    // The map is 51 km across. A plate has to be thin to bend much over
    // that distance, so use 5 km, which spreads a load over about 12 km.
    model.params.elastic_thickness = 5_000.0;
    for _ in 0..300 {
        model.step();
    }
    let n = model.grid.nx;
    let band = |from: usize, to: usize| -> f64 {
        let cells: Vec<usize> = (0..model.grid.len()).filter(|i| (from..to).contains(&(i % n))).collect();
        cells.iter().map(|&i| model.rebound[i]).sum::<f64>() / cells.len() as f64
    };
    let (inland, coastal) = (band(0, n / 5), band(n * 4 / 5, n));
    assert!(inland > 0.0 && coastal > 0.0);
    assert!(coastal > 1.5 * inland, "coastal {coastal:e} vs inland {inland:e}");

    // Bending redistributes the response; it does not add to it: on
    // average the plate moves as a rigid one would under the same load.
    let unloaded = model.unloading.iter().sum::<f64>() / model.grid.len() as f64;
    let rigid = model.params.isostasy * unloaded;
    assert!(
        (model.rebound_rate / rigid - 1.0).abs() < 2.0e-2,
        "mean response {:e} vs rigid {rigid:e}",
        model.rebound_rate
    );
}

/// Under a pile of lava a bending plate sinks most where the pile is
/// thickest, and its thin margin sinks least.
#[test]
fn a_bending_plate_sinks_most_under_the_thickest_lava() {
    let mut model = Scenario::LavaPlateau.build(96, 96, 4);
    model.params.k_scale = 0.0;
    model.params.diffusivity = 0.0;
    model.params.inland_lowering = 0.0;
    // A thin plate, so that it bends appreciably across a 38 km map.
    model.params.elastic_thickness = 5_000.0;
    for _ in 0..150 {
        model.step();
    }
    let n = model.grid.len();
    let thickest = (0..n).max_by(|&a, &b| model.cover.total(a).total_cmp(&model.cover.total(b))).unwrap();
    let thinnest = (0..n)
        .filter(|&i| !model.base_level[i])
        .min_by(|&a, &b| model.cover.total(a).total_cmp(&model.cover.total(b)))
        .unwrap();
    // The inland edges reflect lava (the field carries on beyond them), so
    // the pile is fairly even; it still varies by a few hundred metres.
    assert!(model.cover.total(thickest) > model.cover.total(thinnest) + 200.0);
    let (deep, shallow) = (model.rock_uplift[thickest], model.rock_uplift[thinnest]);
    assert!(deep < 0.0 && shallow < 0.0, "the whole plate sinks: {deep} and {shallow}");
    assert!(deep < shallow - 50.0, "under thick lava {deep} m, under thin {shallow} m");
}
/// Where rain is uneven, a river's size is the rain that fell on its
/// catchment: every drop is accounted for at the outlets.
#[test]
fn uneven_rain_is_all_accounted_for_at_the_outlets() {
    let grid = Grid::new(64, 48, 100.0);
    let n = grid.len();
    let z: Vec<f64> = (0..n)
        .map(|i| 50.0 + 3.0 * (i % 64) as f64 + 4.0 * noise::fbm((i % 64) as f64 / 9.0, (i / 64) as f64 / 9.0, 3, 2))
        .collect();
    let base: Vec<bool> = (0..n).map(|i| i % 64 == 0).collect();
    let rain: Vec<f64> = (0..n).map(|i| 0.2 + 2.0 * noise::white(i % 64, i / 64, 8)).collect();
    for routing in [Routing::Steepest, Routing::Multiple { exponent: 1.0 }] {
        let mut flow = Flow::new(n);
        flow.route_weighted(&grid, &z, &base, 1.5, &rain, routing);
        let at_outlets: f64 = (0..n).filter(|&i| flow.outlet[i]).map(|i| flow.area[i]).sum();
        let fallen: f64 = rain.iter().sum::<f64>() * 1.5 * grid.dx * grid.dx;
        assert!((at_outlets / fallen - 1.0).abs() < 1.0e-12);
    }
}

/// Uniform rain of twice the reference amount is the same thing as doubling
/// the runoff multiplier.
#[test]
fn uniform_rain_scales_rivers_like_the_runoff_multiplier() {
    let mut wet = block(32, 1.0, 0.0);
    wet.params.precipitation = 2.0;
    let mut scaled = block(32, 1.0, 0.0);
    scaled.params.runoff = 2.0;
    for _ in 0..60 {
        wet.step();
        scaled.step();
    }
    for i in 0..wet.grid.len() {
        assert!((wet.z[i] - scaled.z[i]).abs() < 1.0e-9);
        assert_eq!(wet.precipitation[i], 2.0);
    }
}

/// With moist wind off the sea, the escarpment wrings out the rain: its face
/// is the wettest ground on the map and the plateau behind it is dry.
#[test]
fn the_escarpment_takes_the_rain_and_shadows_the_plateau() {
    let mut model = Scenario::Escarpment.build(128, 128, 2);
    assert!(model.params.orographic, "the scenario should have a rain shadow");
    for _ in 0..40 {
        model.step();
    }
    let n = model.grid.nx;
    let mean_where = |keep: &dyn Fn(usize) -> bool| -> f64 {
        let cells: Vec<f64> =
            (0..model.grid.len()).filter(|&i| keep(i)).map(|i| model.precipitation[i]).collect();
        cells.iter().sum::<f64>() / cells.len() as f64
    };
    // The wall is where the land climbs fastest toward the west: the
    // steepest twentieth of the map's westward climbs.
    let climb = |i: usize| {
        let x = i % n;
        if x > 0 && x + 1 < n { model.z[i - 1] - model.z[i + 1] } else { f64::MIN }
    };
    let mut climbs: Vec<f64> = (0..model.grid.len()).map(climb).collect();
    climbs.sort_by(f64::total_cmp);
    let cut = climbs[climbs.len() * 95 / 100].max(0.0);
    let steep = |i: usize| climb(i) > cut;
    let wall = mean_where(&steep);
    let plateau = mean_where(&|i| i % n < n / 3);
    assert!(wall > 1.0, "the wall should be wet: {wall} m/yr");
    assert!(plateau < model.params.precipitation, "the plateau should be drier: {plateau} m/yr");
    assert!(wall > 2.0 * plateau);
    assert!(model.precipitation.iter().all(|&p| p > 0.0 && p < 6.0));

    // Switched off, the rain is the same everywhere.
    model.params.orographic = false;
    model.step();
    assert!(model.precipitation.iter().all(|&p| p == model.params.precipitation));
}
/// With a threshold, steady state still means erosion equals uplift, but
/// now through the flood law: each channel steepens until the long-term
/// average of its flood-by-flood cutting, `E(K (A/A0)^m S)`, matches the
/// uplift. The landscape stands higher than it would without a threshold.
#[test]
fn steady_state_with_a_threshold_obeys_the_flood_law() {
    let (threshold, variability) = (2.0e-4, 0.7);
    let mut model = block(40, 1.0, 0.0);
    model.params.erosion_threshold = threshold;
    model.params.flood_variability = variability;
    let mut plain = block(40, 1.0, 0.0);
    for _ in 0..3000 {
        model.step();
        plain.step();
    }
    let law = FloodLaw::new(threshold, variability, 1.0);
    let Params { m, uplift_rate, .. } = model.params;
    let k = model.strat.materials[0].erodibility;
    let mut checked = 0;
    for i in 0..model.grid.len() {
        let r = model.flow.receiver[i] as usize;
        if r == i {
            continue;
        }
        let rate = model.erosion_rate[i];
        assert!(
            (rate / uplift_rate - 1.0).abs() < 1.0e-3,
            "cell {i}: erosion {rate:e} has not converged to uplift {uplift_rate:e}"
        );
        let slope = (model.z[i] - model.z[r]) / model.flow.dist[i];
        let without_threshold = k * (model.flow.area[i] / A0).powf(m) * slope;
        let (with_floods, _) = law.rate(without_threshold);
        assert!(
            (with_floods / uplift_rate - 1.0).abs() < 2.0e-3,
            "cell {i}: flood law gives {with_floods:e}, uplift is {uplift_rate:e}"
        );
        // To erode at the uplift rate despite the threshold, the channel
        // must be steeper than it would be without one.
        assert!(without_threshold > 1.5 * uplift_rate);
        checked += 1;
    }
    assert!(checked > 1400);
    let mean = |m: &Model| m.z.iter().sum::<f64>() / m.z.len() as f64;
    assert!(mean(&model) > 1.5 * mean(&plain), "{} vs {}", mean(&model), mean(&plain));
}

/// How flashy the floods are only matters when there is a threshold to
/// exceed; without one, the mean flow does all the work.
#[test]
fn flood_variability_matters_only_with_a_threshold() {
    let run = |threshold: f64, variability: f64| {
        let mut model = block(32, 1.0, 0.0);
        model.params.erosion_threshold = threshold;
        model.params.flood_variability = variability;
        for _ in 0..200 {
            model.step();
        }
        model.z
    };
    assert_eq!(run(0.0, 0.3), run(0.0, 4.0));
    let (flashy, steady) = (run(2.0e-4, 0.3), run(2.0e-4, 4.0));
    let mean = |z: &[f64]| z.iter().sum::<f64>() / z.len() as f64;
    // Flashy rivers' great floods exceed the threshold more often, so they
    // cut more and the land stands lower.
    assert!(mean(&flashy) < 0.9 * mean(&steady), "{} vs {}", mean(&flashy), mean(&steady));
}

/// The threshold applies through every part of the solver: with split flow,
/// a non-linear slope law, layered rock and sediment, the model still runs,
/// stays finite, and never erodes faster than it would without a threshold.
#[test]
fn a_threshold_only_ever_slows_erosion() {
    for scenario in [Scenario::Escarpment, Scenario::MountainBelt] {
        let mut with = scenario.build(64, 64, 6);
        with.params.erosion_threshold = 2.0e-5;
        with.params.flood_variability = 0.5;
        with.params.n = 1.3;
        let mut without = scenario.build(64, 64, 6);
        without.params.n = 1.3;
        for _ in 0..30 {
            with.step();
            without.step();
        }
        let loss = |m: &Model| m.erosion_rate.iter().sum::<f64>();
        assert!(with.z.iter().all(|z| z.is_finite()), "{scenario:?}");
        assert!(loss(&with) < loss(&without), "{scenario:?}: {} vs {}", loss(&with), loss(&without));
    }
}
/// When the sea falls, the rivers must cut down to reach it: the coast
/// erodes faster than the uplift until the change has worked its way
/// inland. They never cut below the sea surface.
#[test]
fn a_falling_sea_makes_rivers_cut_down_to_reach_it() {
    let mut model = block(40, 1.0, 0.0);
    for _ in 0..1500 {
        model.step();
    }
    let uplift = model.params.uplift_rate;
    model.params.sea_level = -100.0;
    for _ in 0..10 {
        model.step();
    }
    assert_eq!(model.stats().sea_level, -100.0);
    let n = model.grid.nx;
    let near_coast = |i: usize| {
        let (x, y) = (i % n, i / n);
        let edge = x.min(y).min(n - 1 - x).min(n - 1 - y);
        (1..=2).contains(&edge)
    };
    let cells: Vec<usize> = (0..model.grid.len()).filter(|&i| near_coast(i)).collect();
    let rate = cells.iter().map(|&i| model.erosion_rate[i]).sum::<f64>() / cells.len() as f64;
    assert!(rate > 1.5 * uplift, "the coast should be cutting down: {rate:e} vs uplift {uplift:e}");
    for i in 0..model.grid.len() {
        if model.ocean[i] {
            assert_eq!(model.z[i], -100.0);
        } else if !model.sea[i] {
            assert!(model.z[i] >= -100.0, "cell {i} was cut below the sea: {}", model.z[i]);
        }
    }
}

/// When the sea rises it floods the low land it can reach. The flooded
/// cells stop eroding, rivers end at the new shore and cut no lower than
/// the sea surface, and every cubic metre of rock still reaches the sea.
#[test]
fn a_rising_sea_floods_the_coast_and_rivers_end_at_the_shore() {
    let mut model = Scenario::Escarpment.build(72, 72, 3);
    model.params.deposition = 1.0;
    model.params.isostasy = 0.0;
    model.params.inland_lowering = 0.0;
    model.params.diffusivity = 0.0;
    model.params.orographic = false;
    model.params.highstand = 0.0;
    model.params.cycle_sea_fall = 0.0;
    model.params.marine_diffusivity = 300.0;
    for _ in 0..40 {
        model.step();
    }
    let dry = model.stats().sea_fraction;
    model.params.sea_level = 250.0;
    model.step();
    let wet = model.stats().sea_fraction;
    assert!(wet > dry + 0.05, "the sea should have come in: {dry} to {wet}");

    let cell_area = model.grid.dx * model.grid.dx;
    let mut filled_somewhere = false;
    let mut filled_offshore = false;
    for _ in 0..20 {
        let before = model.z.clone();
        let was_sea = model.sea.clone();
        model.step();
        let land: Vec<usize> = (0..before.len()).filter(|&i| !model.base_level[i]).collect();
        let lost: f64 =
            land.iter().map(|&i| before[i] - model.z[i]).sum::<f64>() * cell_area / model.params.dt;
        let exported = model.stats().sediment_export;
        assert!((lost / exported - 1.0).abs() < 1.0e-9, "land lost {lost}, the sea received {exported}");
        for i in 0..before.len() {
            if was_sea[i] && model.sea[i] && !model.base_level[i] {
                // Flooded land is shaped only by the sea: diffusion fills its
                // lows and wears its highs down, and what it lays down is
                // sediment.
                // (Changes below a micron are the solver's rounding.)
                let filled = model.z[i] - before[i];
                if filled > 1.0e-6 {
                    if !touches_land(&model, i) {
                        filled_offshore = true;
                    }
                    filled_somewhere = true;
                    let top = model.cover.beds(i).last().unwrap();
                    assert_eq!(top.material, model.strat.sediment);
                }
            }
            if !model.sea[i] {
                assert!(model.z[i] >= 250.0 - 1.0e-6 || !touches_sea(&model, i));
            }
        }
    }
    assert!(filled_somewhere, "rivers should be building deltas into the flooded land");
    assert!(filled_offshore, "sediment should spread offshore, away from the shore");
}

fn touches_land(model: &Model, i: usize) -> bool {
    let n = model.grid.nx as i64;
    let (x, y) = ((i as i64) % n, (i as i64) / n);
    (-1..=1).any(|dy| {
        (-1..=1).any(|dx| {
            let (u, v) = (x + dx, y + dy);
            u >= 0 && v >= 0 && u < n && v < model.grid.ny as i64 && !model.sea[(v * n + u) as usize]
        })
    })
}

fn touches_sea(model: &Model, i: usize) -> bool {
    let n = model.grid.nx as i64;
    let (x, y) = ((i as i64) % n, (i as i64) / n);
    (-1..=1).any(|dy| {
        (-1..=1).any(|dx| {
            let (u, v) = (x + dx, y + dy);
            u >= 0 && v >= 0 && u < n && v < model.grid.ny as i64 && model.sea[(v * n + u) as usize]
        })
    })
}

/// Sea level and snowline follow the highstand and the step-averaged cycle.
#[test]
fn sea_level_and_snowline_follow_the_climate_curve() {
    let mut model = block(24, 1.0, 0.0);
    let p = &mut model.params;
    p.dt = 5_000.0;
    p.sea_level = 10.0;
    p.highstand = 80.0;
    p.highstand_time = 1.0e6;
    p.highstand_width = 0.3e6;
    p.cycle_period = 100_000.0;
    p.cycles_from = 0.4e6;
    p.cycle_sea_fall = 120.0;
    p.cycle_ela_fall = 900.0;
    p.ela = 2500.0;
    for _ in 0..400 {
        let from = model.time;
        model.step();
        let p = &model.params;
        let phase = terra_core::sea::glacial_phase_mean(from, p.dt, p.cycles_from, p.cycle_period);
        let high = terra_core::sea::highstand(from + 0.5 * p.dt, 80.0, 1.0e6, 0.3e6);
        let s = model.stats();
        assert!((s.sea_level - (10.0 + high - 120.0 * phase)).abs() < 1.0e-9);
        assert!((s.ela - (2500.0 - 900.0 * phase)).abs() < 1.0e-9);
    }
}

/// Without erosion, a glacier on a uniform slope reaches down until the melt
/// below the snowline has used up the snow above it, with mass balance taken
/// at the ice surface. Once it has settled, the ice leaving each cell of the
/// ice grid is the balance gathered above it, and because the surface stands
/// above the bed, the glacier reaches further than a bare slope would give.
#[test]
fn a_glacier_ends_where_melt_balances_snowfall() {
    let grid = Grid::new(120, 12, 100.0);
    let n = grid.len();
    // Falling 20 m a cell to the east, from 3000 m to 620 m.
    let z: Vec<f64> = (0..n).map(|i| 3000.0 - 20.0 * (i % 120) as f64).collect();
    let base: Vec<bool> = (0..n).map(|i| i % 120 == 119).collect();
    let params = Params {
        k_scale: 0.0,
        diffusivity: 0.0,
        glaciers: true,
        ela: 2500.0,
        balance_gradient: 0.005,
        max_accumulation: 100.0,
        glacial_erodibility: 0.0,
        ..Params::default()
    };
    let mut model = Model::new(grid, z.clone(), base, vec![0.0; n], Stratigraphy::uniform(1.0e-3), params);
    for _ in 0..30 {
        model.step();
    }
    assert_eq!(model.z, z, "with no erodibility, the ice changes nothing");
    let sheet = &model.ice_grid;
    assert_eq!(sheet.factor, 4);
    let (cx, cy) = (sheet.grid.nx, sheet.grid.ny);
    let area = sheet.grid.dx * sheet.grid.dx;
    // Where a bare slope would put the snout: the first ice cell whose
    // balance, summed from the top at the bed, is used up.
    let mut gathered = 0.0;
    let bare = (0..cx)
        .find(|&x| {
            gathered += terra_core::glacier::mass_balance(sheet.bed[x], 2500.0, 0.005, 100.0) * area;
            gathered <= 0.0
        })
        .unwrap();
    for row in 0..cy {
        let mut gathered = 0.0;
        let mut snout = None;
        for x in 0..cx - 1 {
            let c = row * cx + x;
            let surface = sheet.bed[c] + sheet.thickness[c];
            gathered = (gathered + terra_core::glacier::mass_balance(surface, 2500.0, 0.005, 100.0) * area).max(0.0);
            let flux = sheet.flux[c];
            assert!((flux - gathered).abs() <= 1.0e-3 * gathered.max(1.0), "row {row}, cell {x}: {flux} vs {gathered}");
            if gathered == 0.0 && snout.is_none() {
                snout = Some(x);
            }
        }
        let snout = snout.expect("the glacier should end on the map");
        assert!(snout > bare, "row {row}: snout at {snout}, a bare slope gives {bare}");
        // The ice is continuous from the top down to the snout.
        assert!((0..snout).all(|x| sheet.thickness[row * cx + x] > 0.0));
        // Flux peaks where the ice surface crosses the snowline.
        let peak = (0..cx).max_by(|&a, &b| sheet.flux[row * cx + a].total_cmp(&sheet.flux[row * cx + b])).unwrap();
        let surface = |x: usize| sheet.bed[row * cx + x] + sheet.thickness[row * cx + x];
        assert!(surface(peak) >= 2500.0 && surface(peak + 1) < 2500.0, "row {row}: flux peaks at {peak}");
    }
}

/// Each glaciated cell is lowered by exactly what the sliding law gives:
/// `dt * Kg * texture * relative erodibility * f * 2A/(n+2) tau_b^3 H`.
#[test]
fn glacial_erosion_follows_the_sliding_law() {
    let mut model = Scenario::GlaciatedRange.build(64, 64, 5);
    // A low snowline, so the small map is sure to be glaciated.
    model.params.ela = 1200.0;
    // Rivers neither cut nor deposit and nothing slides, so only the ice
    // changes the land.
    model.params.k_scale = 0.0;
    model.params.deposition = 0.0;
    model.params.critical_slope = f64::INFINITY;
    model.params.diffusivity = 0.0;
    model.params.multiple_flow = false;
    model.params.isostasy = 0.0;
    // Grow some relief first, with rivers, then switch them off.
    let mut warm_up = Scenario::GlaciatedRange.build(64, 64, 5);
    warm_up.params.glaciers = false;
    for _ in 0..600 {
        warm_up.step();
    }
    model.z = warm_up.z.clone();
    for _ in 0..3 {
        model.step();
    }
    let before = model.z.clone();
    let material = model.material.clone();
    let uplift: Vec<f64> = model.uplift_pattern.iter().map(|u| u * model.params.uplift_rate * model.params.dt).collect();
    model.step();

    let p = &model.params;
    let materials = &model.strat.materials;
    let rocks: Vec<f64> = (0..materials.len())
        .filter(|&m| m != model.strat.sediment as usize)
        .map(|m| materials[m].erodibility.ln())
        .collect();
    let typical = (rocks.iter().sum::<f64>() / rocks.len() as f64).exp();
    let mut checked = 0;
    for i in 0..model.grid.len() {
        if model.ice[i] <= 0.0 || model.sea[i] || model.base_level[i] {
            continue;
        }
        // Cells in a hollow may have their erosion held back by supercooling
        // meltwater; that is tested with the trough.
        if model.flow.filled[i] - (before[i] + uplift[i]) >= 0.01 {
            continue;
        }
        let depth = before[i] + uplift[i] - model.z[i];
        let thick = model.ice_grid.thickness_at(i);
        let sliding = p.sliding_fraction * terra_core::glacier::deformation_speed(model.ice_stress[i], thick);
        assert!((sliding - model.sliding[i]).abs() <= 1.0e-12 * sliding);
        let relative = materials[material[i] as usize].erodibility / typical;
        let law = p.dt * p.glacial_erodibility * model.texture[i] * relative * sliding;
        assert!(
            (depth - law).abs() < 1.0e-6 * law.max(1.0e-3),
            "cell {i}: lowered {depth} m, the law gives {law} m"
        );
        checked += 1;
    }
    assert!(checked > 100, "the test should see real glaciers, got {checked} cells");
}

/// Rock carved by ice is carried off by the rivers: with glaciers, rivers
/// and sediment all at work, what the land loses still all reaches the sea.
#[test]
fn ice_and_river_erosion_together_conserve_rock() {
    let mut model = Scenario::GlaciatedRange.build(64, 64, 8);
    model.params.ela = 1200.0;
    model.params.isostasy = 0.0;
    model.params.diffusivity = 0.0;
    model.params.uplift_rate = 0.0;
    model.params.cycle_sea_fall = 0.0;
    let mut warm_up = Scenario::GlaciatedRange.build(64, 64, 8);
    warm_up.params.glaciers = false;
    for _ in 0..600 {
        warm_up.step();
    }
    model.z = warm_up.z.clone();
    let cell_area = model.grid.dx * model.grid.dx;
    let mut iced = false;
    for _ in 0..30 {
        let before = model.z.clone();
        model.step();
        iced |= model.stats().ice_fraction > 0.01;
        let land: Vec<usize> = (0..before.len()).filter(|&i| !model.base_level[i]).collect();
        let lost: f64 =
            land.iter().map(|&i| before[i] - model.z[i]).sum::<f64>() * cell_area / model.params.dt;
        let exported = model.stats().sediment_export;
        assert!((lost / exported - 1.0).abs() < 1.0e-9, "land lost {lost}, the sea received {exported}");
    }
    assert!(iced, "the test should see glaciers");
}
/// The glacial buzzsaw (Brozovic et al. 1997; Egholm et al. 2009): ice
/// grinds a rising range down toward the snowline, so with glaciers far
/// less land stands above it, and the highest ground is lower.
#[test]
fn glaciers_cap_a_rising_range_near_the_snowline() {
    let run = |glaciers: bool| {
        let mut model = Scenario::GlaciatedRange.build(96, 96, 1);
        model.params.glaciers = glaciers;
        // A snowline low enough that plenty of the bare range rises above
        // it on this small map.
        model.params.ela = 1100.0;
        let mut most_ice: f64 = 0.0;
        for _ in 0..1000 {
            model.step();
            most_ice = most_ice.max(model.stats().ice_fraction);
        }
        let mut z = model.z.clone();
        z.sort_by(f64::total_cmp);
        let ela = model.params.ela;
        let above = model.z.iter().filter(|&&h| h > ela).count();
        (z[z.len() * 99 / 100], above, most_ice)
    };
    let (high_bare, above_bare, _) = run(false);
    let (high_iced, above_iced, ice) = run(true);
    assert!(ice > 0.1, "glacial maxima should cover a good part of the map: {ice}");
    assert!(above_bare > 50, "the bare range should rise above the snowline: {above_bare} cells");
    assert!(above_iced * 4 < above_bare, "{above_iced} cells above the snowline with ice, {above_bare} without");
    assert!(high_iced < 0.9 * high_bare, "99th percentile {high_iced} m with ice, {high_bare} m without");
}
/// A V-shaped valley 6.3 km wide, falling 6 m every 100 m cell, with a
/// glacier in it: rivers, hillslopes and the plate all still, so only the
/// ice changes the land.
fn glaciated_valley(erodibility: f64) -> Model {
    let (nx, ny) = (63, 96);
    let grid = Grid::new(nx, ny, 100.0);
    let n = grid.len();
    let z: Vec<f64> = (0..n)
        .map(|i| {
            let (x, y) = ((i % nx) as f64, (i / nx) as f64);
            2400.0 - 6.0 * y + 40.0 * (x - 31.0).abs()
        })
        .collect();
    let base: Vec<bool> = (0..n).map(|i| i / nx == ny - 1).collect();
    let params = Params {
        k_scale: 0.0,
        diffusivity: 0.0,
        glaciers: true,
        ela: 2100.0,
        balance_gradient: 0.005,
        max_accumulation: 2.0,
        glacial_erodibility: erodibility,
        dt: 1000.0,
        ..Params::default()
    };
    Model::new(grid, z, base, vec![0.0; n], Stratigraphy::uniform(1.0e-3), params)
}

/// Exponent `b` of a valley's cross-profile, `height above the floor ~
/// distance^b`, fitted over `reach` cells either side of `axis`: about 1
/// for a V, toward 2 for a glacial trough.
fn cross_profile_exponent(row: &[f64], axis: usize, reach: usize) -> f64 {
    let floor = row[axis];
    let (mut sx, mut sy, mut sxx, mut sxy, mut k) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for d in 1..=reach {
        for x in [axis - d, axis + d] {
            let (lx, ly) = ((d as f64).ln(), (row[x] - floor).max(1.0e-3).ln());
            sx += lx;
            sy += ly;
            sxx += lx * lx;
            sxy += lx * ly;
            k += 1.0;
        }
    }
    (k * sxy - sx * sy) / (k * sxx - sx * sx)
}

/// Under a glacier a V-shaped valley rounds out toward a U (Harbor 1992):
/// the exponent of its cross-profile grows from 1 toward 2. The bed is cut
/// deepest where the ice is thick and fast, upstream of the snout, so it
/// becomes overdeepened, lying below a lip further down the glacier. And
/// the rock the ice removes is all released at the snout.
#[test]
fn a_glacier_carves_a_trough_and_overdeepens_it() {
    let mut model = glaciated_valley(1.0e-4);
    let nx = model.grid.nx;
    let section = 45;
    let row = |model: &Model| (0..nx).map(|x| model.z[section * nx + x]).collect::<Vec<f64>>();
    assert!((cross_profile_exponent(&row(&model), 31, 5) - 1.0).abs() < 1.0e-9);
    let mut snouts = Vec::new();
    for _ in 0..200 {
        model.step();
        // Rock is conserved: what the ice wore away is what it released.
        let (worn, released) = (model.glacial.iter().sum::<f64>(), model.outwash.iter().sum::<f64>());
        assert!((worn - released).abs() <= 1.0e-9 * worn.max(1.0), "worn {worn}, released {released}");
        // And released only where a glacier ends: the main one's snout, or
        // the end of a small glacier on the valley's walls.
        for i in 0..model.grid.len() {
            if model.outwash[i] > 0.0 {
                let c = model.ice_grid.cell_of(i);
                assert!(model.ice_grid.ends(c), "debris released mid-glacier at ({}, {})", i % nx, i / nx);
            }
        }
        let end = (0..model.grid.len()).filter(|&i| model.ice[i] > 0.0).map(|i| i / nx).max().unwrap();
        let main: f64 = (0..model.grid.len()).filter(|&i| (i / nx).abs_diff(end) < 8).map(|i| model.outwash[i]).sum();
        assert!(main > 0.5 * released, "most debris should leave at the main snout: {main} of {released}");
        snouts.push((0..model.grid.ny).rev().find(|&y| model.ice[y * nx + 31] > 0.0).unwrap());
    }
    assert!(model.ice[section * nx + 31] > 0.0, "the section should still be under ice");
    let b = cross_profile_exponent(&row(&model), 31, 5);
    assert!(b > 1.3, "the cross-profile exponent is {b}: still a V");
    // An overdeepening: some reach of the bed under the ice lies well below
    // a point further down the glacier, also under ice.
    let snout = *snouts.last().unwrap();
    let axis: Vec<f64> = (0..=snout).map(|y| model.z[y * nx + 31]).collect();
    let deepest = (0..snout)
        .map(|y| axis[y..].iter().cloned().fold(f64::MIN, f64::max) - axis[y])
        .fold(0.0, f64::max);
    assert!(deepest > 50.0, "the bed should be overdeepened: the deepest hollow is {deepest} m");
}

/// A river cannot heap sediment into a cell above the cells that feed it,
/// for the water would go round. In the glaciated range the ice sends huge
/// loads onto flat forelands; they build the forelands up, but never into
/// spikes standing above the land around them.
#[test]
fn deposits_do_not_rise_above_the_flow_that_feeds_them() {
    let mut model = Scenario::GlaciatedRange.build(128, 128, 1);
    let (n, nx) = (model.grid.len(), 128i64);
    let mut built = 0.0;
    for _ in 0..150 {
        let before = model.z.clone();
        model.step();
        for i in 0..n {
            let rise = model.z[i] - before[i];
            if rise <= 20.0 {
                continue;
            }
            built += rise;
            let (x, y) = ((i as i64) % nx, (i as i64) / nx);
            let mut highest = f64::MIN;
            for dy in -1..=1 {
                for dx in -1..=1 {
                    let (u, v) = (x + dx, y + dy);
                    if (dx, dy) != (0, 0) && u >= 0 && v >= 0 && u < nx && v < nx {
                        highest = highest.max(model.z[(v * nx + u) as usize]);
                    }
                }
            }
            assert!(model.z[i] < highest + 50.0, "a deposit at ({x}, {y}) stands {} m above the land around it", model.z[i] - highest);
        }
    }
    assert!(built > 1000.0, "the test should see sediment building up: {built} m");
}

/// Rivers do not cut or fill beneath ice: with the ice itself not eroding,
/// every iced cell keeps its height while rivers work the land around.
#[test]
fn rivers_do_not_cut_beneath_ice() {
    let mut model = glaciated_valley(0.0);
    model.params.k_scale = 1.0;
    model.params.deposition = 1.0;
    for _ in 0..5 {
        model.step();
    }
    let before = model.z.clone();
    model.step();
    let nx = model.grid.nx;
    let mut iced_channels = 0;
    for i in 0..model.grid.len() {
        if model.ice[i] > 0.0 && !model.base_level[i] {
            assert_eq!(model.z[i], before[i], "cell ({}, {}) moved under the ice", i % nx, i / nx);
            iced_channels += (model.flow.area[i] > 1.0e6) as usize;
        }
    }
    assert!(iced_channels > 50, "the test should see rivers under the ice: {iced_channels}");
    let worked = (0..model.grid.len()).filter(|&i| model.ice[i] <= 0.0 && model.z[i] != before[i]).count();
    assert!(worked > 50, "rivers should still work the ice-free land: {worked} cells changed");
}

/// Mean gradient from each non-fixed cell to its lowest neighbour.
fn steepest_descent(model: &Model, i: usize) -> f64 {
    let n = model.grid.nx as i64;
    let (x, y) = ((i as i64) % n, (i as i64) / n);
    let mut best: f64 = 0.0;
    for dy in -1..=1i64 {
        for dx in -1..=1i64 {
            let (u, v) = (x + dx, y + dy);
            if (dx, dy) == (0, 0) || u < 0 || v < 0 || u >= n || v >= model.grid.ny as i64 {
                continue;
            }
            let j = (v * n + u) as usize;
            let len = model.grid.dx * ((dx * dx + dy * dy) as f64).sqrt();
            best = best.max((model.z[i] - model.z[j]) / len);
        }
    }
    best
}

/// Landslide debris travels down through the rivers like any other
/// sediment: with landslides at work, what the land loses still all reaches
/// the sea.
#[test]
fn landslides_conserve_rock() {
    let mut model = Scenario::Escarpment.build(72, 72, 3);
    // A threshold gentle enough that the wall is sure to fail.
    model.params.critical_slope = 0.12;
    model.params.deposition = 1.0;
    model.params.isostasy = 0.0;
    model.params.inland_lowering = 0.0;
    model.params.diffusivity = 0.0;
    model.params.highstand = 0.0;
    model.params.cycle_sea_fall = 0.0;
    let cell_area = model.grid.dx * model.grid.dx;
    let mut slid = 0.0;
    for _ in 0..30 {
        let before = model.z.clone();
        model.step();
        slid += model.stats().landslide_rate;
        let land: Vec<usize> = (0..before.len()).filter(|&i| !model.base_level[i]).collect();
        let lost: f64 =
            land.iter().map(|&i| before[i] - model.z[i]).sum::<f64>() * cell_area / model.params.dt;
        let exported = model.stats().sediment_export;
        assert!((lost / exported - 1.0).abs() < 1.0e-9, "land lost {lost}, the sea received {exported}");
    }
    assert!(slid > 0.0, "the escarpment wall should be failing");
}

/// Above the channel head there is no river: those cells neither cut nor
/// receive deposits, so with nothing else at work they rise with the uplift.
#[test]
fn rivers_begin_only_where_enough_water_gathers() {
    let mut model = block(40, 1.0, 0.0);
    let channel_area = 12.0 * model.grid.dx * model.grid.dx;
    model.params.channel_area = channel_area;
    model.params.deposition = 1.0;
    for _ in 0..50 {
        model.step();
    }
    let (mut hillslope, mut channel) = (0, 0);
    for i in 0..model.grid.len() {
        if model.base_level[i] {
            continue;
        }
        if model.flow.area[i] < channel_area {
            assert_eq!(model.erosion_rate[i], 0.0, "hillslope cell {i} changed");
            hillslope += 1;
        } else if model.erosion_rate[i] > 0.0 {
            channel += 1;
        }
    }
    assert!(hillslope > 500 && channel > 50, "{hillslope} hillslope cells, {channel} channels cutting");
}

/// With rock that varies from place to place, steady state still means each
/// channel erodes at the uplift rate, so its slope is set by its own rock:
/// `S = U / (K t) (A/A0)^-m`, where `t` is the local texture multiplier.
#[test]
fn steady_state_with_rock_texture_follows_the_local_rock() {
    let mut model = block(40, 1.0, 0.0);
    model.params.texture_strength = 0.6;
    model.params.texture_scale = 2000.0;
    for _ in 0..2500 {
        model.step();
    }
    let Params { m, uplift_rate, .. } = model.params;
    let k = model.strat.materials[0].erodibility;
    let (lowest, highest) = model
        .texture
        .iter()
        .fold((f64::INFINITY, 0.0f64), |(lo, hi), &t| (lo.min(t), hi.max(t)));
    assert!(highest / lowest > 3.0, "the rock should vary: {lowest} to {highest}");
    for i in 0..model.grid.len() {
        let r = model.flow.receiver[i] as usize;
        if r == i {
            continue;
        }
        let rate = model.erosion_rate[i];
        assert!((rate / uplift_rate - 1.0).abs() < 1.0e-3, "cell {i}: erosion {rate:e}");
        let slope = (model.z[i] - model.z[r]) / model.flow.dist[i];
        let expected = uplift_rate / (k * model.texture[i]) * (model.flow.area[i] / A0).powf(-m);
        assert!((slope / expected - 1.0).abs() < 1.0e-2, "cell {i}: slope {slope} vs {expected}");
    }
}

/// Under fast uplift, hillslopes steepen until they fail, so landslides hold
/// them near the threshold angle however fast the land rises (Burbank et al.
/// 1996; Montgomery & Brandon 2002). Without landslides they grow far
/// steeper.
#[test]
fn landslides_hold_hillslopes_near_the_threshold_angle() {
    let critical = 0.6;
    let run = |landslides: bool| {
        let mut model = block(48, 1.0, 0.01);
        model.params.uplift_rate = 2.0e-3;
        model.params.dt = 5_000.0;
        model.params.channel_area = 8.0 * model.grid.dx * model.grid.dx;
        if landslides {
            model.params.critical_slope = critical;
        }
        for _ in 0..1500 {
            model.step();
        }
        let channel_area = model.params.channel_area;
        let slopes: Vec<f64> = (0..model.grid.len())
            .filter(|&i| !model.base_level[i] && model.flow.area[i] < channel_area)
            .map(|i| steepest_descent(&model, i))
            .collect();
        let mean = slopes.iter().sum::<f64>() / slopes.len() as f64;
        let max = slopes.iter().copied().fold(0.0, f64::max);
        let near = slopes.iter().filter(|&&s| s > 0.8 * critical).count() as f64 / slopes.len() as f64;
        (mean, max, near)
    };
    let (mean_free, max_free, _) = run(false);
    let (mean, max, near) = run(true);
    assert!(max_free > 2.0 * critical, "without landslides slopes should grow steep: max {max_free}");
    assert!(mean_free > mean, "{mean_free} vs {mean}");
    assert!(max < 1.2 * critical, "with landslides the steepest hillslope is {max}");
    assert!(near > 0.4, "most hillslopes should sit near the threshold: {near}");
}


/// Water weighs on the plate: when the sea rises over flooded land, a rigid
/// plate sinks by the compensation factor times the water added, counted as
/// crust (1030 / 2700 of it).
#[test]
fn a_rising_sea_loads_the_plate() {
    let grid = Grid::new(30, 30, 1000.0);
    let n = grid.len();
    // Low land 20 m below the sea, open ocean all round.
    let z = vec![-20.0; n];
    let base: Vec<bool> = (0..n).map(|i| {
        let (x, y) = (i % 30, i / 30);
        x == 0 || y == 0 || x == 29 || y == 29
    }).collect();
    let params = Params {
        k_scale: 0.0,
        diffusivity: 0.0,
        isostasy: 0.8,
        sea_level: 0.0,
        ..Params::default()
    };
    let mut model = Model::new(grid, z, base, vec![0.0; n], Stratigraphy::uniform(1.0e-3), params);
    model.step();
    assert!(model.rebound_rate.abs() < 1.0e-12, "nothing has changed yet");
    model.params.sea_level = 50.0;
    model.step();
    let dt = model.params.dt;
    let expected = -0.8 * 50.0 * sea::WATER_DENSITY / 2700.0 / dt;
    assert!((model.rebound_rate / expected - 1.0).abs() < 1.0e-12, "{} vs {expected}", model.rebound_rate);
}

/// Sediment is lighter than the rock it came from, so moving rock downhill
/// as sediment lightens the column: a rigid plate rises by the compensation
/// factor times the mass lost, counted as crust.
#[test]
fn sediment_is_counted_at_its_own_density() {
    let grid = Grid::new(48, 8, 100.0);
    let n = grid.len();
    let z: Vec<f64> = (0..n).map(|i| if i % 48 < 24 { 300.0 } else { 100.0 }).collect();
    let params = Params {
        k_scale: 0.0,
        diffusivity: 0.05,
        dt: 10_000.0,
        isostasy: 0.8,
        ..Params::default()
    };
    let strat = Stratigraphy::uniform(1.0e-3);
    let sediment = strat.materials[strat.sediment as usize].density;
    assert!(sediment < 2700.0);
    let mut model = Model::new(grid, z, vec![false; n], vec![0.0; n], strat, params);
    model.step();
    let moved: f64 = (0..n).map(|i| model.cover.total(i)).sum::<f64>() / n as f64;
    assert!(moved > 0.1, "creep should have moved real material: {moved} m on average");
    let lightened = moved * (2700.0 - sediment) / 2700.0 / model.params.dt;
    assert!((model.rebound_rate / (0.8 * lightened) - 1.0).abs() < 1.0e-9);
}


/// Stretching drives subsidence on its own (air-loaded); water filling the
/// sinking land weighs it down further. On a strengthless plate the two
/// together should give the water-loaded subsidence of the stretching model
/// with the model's own densities: air-loaded x rho_m / (rho_m - rho_w).
#[test]
fn stretching_under_water_gives_water_loaded_subsidence() {
    let size = 20;
    let grid = Grid::new(size, size, 2000.0);
    let n = grid.len();
    // Land just under the sea, open ocean all round, all of it stretched.
    let z = vec![-10.0; n];
    let base: Vec<bool> = (0..n)
        .map(|i| {
            let (x, y) = (i % size, i / size);
            x == 0 || y == 0 || x == size - 1 || y == size - 1
        })
        .collect();
    let params = Params {
        dt: 20_000.0,
        k_scale: 0.0,
        diffusivity: 0.0,
        isostasy: 2700.0 / 3300.0,
        elastic_thickness: 0.0,
        ..Params::default()
    };
    let mut model = Model::new(grid, z, base, vec![0.0; n], Stratigraphy::uniform(1.0e-3), params);
    let (start, end) = (0.0, 10.0e6);
    let beta = 2.0;
    model.rift = Some(Rift::new(&model.grid, start, end, vec![beta; n], Vec::new()));
    let loading = 3300.0 / (3300.0 - sea::WATER_DENSITY);
    let centre = model.grid.idx(size / 2, size / 2);
    while model.time < end {
        model.step();
    }
    let sunk = -10.0 - model.z[centre];
    let expected = rift::initial_subsidence(beta) * loading;
    assert!((sunk / expected - 1.0).abs() < 0.01, "after rifting: {sunk} m vs {expected} m");
    // One thermal time constant later.
    let tau = rift::thermal_time();
    while model.time < end + tau {
        model.step();
    }
    let sunk = -10.0 - model.z[centre];
    let expected = (rift::initial_subsidence(beta)
        + (1.0 - (-1.0f64).exp()) * rift::thermal_subsidence(beta))
        * loading;
    assert!((sunk / expected - 1.0).abs() < 0.01, "after cooling: {sunk} m vs {expected} m");
}

/// On a plate with no strength a necking rift's push back cancels its extra
/// pull where it stands, so it sinks just as McKenzie's model says (here
/// under water, as in the test above).
#[test]
fn a_necking_rift_on_a_weak_plate_sinks_as_mckenzie_said() {
    let size = 20;
    let grid = Grid::new(size, size, 2000.0);
    let n = grid.len();
    let z = vec![-10.0; n];
    let base: Vec<bool> = (0..n)
        .map(|i| {
            let (x, y) = (i % size, i / size);
            x == 0 || y == 0 || x == size - 1 || y == size - 1
        })
        .collect();
    let params = Params {
        dt: 20_000.0,
        k_scale: 0.0,
        diffusivity: 0.0,
        isostasy: 2700.0 / 3300.0,
        elastic_thickness: 0.0,
        ..Params::default()
    };
    let mut model = Model::new(grid, z, base, vec![0.0; n], Stratigraphy::uniform(1.0e-3), params);
    let (start, end, beta) = (0.0, 10.0e6, 2.0);
    model.rift = Some(Rift::new(&model.grid, start, end, vec![beta; n], Vec::new()).with_necking(20_000.0));
    // One step past the end, for the plate to answer the last push.
    while model.time < end + model.params.dt {
        model.step();
    }
    let centre = model.grid.idx(size / 2, size / 2);
    let sunk = -10.0 - model.z[centre];
    let loading = 3300.0 / (3300.0 - sea::WATER_DENSITY);
    let expected = rift::initial_subsidence(beta) * loading;
    assert!((sunk / expected - 1.0).abs() < 0.01, "after rifting: {sunk} m vs {expected} m");
}

/// A rift that necks on a plate with strength lifts the land beside it
/// into flanks (Weissel & Karner 1989; Kooi et al. 1992), highest at the
/// rift's edge and fading inland over the plate's flexural length. Without
/// necking, or on a plate with no strength, the land beside it stays put.
#[test]
fn a_necking_rift_lifts_its_flanks() {
    let (nx, ny) = (64, 16);
    let run = |necking: f64, te: f64| {
        let grid = Grid::new(nx, ny, 2000.0);
        let n = grid.len();
        // High land, so that nothing floods. Stretching grows over 40 km
        // to a factor of 2 across the east of the map.
        let z = vec![3000.0; n];
        let base: Vec<bool> = (0..n).map(|i| i % nx == 0 || i % nx == nx - 1).collect();
        let params = Params {
            dt: 50_000.0,
            k_scale: 0.0,
            diffusivity: 0.0,
            inland_lowering: 0.0,
            isostasy: 2700.0 / 3300.0,
            elastic_thickness: te,
            ..Params::default()
        };
        let mut model = Model::new(grid, z, base, vec![0.0; n], Stratigraphy::uniform(1.0e-3), params);
        let beta: Vec<f64> = (0..n).map(|i| 1.0 + ((i % nx) as f64 - 24.0).clamp(0.0, 20.0) / 20.0).collect();
        model.rift = Some(Rift::new(&model.grid, 0.0, 10.0e6, beta, Vec::new()).with_necking(necking));
        while model.time < 10.0e6 + model.params.dt {
            model.step();
        }
        (0..nx).map(|x| model.z[(ny / 2) * nx + x] - 3000.0).collect::<Vec<f64>>()
    };
    let flank = |row: &[f64]| row[22];
    let necked = run(15_000.0, 20_000.0);
    eprintln!("{:?}", necked.iter().map(|v| v.round()).collect::<Vec<_>>());
    assert!(flank(&necked) > 200.0 && flank(&necked) < 2500.0, "flank uplift {} m", flank(&necked));
    // Highest near the rift, fading inland.
    assert!(necked[22] > necked[12] && necked[12] > necked[2]);
    // The rift floor still sinks, by about McKenzie's figure.
    let floor = necked[56];
    let mckenzie = rift::initial_subsidence(2.0);
    assert!(floor < -0.5 * mckenzie && floor > -2.0 * mckenzie, "rift floor {floor} m");
    // No necking, or no strength: the land beside the rift does not rise.
    for row in [run(0.0, 20_000.0), run(15_000.0, 0.0)] {
        assert!(flank(&row).abs() < 1.0, "flank moved {} m", flank(&row));
    }
}

/// Mantle-driven uplift raises the whole map by the set amount over the set
/// period, and isostasy does not answer it.
#[test]
fn dynamic_uplift_raises_the_map_by_its_amount() {
    let size = 16;
    let grid = Grid::new(size, size, 1000.0);
    let n = grid.len();
    let base: Vec<bool> = (0..n).map(|i| i % size == 0).collect();
    let params = Params {
        dt: 100_000.0,
        k_scale: 0.0,
        diffusivity: 0.0,
        inland_lowering: 0.0,
        isostasy: 2700.0 / 3300.0,
        elastic_thickness: 20_000.0,
        dynamic_uplift: 1000.0,
        dynamic_start: 2.0e6,
        dynamic_end: 6.0e6,
        ..Params::default()
    };
    let mut model = Model::new(grid, vec![500.0; n], base, vec![0.0; n], Stratigraphy::uniform(1.0e-3), params);
    while model.time < 4.0e6 - 1.0 {
        model.step();
    }
    for i in 0..n {
        assert!((model.z[i] - 1000.0).abs() < 1.0e-6, "half way, cell {i} at {}", model.z[i]);
    }
    while model.time < 8.0e6 {
        model.step();
    }
    for i in 0..n {
        assert!((model.z[i] - 1500.0).abs() < 1.0e-6, "at the end, cell {i} at {}", model.z[i]);
    }
}

/// With nothing else at work, a fault moves the land by exactly its throw
/// times its profile: down on the hanging wall, up a fraction of that on
/// the footwall.
#[test]
fn faults_offset_the_land_by_their_throw() {
    let size = 40;
    let grid = Grid::new(size, size, 500.0);
    let n = grid.len();
    let params = Params { k_scale: 0.0, diffusivity: 0.0, ..Params::default() };
    let mut model = Model::new(grid, vec![500.0; n], vec![false; n], vec![0.0; n], Stratigraphy::uniform(1.0e-3), params);
    let fault = Fault {
        from: (10_100.0, 0.0),
        to: (10_100.0, 20_000.0),
        hanging_wall: (1.0, 0.0),
        throw: 800.0,
        footwall_ratio: 0.2,
        decay: 3000.0,
    };
    model.rift = Some(Rift::new(&model.grid, 0.0, 2.0e6, vec![1.0; n], vec![fault]));
    while model.time < 2.0e6 {
        model.step();
    }
    let motion = model.rift.as_ref().unwrap().fault_motion().to_vec();
    for i in 0..n {
        assert!((model.z[i] - 500.0 - motion[i]).abs() < 1.0e-6, "cell {i}");
    }
    // Either side of the trace (400 m east, 100 m west of it): most of the
    // throw down, a fifth of it up.
    let (hanging, footwall) = (model.grid.idx(21, 20), model.grid.idx(20, 20));
    assert!(model.z[hanging] < 500.0 - 0.85 * 800.0, "hanging wall at {}", model.z[hanging]);
    assert!(model.z[footwall] > 500.0 + 0.18 * 800.0, "footwall at {}", model.z[footwall]);
}

/// An inland edge that sinks below sea level opens to the ocean, and the
/// sea floods in over the land it can reach.
#[test]
fn a_sinking_edge_opens_to_the_sea() {
    let size = 30;
    let grid = Grid::new(size, size, 1000.0);
    let n = grid.len();
    let z: Vec<f64> = (0..n).map(|i| 200.0 + (i % size) as f64).collect();
    let base: Vec<bool> = (0..n).map(|i| i % size == size - 1).collect();
    let params = Params { k_scale: 0.0, diffusivity: 0.0, ..Params::default() };
    let mut model = Model::new(grid, z, base, vec![0.0; n], Stratigraphy::uniform(1.0e-3), params);
    let edge = model.grid.idx(size - 1, 10);
    assert!(!model.ocean[edge]);
    // Stretch the eastern third hard.
    let beta: Vec<f64> = (0..n).map(|i| if i % size > 2 * size / 3 { 4.0 } else { 1.0 }).collect();
    model.rift = Some(Rift::new(&model.grid, 0.0, 5.0e6, beta, Vec::new()));
    while model.time < 5.0e6 {
        model.step();
    }
    assert!(model.ocean[edge], "the edge should have opened to the ocean at {} m", model.z[edge]);
    let flooded = (0..n).filter(|&i| model.sea[i] && !model.base_level[i]).count();
    assert!(flooded > 100, "the sea should flood the sunken land: {flooded} cells");
    assert!((0..n).filter(|&i| i % size < size / 2).all(|i| !model.sea[i]), "the unstretched west stays dry");
}

/// The full story: basalt buries the plain, the east rifts and opens to the
/// sea, and the land is left to erode.
#[test]
fn flood_basalt_rifts_into_a_margin() {
    let mut model = Scenario::BasaltToEscarpment.build(64, 64, 2);
    while model.time < 30.0e6 {
        model.step();
    }
    let s = model.stats();
    assert!(model.z.iter().all(|z| z.is_finite()));
    let east = model.grid.idx(63, 32);
    assert!(model.ocean[east], "the east edge should be ocean after breakup");
    assert!(s.sea_fraction > 0.05, "the sunken margin should be under the sea: {}", s.sea_fraction);
    let basalt = model.strat.materials.iter().position(|m| m.name == "Flood basalt").unwrap() as u8;
    let west: Vec<usize> = (0..model.grid.len()).filter(|i| i % 64 < 24).collect();
    let capped = west.iter().filter(|&&i| model.material[i] == basalt).count();
    assert!(capped * 2 > west.len(), "the western plateau keeps its basalt: {capped} of {}", west.len());
    // Most of the basalt's weight is taken up by the plate sinking beneath
    // it, but the plateau still stands above the plain it buried (and the
    // rift's necking lifts the land beside it), while the margin has sunk
    // below the sea.
    let high = west.iter().map(|&i| model.z[i]).sum::<f64>() / west.len() as f64;
    assert!(high > 800.0, "the plateau stands above the old plain: {high} m");
    let margin: Vec<usize> = (0..model.grid.len()).filter(|i| i % 64 > 56).collect();
    let low = margin.iter().map(|&i| model.z[i]).sum::<f64>() / margin.len() as f64;
    assert!(low < model.sea_level - 500.0, "the outer margin lies deep under the sea: {low} m");
    // Lava that reaches the inland edges is matched by lava from beyond.
    let episode = model.volcanism.as_ref().unwrap();
    assert_eq!(episode.lost, 0.0, "no lava should leave through the inland edges");
}

/// The Drakensberg margin is laid out from its east edge, so it needs a long
/// map: the rift, 200 km of land bending down toward it, and some plateau.
#[test]
#[should_panic(expected = "the Drakensberg margin needs a map at least")]
fn the_drakensberg_margin_needs_a_long_map() {
    Scenario::DrakensbergMargin.build(256, 256, 1);
}

/// Its land is bent down toward the rift from the divide, 292 km in from
/// the east edge: not at all behind the divide, and half the drop halfway to
/// the rift's hinge (92 km in).
#[test]
fn the_drakensberg_margin_bends_down_from_its_divide() {
    let model = Scenario::DrakensbergMargin.build(900, 8, 1);
    let motion = model.rift.as_ref().expect("a rift").fault_motion();
    let width = 900.0 * 400.0;
    let at = |from_east: f64| motion[((width - from_east) / 400.0).round() as usize];
    // (The faults' motion fades with distance but never quite to nothing.)
    assert!(at(320_000.0).abs() < 1.0e-6, "behind the divide: {}", at(320_000.0));
    assert!(at(292_000.0).abs() < 1.0e-6, "at the divide: {}", at(292_000.0));
    let drop = terra_core::scenario::MONOCLINE_DROP;
    assert!((at(192_000.0) + 0.5 * drop).abs() < 1.0, "halfway: {}", at(192_000.0));
    assert!(at(242_000.0) > at(192_000.0) && at(192_000.0) > at(142_000.0), "steadily down toward the rift");
}
