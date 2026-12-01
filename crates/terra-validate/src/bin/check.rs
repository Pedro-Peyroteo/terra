//! Run a scenario from the scenarios pass and check it against what it was
//! built to show.
//!
//! ```text
//! cargo run --release -p terra-validate --bin check -- old-range [size] [erodibility] [uplift]
//! ```
//!
//! `erodibility` overrides the scenario's rock erodibility, for calibrating
//! the one setting that is fitted, and `uplift` its rate of uplift during
//! the orogeny, mm/yr.
//!
//! The old range (the southern Appalachians, 330 Ma to the present) against:
//! * Matmon et al. (2003), cosmogenic nuclides in the Great Smoky Mountains:
//!   erosion 25 to 30 m/Myr today, the same across the range; about
//!   30 m/Myr through the Mesozoic and Cenozoic; 100 m/Myr or more while the
//!   range was being built.
//! * Apatite fission tracks in the Blue Ridge: about 20 m/Myr from the
//!   Middle Jurassic to the Late Cretaceous.
//! * The Great Smoky Mountains stand about 1.6 km above the valleys beside
//!   them (Clingmans Dome 2025 m, Gatlinburg about 445 m).

use terra_core::{Model, Scenario};

/// A moment kept: when, and each cell's surface and rock uplift.
struct Snapshot {
    age: f64,
    z: Vec<f64>,
    uplift: Vec<f64>,
}

impl Snapshot {
    fn take(model: &Model, age: f64) -> Self {
        Self { age, z: model.z.clone(), uplift: model.rock_uplift.clone() }
    }

    /// Rock removed at cell `i` since this moment, m.
    fn removed(&self, model: &Model, i: usize) -> f64 {
        (model.rock_uplift[i] - self.uplift[i]) - (model.z[i] - self.z[i])
    }
}

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len().max(1) as f64
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("old-range") => old_range(&args[1..]),
        other => panic!("unknown scenario {other:?}: use old-range"),
    }
}

fn old_range(args: &[String]) {
    let size: usize = args.first().map_or(256, |s| s.parse().expect("size"));
    let mut model = Scenario::OldRange.build(size, size, 1);
    if let Some(k) = args.get(1).map(|s| s.parse::<f64>().expect("erodibility")) {
        model.strat.materials[0].erodibility = k;
        println!("rock erodibility {k:e}");
    }
    if let Some(mm) = args.get(2).map(|s| s.parse::<f64>().expect("uplift, mm/yr")) {
        model.params.uplift_rate = mm / 1000.0;
        println!("uplift {mm} mm/yr during the orogeny");
    }
    let start = 330.0;
    let age = |model: &Model| start - model.time / 1.0e6;
    // The range: where the uplift was over half its peak.
    let peak = model.uplift_pattern.iter().cloned().fold(0.0, f64::max);
    let range: Vec<usize> = (0..model.grid.len()).filter(|&i| model.uplift_pattern[i] > 0.5 * peak).collect();
    // Blocks about 10 km across, for erosion averaged over basins of about
    // 100 km², as the cosmogenic samples average it.
    let (nx, dx) = (model.grid.nx, model.grid.dx);
    let block = (10_000.0 / dx).round().max(1.0) as usize;
    println!("{} at {size} x {size} cells of {dx} m, from {start} Ma to the present", Scenario::OldRange.name());
    println!();
    println!("   age  highest   relief   erosion over the last 10 Myr: mean, blocks from to");

    let mut history: Vec<Snapshot> = vec![Snapshot::take(&model, start)];
    let mut rates: Vec<(f64, f64)> = Vec::new();
    while age(&model) > 1.0e-9 {
        model.step();
        let now = age(&model);
        let last = history.last().unwrap();
        if last.age - now >= 10.0 - 1.0e-9 {
            let rate = |i: usize| last.removed(&model, i) / 10.0;
            let rates_here: Vec<f64> = range.iter().map(|&i| rate(i)).collect();
            let mut blocks: Vec<f64> = Vec::new();
            for by in (0..model.grid.ny).step_by(block) {
                for bx in (0..nx).step_by(block) {
                    let cells: Vec<f64> = range
                        .iter()
                        .filter(|&&i| (i % nx) / block == bx / block && (i / nx) / block == by / block)
                        .map(|&i| rate(i))
                        .collect();
                    if cells.len() * 2 >= block * block {
                        blocks.push(mean(&cells));
                    }
                }
            }
            let low = blocks.iter().cloned().fold(f64::INFINITY, f64::min);
            let high = blocks.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            let heights: Vec<f64> = range.iter().map(|&i| model.z[i]).collect();
            let highest = heights.iter().cloned().fold(f64::MIN, f64::max);
            let lowest = heights.iter().cloned().fold(f64::MAX, f64::min);
            let mean_rate = mean(&rates_here);
            rates.push((now, mean_rate));
            println!(
                "{now:6.0}  {highest:6.0} m  {:6.0} m   {mean_rate:7.1} m/Myr   {low:6.1} to {high:6.1}",
                highest - lowest
            );
            history.push(Snapshot::take(&model, now));
        }
    }
    let during = |from: f64, to: f64| {
        let picked: Vec<f64> = rates.iter().filter(|r| r.0 < from && r.0 >= to - 1.0e-9).map(|r| r.1).collect();
        mean(&picked)
    };
    println!();
    println!("Against published values                          model         published");
    println!("erosion while the range was built, 330-260 Ma {:8.0} m/Myr     100 m/Myr or more (Matmon et al. 2003)", during(331.0, 260.0));
    let fastest = rates.iter().filter(|r| r.0 >= 260.0 - 1.0e-9).map(|r| r.1).fold(0.0, f64::max);
    println!("  at its fastest                               {:8.0} m/Myr", fastest);
    println!("erosion in the Jurassic and Cretaceous         {:8.1} m/Myr     about 20 m/Myr (apatite fission tracks)", during(200.0, 66.0));
    println!("erosion in the Mesozoic and Cenozoic           {:8.1} m/Myr     about 30 m/Myr (Matmon et al. 2003)", during(252.0, 0.0));
    println!("erosion over the last 10 Myr                   {:8.1} m/Myr     25 to 30 m/Myr, even across the range", rates.last().map_or(f64::NAN, |r| r.1));
    let heights: Vec<f64> = range.iter().map(|&i| model.z[i]).collect();
    let highest = heights.iter().cloned().fold(f64::MIN, f64::max);
    println!("highest point                                  {:8.0} m         2025 m (Clingmans Dome)", highest);
    let lowest = heights.iter().cloned().fold(f64::MAX, f64::min);
    println!("relief across the range                        {:8.0} m         about 1600 m above the valleys beside it", highest - lowest);
}
