//! Run a scenario through its history and compare it with the Drakensberg:
//! its escarpment's position over time, how much rock has been removed
//! where published studies measured it, and the present-day landscape,
//! zone by zone.
//!
//! ```text
//! cargo run --release -p terra-validate --bin compare -- <escarpment|margin> <size> [seed]
//! ```
//!
//! Ages are millions of years before present on each scenario's clock: the
//! escarpment scenario starts 150 Ma, the margin (flood basalt to
//! escarpment) 183 Ma, and both run to the present.
//!
//! Published values compared with:
//! * Fleming et al. (1999), cosmogenic chlorine-36 in basalt, southern
//!   Drakensberg: the escarpment retreats 50 to 95 m/Myr and its summits
//!   lower about 6 m/Myr, over the last 10^4 to 10^6 years.
//! * Brown, Summerfield & Gleadow (2002), apatite fission tracks: about
//!   3.1 ± 1.2 km of rock removed since about 91 Ma 30 km seaward of the
//!   escarpment; 1.7 ± 0.5 km since about 78 Ma west of the Lesotho
//!   Highlands; at least 4.5 km in the coastal zone since breakup (about
//!   130 Ma); rates falling to about 10 m/Myr through the Tertiary.
//! * van der Beek et al. (2002), a surface-process model fitted to those
//!   data: the escarpment has retreated less than 25 km since breakup.

use terra_core::{Model, Scenario};
use terra_validate::measure::{Report, Terrain};

/// A moment kept for later: when, and each cell's surface and rock uplift.
struct Snapshot {
    age: f64,
    z: Vec<f64>,
    uplift: Vec<f64>,
}

impl Snapshot {
    fn take(model: &Model, age: f64) -> Self {
        Self { age, z: model.z.clone(), uplift: model.rock_uplift.clone() }
    }

    /// Rock removed at cell `i` since this moment, m: the rock carried up
    /// less the rise of the surface (negative where sediment built up).
    fn removed(&self, model: &Model, i: usize) -> f64 {
        (model.rock_uplift[i] - self.uplift[i]) - (model.z[i] - self.z[i])
    }
}

fn median(mut v: Vec<f64>) -> f64 {
    v.retain(|x| x.is_finite());
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (scenario, start) = match args.first().map(String::as_str) {
        Some("escarpment") => (Scenario::Escarpment, 150.0),
        Some("margin") => (Scenario::BasaltToEscarpment, 183.0),
        other => panic!("unknown scenario {other:?}: use escarpment or margin"),
    };
    let size: usize = args.get(1).map_or(256, |s| s.parse().expect("size"));
    let seed: u64 = args.get(2).map_or(1, |s| s.parse().expect("seed"));
    let mut model = scenario.build(size, size, seed);
    let age = |model: &Model| start - model.time / 1.0e6;
    println!("{} at {size} x {size} cells of {} m, from {start} Ma to the present", scenario.name(), model.grid.dx);
    println!();
    println!("   age  crest from west  crest   plateau  in front  face   coast in front");

    let mut snapshots: Vec<Snapshot> = Vec::new();
    let marks = [130.0, 91.0, 78.0, 10.0];
    let mut history: Vec<(f64, f64)> = Vec::new();
    let mut next_print = start - 10.0;
    while age(&model) > 1.0e-9 {
        model.step();
        let now = age(&model);
        for &mark in &marks {
            if now <= mark && !snapshots.iter().any(|s| s.age == mark) && mark < start {
                snapshots.push(Snapshot::take(&model, mark));
            }
        }
        if now <= next_print + 1.0e-9 {
            next_print -= 10.0;
            let e = Terrain::from_model(&model).escarpment();
            history.push((now, e.inland));
            println!(
                "{now:6.0}  {:8.1} km  {:7.0} m {:7.0} m {:7.0} m  {:.3}  {:6.1} km",
                e.inland / 1000.0,
                e.crest_height,
                e.plateau,
                e.below,
                e.face,
                e.to_coast / 1000.0
            );
        }
    }

    let t = Terrain::from_model(&model);
    let report = Report::of(&t);
    let e = &report.escarpment;
    let since = |mark: f64| snapshots.iter().find(|s| s.age == mark);
    let km = |m: f64| (m / t.dx).round() as isize;
    // Cells by row, relative to each row's crest (positive is seaward).
    let around_crest = |offset: f64| -> Vec<usize> {
        e.crests
            .iter()
            .enumerate()
            .filter_map(|(y, &c)| {
                let x = c as isize + km(offset);
                (x >= 0 && (x as usize) < t.nx && t.land[y * t.nx + x as usize]).then(|| y * t.nx + x as usize)
            })
            .collect()
    };
    let zone = |from: f64, to: f64| -> Vec<usize> {
        let mask = t.zone_by_crest(e, from, to);
        (0..t.len()).filter(|&i| mask[i]).collect()
    };
    let near_coast: Vec<usize> = e
        .coasts
        .iter()
        .enumerate()
        .flat_map(|(y, &coast)| (coast.saturating_sub(km(20_000.0) as usize)..coast).map(move |x| (y, x)))
        .map(|(y, x)| y * t.nx + x)
        .filter(|&i| t.land[i])
        .collect();

    println!();
    print!("{report}");
    println!();
    println!("Against published values                         model         published");
    // The crest's position at the sample nearest an age (the samples fall
    // every 10 Myr from the start, not on round ages).
    let nearest = |age: f64| {
        history
            .iter()
            .min_by(|a, b| (a.0 - age).abs().total_cmp(&(b.0 - age).abs()))
            .copied()
    };
    if let Some((then, inland)) = nearest(10.0) {
        println!(
            "escarpment retreat, last {then:.0} Myr            {:8.0} m/Myr     50 to 95 m/Myr (Fleming et al. 1999)",
            (inland - e.inland) / then
        );
    }
    if let Some((then, inland)) = nearest(130.0) {
        println!(
            "escarpment retreat since {then:.0} Ma            {:8.1} km        under 25 km since 130 Ma (van der Beek et al. 2002)",
            (inland - e.inland) / 1000.0
        );
    }
    if e.inland < 10_000.0 {
        println!("(the escarpment has reached the map's west edge: its retreat and the plateau's figures are cut short)");
    }
    if let Some(s) = since(10.0) {
        let plateau = zone(-1.0e9, -5000.0);
        let rate = median(plateau.iter().map(|&i| s.removed(&model, i) / 10.0).collect());
        println!("summit and plateau lowering, last 10 Myr   {:8.1} m/Myr     about 6 m/Myr (Fleming et al. 1999)", rate);
        let lowland = zone(15_000.0, 1.0e9);
        let rate = median(lowland.iter().map(|&i| s.removed(&model, i) / 10.0).collect());
        println!("lowland denudation, last 10 Myr            {:8.1} m/Myr     about 10 m/Myr in the Tertiary (Brown et al. 2002)", rate);
    }
    if let Some(s) = since(91.0) {
        let removed = median(around_crest(30_000.0).iter().map(|&i| s.removed(&model, i)).collect());
        println!("removed since 91 Ma, 30 km seaward         {:8.2} km        3.1 ± 1.2 km (Brown et al. 2002)", removed / 1000.0);
    }
    if let Some(s) = since(78.0) {
        let far = zone(-1.0e9, -30_000.0);
        let removed = median(far.iter().map(|&i| s.removed(&model, i)).collect());
        println!(
            "removed since 78 Ma, >30 km behind crest   {:8.2} km        1.7 ± 0.5 km west of Lesotho (Brown et al. 2002)",
            removed / 1000.0
        );
    }
    if let Some(s) = since(130.0) {
        let removed = median(near_coast.iter().map(|&i| s.removed(&model, i)).collect());
        println!("removed since 130 Ma, within 20 km of coast{:8.2} km        at least 4.5 km (Brown et al. 2002)", removed / 1000.0);
    }
}
