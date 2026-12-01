//! Run a scenario through its history and compare it with the Drakensberg:
//! its escarpment's position over time, how much rock has been removed
//! where published studies measured it, and the present-day landscape,
//! zone by zone.
//!
//! ```text
//! cargo run --release -p terra-validate --bin compare -- <escarpment|margin|drakensberg> <size> [seed] [cap]
//!     [lowland] [threshold] [creep] [cap-creep] [interior]
//! ```
//!
//! `size` is a number of cells a side, or a width and a height such as
//! `1000x150`. The Drakensberg margin needs a long strip (at least 830
//! cells); `MONOCLINE_DROP`, in metres, overrides how far its land is bent
//! down toward the rift.
//!
//! `cap` and `lowland` multiply the erodibility of the escarpment's cap
//! rocks (the flood basalt and the massive sandstone) and of the weaker
//! rocks beneath (the mudstones), for calibration; `threshold` sets the
//! landslide threshold slope, `creep` the hillslope diffusivity (m²/yr),
//! `cap-creep` the cap rocks' creep multiplier, and `interior` how fast the
//! interior beyond the inland edge wears down (m/Myr).
//! The last line of the output sums the run up on one line.
//!
//! Ages are millions of years before present on each scenario's clock: the
//! escarpment scenario starts 150 Ma, the margin (flood basalt to
//! escarpment) and the Drakensberg margin 183 Ma, and all run to the
//! present.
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

use terra_core::scenario::{drakensberg_margin, MONOCLINE_DROP};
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
        Some("drakensberg") => (Scenario::DrakensbergMargin, 183.0),
        other => panic!("unknown scenario {other:?}: use escarpment, margin or drakensberg"),
    };
    let (nx, ny): (usize, usize) = match args.get(1) {
        None => (256, 256),
        Some(s) => match s.split_once('x') {
            Some((w, h)) => (w.parse().expect("width"), h.parse().expect("height")),
            None => {
                let size = s.parse().expect("size");
                (size, size)
            }
        },
    };
    let seed: u64 = args.get(2).map_or(1, |s| s.parse().expect("seed"));
    let cap: f64 = args.get(3).map_or(1.0, |s| s.parse().expect("cap multiplier"));
    let lowland: f64 = args.get(4).map_or(1.0, |s| s.parse().expect("lowland multiplier"));
    let threshold: Option<f64> = args.get(5).map(|s| s.parse().expect("threshold slope"));
    let creep: Option<f64> = args.get(6).map(|s| s.parse().expect("hillslope diffusivity"));
    let cap_creep: Option<f64> = args.get(7).map(|s| s.parse().expect("cap creep multiplier"));
    let mut model = match scenario {
        Scenario::DrakensbergMargin => {
            let drop = std::env::var("MONOCLINE_DROP").map_or(MONOCLINE_DROP, |s| s.parse().expect("monocline drop, m"));
            println!("land bent down {drop} m toward the rift");
            drakensberg_margin(nx, ny, seed, drop)
        }
        _ => scenario.build(nx, ny, seed),
    };
    if let Some(slope) = threshold {
        model.params.critical_slope = slope;
        println!("landslide threshold slope {slope}");
    }
    if let Some(d) = creep {
        model.params.diffusivity = d;
        println!("hillslope diffusivity {d} m²/yr");
    }
    if let Some(m) = cap_creep {
        for material in &mut model.strat.materials {
            if matches!(material.name.as_str(), "Flood basalt" | "Massive sandstone" | "Dolerite") {
                material.creep = m;
            }
        }
        println!("cap rocks creep at {m} of that");
    }
    if let Some(rate) = args.get(8).map(|s| s.parse::<f64>().expect("interior lowering, m/Myr")) {
        model.params.inland_lowering = rate / 1.0e6;
        println!("the interior wears down {rate} m/Myr");
    }
    let shown_cap_creep = model.strat.materials.iter().find(|m| m.name == "Flood basalt").map_or(1.0, |m| m.creep);
    for material in &mut model.strat.materials {
        match material.name.as_str() {
            "Flood basalt" | "Massive sandstone" => material.erodibility *= cap,
            "Red mudstone" | "Beaufort mudstone" | "Ecca shale" => material.erodibility *= lowland,
            _ => {}
        }
    }
    if cap != 1.0 || lowland != 1.0 {
        println!("cap rocks' erodibility x {cap}, the mudstones' x {lowland}");
    }
    let age = |model: &Model| start - model.time / 1.0e6;
    println!("{} at {nx} x {ny} cells of {} m, from {start} Ma to the present", scenario.name(), model.grid.dx);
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
    let (mut recent, mut total, mut summit, mut low_rate) = (f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    if let Some((then, inland)) = nearest(10.0) {
        recent = (inland - e.inland) / then;
        println!(
            "escarpment retreat, last {then:.0} Myr            {:8.0} m/Myr     50 to 95 m/Myr (Fleming et al. 1999)",
            recent
        );
    }
    if let Some((then, inland)) = nearest(130.0) {
        total = (inland - e.inland) / 1000.0;
        println!(
            "escarpment retreat since {then:.0} Ma            {:8.1} km        under 25 km since 130 Ma (van der Beek et al. 2002)",
            total
        );
    }
    if e.inland < 10_000.0 {
        println!("(the escarpment has reached the map's west edge: its retreat and the plateau's figures are cut short)");
    }
    if let Some(s) = since(10.0) {
        let plateau = zone(-1.0e9, -5000.0);
        summit = median(plateau.iter().map(|&i| s.removed(&model, i) / 10.0).collect());
        println!("summit and plateau lowering, last 10 Myr   {:8.1} m/Myr     about 6 m/Myr (Fleming et al. 1999)", summit);
        let low = zone(15_000.0, 1.0e9);
        low_rate = median(low.iter().map(|&i| s.removed(&model, i) / 10.0).collect());
        println!("lowland denudation, last 10 Myr            {:8.1} m/Myr     about 10 m/Myr in the Tertiary (Brown et al. 2002)", low_rate);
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
    let lowland_zone = &report.zones[2];
    println!();
    println!(
        "SUMMARY cap {cap} lowland {lowland} threshold {:.2} creep {:.3} cap-creep {shown_cap_creep} interior {:.0}: \
         crest {:.0} plateau {:.0} front {:.0} face {:.3} | plateau slope {:.3} relief {:.0} | lowland slope {:.3} \
         relief {:.0} | retreat {:.0} m/Myr, {:.1} km since 130 Ma | summit {:.1} lowland {:.1} m/Myr",
        model.params.critical_slope,
        model.params.diffusivity,
        model.params.inland_lowering * 1.0e6,
        e.crest_height,
        e.plateau,
        e.below,
        e.face,
        report.zones[0].slope.p50,
        report.zones[0].relief.p50,
        lowland_zone.slope.p50,
        lowland_zone.relief.p50,
        recent,
        total,
        summit,
        low_rate
    );
}
