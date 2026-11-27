//! Measure real terrain or a model run with the same code.
//!
//! ```text
//! cargo run --release -p terra-validate --bin measure -- drakensberg [north|south]
//! cargo run --release -p terra-validate --bin measure -- model <scenario> <size> <Myr> [seed]
//! ```
//!
//! The Drakensberg swaths run 360 km east from 28°E (the Lesotho highlands,
//! the escarpment, the KwaZulu-Natal midlands and the coast) at the model's
//! 400 m cells, 60 km from north to south: the north swath from 28.7°S, the
//! south one from 29.3°S. They need the elevation tiles in
//! `data/copernicus-glo90` (see the crate's README).

use std::path::Path;
use terra_core::Scenario;
use terra_validate::dem::Mosaic;
use terra_validate::measure::{Report, Terrain};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("drakensberg") => {
            let north = match args.get(1).map(String::as_str).unwrap_or("south") {
                "north" => -28.7,
                "south" => -29.3,
                other => panic!("unknown swath {other:?}: use north or south"),
            };
            let mosaic = Mosaic::read_dir(Path::new("data/copernicus-glo90")).expect("elevation tiles");
            let (nx, ny, dx) = (900, 150, 400.0);
            let z = mosaic.grid(28.0, north, nx, ny, dx, 4).expect("data everywhere in the swath");
            let t = Terrain::from_heights(nx, ny, dx, z);
            println!("Drakensberg swath from {:.1}°S, {nx} x {ny} cells of {dx} m", -north);
            print!("{}", Report::of(&t));
        }
        Some("model") => {
            let scenario = match args.get(1).map(String::as_str) {
                Some("escarpment") => Scenario::Escarpment,
                Some("margin") => Scenario::BasaltToEscarpment,
                other => panic!("unknown scenario {other:?}: use escarpment or margin"),
            };
            let size: usize = args.get(2).map_or(256, |s| s.parse().expect("size"));
            let myr: f64 = args.get(3).map_or(30.0, |s| s.parse().expect("time in Myr"));
            let seed: u64 = args.get(4).map_or(1, |s| s.parse().expect("seed"));
            let mut model = scenario.build(size, size, seed);
            while model.time < myr * 1.0e6 {
                model.step();
            }
            let t = Terrain::from_model(&model);
            println!("{} at {:.1} Myr, {size} x {size} cells of {} m", scenario.name(), model.time / 1.0e6, model.grid.dx);
            print!("{}", Report::of(&t));
        }
        _ => panic!("use: drakensberg [north|south] | model <scenario> <size> <Myr> [seed]"),
    }
}
