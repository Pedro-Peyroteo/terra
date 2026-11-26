//! Run a scenario headless and write shaded-relief PNG snapshots.
//!
//! ```text
//! cargo run --release -p terra-core --example render -- escarpment 512 3000 6 [flow]
//!                                                       scenario  size steps frames
//! ```

use std::fs::File;
use std::io::BufWriter;
use std::time::Instant;
use terra_core::{Model, Scenario};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let scenario = match args.first().map(String::as_str).unwrap_or("escarpment") {
        "escarpment" => Scenario::Escarpment,
        "lava" => Scenario::LavaPlateau,
        "margin" => Scenario::BasaltToEscarpment,
        "belt" => Scenario::MountainBelt,
        "ice" => Scenario::GlaciatedRange,
        "block" => Scenario::UpliftingBlock,
        other => panic!("unknown scenario {other:?}: use escarpment, belt or block"),
    };
    let size: usize = args.get(1).map_or(512, |s| s.parse().expect("size"));
    let steps: usize = args.get(2).map_or(2000, |s| s.parse().expect("steps"));
    let frames: usize = args.get(3).map_or(4, |s| s.parse().expect("frames")).max(1);

    std::fs::create_dir_all("out").expect("create out/");
    let mut model = scenario.build(size, size, 1);
    // Optional fifth argument: "single" for single-direction flow, or the
    // exponent for shared flow. Default: whatever the scenario sets.
    match args.get(4).map(String::as_str) {
        None => {}
        Some("single") => model.params.multiple_flow = false,
        Some(exponent) => {
            model.params.multiple_flow = true;
            model.params.flow_exponent = exponent.parse().expect("flow exponent");
        }
    }
    let mut tag = args.first().cloned().unwrap_or_else(|| "escarpment".into());
    if let Some(flow) = args.get(4) {
        tag = format!("{tag}_{flow}");
    }
    write_png(&model, &format!("out/{tag}_0.png"));

    let started = Instant::now();
    for frame in 1..=frames {
        let target = steps * frame / frames;
        let done = steps * (frame - 1) / frames;
        for _ in done..target {
            model.step();
        }
        let s = model.stats();
        println!(
            "{:8.2} Myr  elev {:6.0}..{:6.0} m (mean {:6.0})  erosion {:7.2} m/Myr  \
             lakes {:5.2}%  cover {:7.2} m  passes {}  lava {:6.0} km3  \
             rain {:.2}..{:.2} (mean {:.2}) m/yr  sea {:5.0} m ({:4.1}%)  ice {:4.1}% (max {:3.0} m, ELA {:4.0} m)",
            model.time / 1.0e6,
            s.min_elevation,
            s.max_elevation,
            s.mean_elevation,
            s.mean_erosion_rate * 1.0e6,
            s.lake_fraction * 100.0,
            s.mean_cover,
            s.solver_passes,
            s.lava_erupted * 1.0e-9,
            s.rain_min,
            s.rain_max,
            s.rain_mean,
            s.sea_level,
            s.sea_fraction * 100.0,
            s.ice_fraction * 100.0,
            s.max_ice,
            s.ela,
        );
        write_png(&model, &format!("out/{tag}_{frame}.png"));
    }
    let per_step = started.elapsed().as_secs_f64() * 1000.0 / steps.max(1) as f64;
    println!("{per_step:.1} ms per step at {size}x{size}");
}

fn write_png(model: &Model, path: &str) {
    let (nx, ny) = (model.grid.nx, model.grid.ny);
    let dx = model.grid.dx;
    let at = |x: usize, y: usize| model.z[y * nx + x];
    let light = normalize([-0.6, -0.6, 0.55]);
    let mut pixels = vec![0u8; nx * ny * 3];
    for y in 0..ny {
        for x in 0..nx {
            let i = y * nx + x;
            let (xl, xr) = (x.saturating_sub(1), (x + 1).min(nx - 1));
            let (yu, yd) = (y.saturating_sub(1), (y + 1).min(ny - 1));
            let gx = (at(xr, y) - at(xl, y)) / ((xr - xl) as f64 * dx);
            let gy = (at(x, yd) - at(x, yu)) / ((yd - yu) as f64 * dx);
            // Relief is subtle at these scales; exaggerate it for shading.
            let normal = normalize([-gx * 4.0, -gy * 4.0, 1.0]);
            let shade =
                (normal[0] * light[0] + normal[1] * light[1] + normal[2] * light[2]).max(0.0);
            let shade = 0.25 + 0.95 * shade;

            let mut rgb = model.strat.materials[model.material[i] as usize].color.map(|c| c as f64);
            // Rivers: blend toward blue with drainage area above ~5 square km.
            let river = ((model.flow.area[i] / 5.0e6).log10() / 2.0).clamp(0.0, 1.0);
            let water = [0.15, 0.35, 0.75];
            for c in 0..3 {
                rgb[c] = (rgb[c] * shade) * (1.0 - river) + water[c] * river;
                pixels[i * 3 + c] = (rgb[c].clamp(0.0, 1.0).powf(1.0 / 2.2) * 255.0) as u8;
            }
        }
    }
    let file = BufWriter::new(File::create(path).expect("create png"));
    let mut encoder = png::Encoder::new(file, nx as u32, ny as u32);
    encoder.set_color(png::ColorType::Rgb);
    encoder.set_depth(png::BitDepth::Eight);
    encoder.write_header().unwrap().write_image_data(&pixels).unwrap();
}

fn normalize(v: [f64; 3]) -> [f64; 3] {
    let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    [v[0] / len, v[1] / len, v[2] / len]
}
