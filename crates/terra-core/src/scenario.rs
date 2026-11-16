//! Ready-made starting conditions.

use crate::model::{Model, Params};
use crate::noise;
use crate::strat::{Layer, Material, Stratigraphy};
use crate::Grid;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scenario {
    /// A high plateau of flat-lying rock beside a new, low coastline.
    Escarpment,
    /// A band of sustained uplift cutting through tilted hard and soft beds.
    MountainBelt,
    /// A uniformly uplifting block of uniform rock: the textbook test case.
    UpliftingBlock,
}

impl Scenario {
    pub const ALL: [Scenario; 3] =
        [Scenario::Escarpment, Scenario::MountainBelt, Scenario::UpliftingBlock];

    pub fn name(self) -> &'static str {
        match self {
            Scenario::Escarpment => "Rifted-margin escarpment",
            Scenario::MountainBelt => "Mountain belt",
            Scenario::UpliftingBlock => "Uplifting block",
        }
    }

    pub fn description(self) -> &'static str {
        match self {
            Scenario::Escarpment => {
                "A lava-capped plateau is left standing beside a new coastline (east). \
                 Rivers draining to the coast eat back into the plateau; the hard cap over \
                 soft sediments holds up a retreating wall. Inspired by the Drakensberg."
            }
            Scenario::MountainBelt => {
                "Rock rises along a central belt and drains north and south. Tilted hard \
                 and soft beds are exhumed into strike ridges and valleys."
            }
            Scenario::UpliftingBlock => {
                "Uniform rock, uniform uplift, sea on all sides. Relief grows until \
                 erosion balances uplift everywhere."
            }
        }
    }

    /// Build the scenario on an `nx` by `ny` grid.
    pub fn build(self, nx: usize, ny: usize, seed: u64) -> Model {
        match self {
            Scenario::Escarpment => escarpment(nx, ny, seed),
            Scenario::MountainBelt => mountain_belt(nx, ny, seed),
            Scenario::UpliftingBlock => uplifting_block(nx, ny, seed),
        }
    }
}

fn smoothstep(t: f64) -> f64 {
    let t = t.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Layer colours, linear RGB.
mod color {
    pub const BASALT: [f32; 3] = [0.20, 0.19, 0.20];
    pub const CAVE_SANDSTONE: [f32; 3] = [0.80, 0.66, 0.42];
    pub const RED_BEDS: [f32; 3] = [0.52, 0.24, 0.17];
    pub const MUDSTONE: [f32; 3] = [0.42, 0.44, 0.36];
    pub const HARD: [f32; 3] = [0.36, 0.34, 0.36];
    pub const SOFT: [f32; 3] = [0.46, 0.36, 0.26];
    pub const CORE: [f32; 3] = [0.50, 0.42, 0.44];
}

fn escarpment(nx: usize, ny: usize, seed: u64) -> Model {
    let grid = Grid::new(nx, ny, 400.0);
    let (width, _) = grid.extent();
    let n = grid.len();

    // Plateau surface: highest at the rift shoulder, sloping gently inland
    // (west), so the interior drains away from the new coast.
    let shoulder = 2400.0;
    let inland_drop = 300.0;
    let scarp_width = 25_000.0;

    let mut z = vec![0.0; n];
    let mut base = vec![false; n];
    for y in 0..ny {
        for x in 0..nx {
            let i = grid.idx(x, y);
            let from_coast = width - (x as f64 + 1.0) * grid.dx;
            let plateau = shoulder - inland_drop * from_coast / width;
            // The rift shoulder is irregular along the coast, with broad
            // embayments and spurs that gather the first rivers.
            let along = noise::fbm(0.37, y as f64 / 70.0, 3, seed ^ 0x77);
            let ramp = smoothstep(from_coast / (scarp_width * (1.0 + 0.6 * along)));
            let swell = 180.0
                * noise::fbm(x as f64 / 60.0, y as f64 / 60.0, 4, seed ^ 0x3C3C)
                * 4.0
                * ramp
                * (1.0 - ramp);
            // Roughness everywhere, including the new coastal slope: a
            // perfectly smooth ramp would grow perfectly parallel rivers.
            let rough = 15.0 * noise::fbm(x as f64 / 48.0, y as f64 / 48.0, 5, seed)
                + 2.0 * noise::white(x, y, seed ^ 0xA5A5);
            z[i] = (plateau * ramp + swell + rough).max(1.0);
            if x == nx - 1 {
                // The coast.
                z[i] = 0.0;
                base[i] = true;
            } else if x == 0 {
                // The continental interior: a distant, slowly changing base
                // level, held fixed a little below the plateau so the
                // interior drains freely toward it.
                z[i] = shoulder - inland_drop - 80.0;
                base[i] = true;
            }
        }
    }

    // Flat-lying Karoo-style succession, top down. Erodibilities are relative
    // resistances chosen to be plausible, not measured values.
    let strat = Stratigraphy::stack(&[
        ("Flood basalt", 1300.0, 0.15e-3, color::BASALT),
        ("Massive sandstone", 1150.0, 0.1e-3, color::CAVE_SANDSTONE),
        ("Red mudstone", 800.0, 0.6e-3, color::RED_BEDS),
        ("Mudstone and sandstone", 0.0, 0.35e-3, color::MUDSTONE),
    ]);

    let params = Params {
        dt: 50_000.0,
        diffusivity: 0.01,
        uplift_rate: 0.0,
        isostasy: 0.8,
        // Measured erosion rates on old continental interiors are a few
        // metres per million years.
        inland_lowering: 3.0e-6,
        deposition: 1.0,
        multiple_flow: true,
        flow_exponent: 1.0,
        ..Params::default()
    };
    let mut model = Model::new(grid, z, base, vec![1.0; n], strat, params);
    // An old land surface has integrated drainage: start without lakes.
    model.fill_depressions();
    model
}

fn mountain_belt(nx: usize, ny: usize, seed: u64) -> Model {
    let grid = Grid::new(nx, ny, 250.0);
    let (_, height) = grid.extent();
    let n = grid.len();

    let mut z = vec![0.0; n];
    let mut base = vec![false; n];
    let mut uplift = vec![0.0; n];
    for y in 0..ny {
        for x in 0..nx {
            let i = grid.idx(x, y);
            if y == 0 || y == ny - 1 {
                base[i] = true;
                continue;
            }
            z[i] = 1.0 + 5.0 * noise::white(x, y, seed);
            // Uplift peaks along the belt axis and varies gently along strike.
            // The belt is narrow enough to leave lowland forelands on both
            // sides that do not rise at all: rivers leaving the range lose
            // their power there and drop their load.
            let across = (y as f64 * grid.dx - 0.5 * height) / (0.12 * height);
            let along = 1.0 + 0.25 * noise::fbm(x as f64 / 96.0, 0.5, 3, seed ^ 0x51);
            let bell = (-0.5 * across * across).exp();
            uplift[i] = if bell > 0.02 { bell * along } else { 0.0 };
        }
    }

    // Alternating beds dipping north over a crystalline core.
    let materials = vec![
        Material::new("Quartzite", 2.0e-3, color::HARD),
        Material::new("Shale", 8.0e-3, color::SOFT),
        Material::new("Crystalline core", 3.0e-3, color::CORE),
    ];
    // Thick enough, and tilted enough, that beds are still being exhumed on
    // the flanks after the core is exposed along the axis.
    let beds = 14;
    let mut layers: Vec<Layer> = (0..beds)
        .map(|k| Layer { material: (k % 2) as u8, base: -800.0 * (k as f64 + 1.0) })
        .collect();
    layers.push(Layer { material: 2, base: -800.0 * (beds as f64 + 2.0) });
    let strat = Stratigraphy::new(materials, layers).with_dip(0.0, 0.15);

    let params = Params {
        dt: 5_000.0,
        diffusivity: 0.02,
        uplift_rate: 1.0e-3,
        deposition: 1.0,
        multiple_flow: true,
        flow_exponent: 1.0,
        ..Params::default()
    };
    Model::new(grid, z, base, uplift, strat, params)
}

fn uplifting_block(nx: usize, ny: usize, seed: u64) -> Model {
    let grid = Grid::new(nx, ny, 200.0);
    let n = grid.len();

    let mut z = vec![0.0; n];
    let mut base = vec![false; n];
    for y in 0..ny {
        for x in 0..nx {
            let i = grid.idx(x, y);
            if x == 0 || y == 0 || x == nx - 1 || y == ny - 1 {
                base[i] = true;
            } else {
                z[i] = 1.0 + 5.0 * noise::white(x, y, seed);
            }
        }
    }

    let params = Params {
        dt: 10_000.0,
        diffusivity: 0.01,
        uplift_rate: 3.0e-4,
        ..Params::default()
    };
    Model::new(grid, z, base, vec![1.0; n], Stratigraphy::uniform(4.0e-3), params)
}
