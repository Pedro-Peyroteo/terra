//! Ready-made starting conditions.

use crate::lava::{Fissure, Volcanism};
use crate::model::{Model, Params};
use crate::rift::{Fault, Monocline, Rift};
use crate::noise;
use crate::strat::{Layer, Material, Stratigraphy};
use crate::Grid;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scenario {
    /// A high plateau of flat-lying rock beside a new, low coastline.
    Escarpment,
    /// Fissure eruptions bury a sedimentary plain under a pile of lava.
    LavaPlateau,
    /// A plain buried by flood basalt rifts, opens to the sea, and is left to
    /// erode: the escarpment's start, made rather than drawn.
    BasaltToEscarpment,
    /// A band of sustained uplift cutting through tilted hard and soft beds.
    MountainBelt,
    /// The mountain belt rising through an ice age.
    GlaciatedRange,
    /// A uniformly uplifting block of uniform rock: the textbook test case.
    UpliftingBlock,
    /// A range raised fast and then left to wear down for 260 million years,
    /// held up only by rebound: the southern Appalachians.
    OldRange,
    /// The flood basalt to escarpment story laid out like the KwaZulu-Natal
    /// margin, for comparing with the Drakensberg: a long strip from the
    /// interior to the rift, the divide the escarpment grows from standing
    /// 200 km inland of it. Needs a map at least 830 cells (332 km) long;
    /// not among [`Scenario::ALL`], whose maps can be small and square.
    DrakensbergMargin,
}

impl Scenario {
    pub const ALL: [Scenario; 7] = [
        Scenario::Escarpment,
        Scenario::LavaPlateau,
        Scenario::BasaltToEscarpment,
        Scenario::MountainBelt,
        Scenario::GlaciatedRange,
        Scenario::UpliftingBlock,
        Scenario::OldRange,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Scenario::Escarpment => "Rifted-margin escarpment",
            Scenario::LavaPlateau => "Lava plateau",
            Scenario::BasaltToEscarpment => "Flood basalt to escarpment",
            Scenario::MountainBelt => "Mountain belt",
            Scenario::GlaciatedRange => "Glaciated range",
            Scenario::UpliftingBlock => "Uplifting block",
            Scenario::DrakensbergMargin => "Drakensberg margin",
            Scenario::OldRange => "Old range",
        }
    }

    pub fn description(self) -> &'static str {
        match self {
            Scenario::Escarpment => {
                "A lava-capped plateau is left standing beside a new coastline (east). \
                 Rivers draining to the coast eat back into the plateau; the hard cap over \
                 soft sediments holds up a retreating wall. Inspired by the Drakensberg. \
                 The sea rises about 150 m and falls again mid-run, as in the Late \
                 Cretaceous, and ice-age cycles lower it at the end."
            }
            Scenario::LavaPlateau => {
                "A sedimentary plain is buried by flood basalt: for three million years \
                 lava pours from fissures, flow upon flow, into a pile over a kilometre \
                 thick. Then the eruptions stop and rivers begin to cut it up. The story \
                 before the escarpment."
            }
            Scenario::BasaltToEscarpment => {
                "A Karoo-like plain is buried by flood basalt, then rifts along its \
                 eastern side: faults drop blocks, the stretched margin sinks, and the \
                 sea breaks in. For the rest of 183 million years rivers cut back into \
                 the basalt plateau. Model time 0 stands for 183 million years ago."
            }
            Scenario::MountainBelt => {
                "Rock rises along a central belt and drains north and south. Tilted hard \
                 and soft beds are exhumed into strike ridges and valleys."
            }
            Scenario::GlaciatedRange => {
                "The mountain belt again, rising faster, through an ice age at high \
                 latitude. Every 100,000 years the snowline drops from 1500 m to 700 m \
                 and the sea 120 m, then both recover. Glaciers grow on the peaks and \
                 grind them down toward the snowline."
            }
            Scenario::UpliftingBlock => {
                "Uniform rock, uniform uplift, sea on all sides. Relief grows until \
                 erosion balances uplift everywhere."
            }
            Scenario::OldRange => {
                "A belt of crystalline rock is thrust up for 70 million years, and \
                 then the uplift stops and the range is left to wear down for 260 \
                 million more, held up only as the plate rebounds under it: the \
                 southern Appalachians, from the Alleghanian orogeny to the Great \
                 Smoky Mountains of today. Model time 0 stands for 330 million years \
                 ago."
            }
            Scenario::DrakensbergMargin => {
                "Flood basalt to escarpment, laid out like the KwaZulu-Natal margin: \
                 as the margin rifts, the land bends down toward it over 200 km, so \
                 the divide the escarpment grows from stands far inland, as it does \
                 there. A long strip, like a swath across the Drakensberg. Model time \
                 0 stands for 183 million years ago."
            }
        }
    }

    /// Build the scenario on an `nx` by `ny` grid.
    pub fn build(self, nx: usize, ny: usize, seed: u64) -> Model {
        match self {
            Scenario::Escarpment => escarpment(nx, ny, seed),
            Scenario::LavaPlateau => lava_plateau(nx, ny, seed),
            Scenario::BasaltToEscarpment => basalt_to_escarpment(nx, ny, seed),
            Scenario::MountainBelt => mountain_belt(nx, ny, seed),
            Scenario::GlaciatedRange => glaciated_range(nx, ny, seed),
            Scenario::UpliftingBlock => uplifting_block(nx, ny, seed),
            Scenario::DrakensbergMargin => drakensberg_margin(nx, ny, seed, MONOCLINE_DROP),
            Scenario::OldRange => old_range(nx, ny, seed),
        }
    }
}

/// Drainage area, m², above which a channel forms. Field studies find
/// channel heads at about 1e3 to 1e5 m² on steep ground and more on gentle
/// ground (Montgomery & Dietrich 1988, 1992); this is at the large end
/// because the scenarios' cells are 6e4 to 1.6e5 m², and a smaller area
/// could not be told apart from a single cell.
const CHANNEL_AREA: f64 = 5.0e5;
/// Threshold hillslope gradient, about 33 degrees: rapidly rising ranges
/// hold their mean hillslopes near 30 to 35 degrees (Burbank et al. 1996;
/// Montgomery & Brandon 2002).
const CRITICAL_SLOPE: f64 = 0.65;
/// Rock texture: a spread of 0.5 in ln(erodibility), about a factor of 1.6
/// either way, varying over about 3 km. Plausible guesses, for the
/// validation pass to calibrate.
const TEXTURE_STRENGTH: f64 = 0.5;
const TEXTURE_SCALE: f64 = 3000.0;

/// Marine diffusivity, m²/yr, mid-range of the values used for shelf and
/// slope building (of order 10² to 10³; Kaufman et al. 1991; Yuan et al.
/// 2019).
const MARINE_DIFFUSIVITY: f64 = 300.0;
/// Depth over which that spreading dies away by a factor of e, m: of the
/// order of storm wave base on open shelves (tens of metres to about 100 m).
/// A plausible choice, for the validation pass to calibrate.
const WAVE_DEPTH: f64 = 100.0;

/// The red mudstone beneath the escarpment's cap, and hillslope creep on the
/// Karoo scenarios' 400 m cells, fitted to the Drakensberg (validation pass
/// V5). Against the real escarpment and published rates, the earlier
/// guesses (red mudstone 0.3e-3, creep 0.01 m²/yr) made a wall that
/// retreated 400 to 560 m/Myr where the Drakensberg retreats 50 to 95
/// (Fleming et al. 1999), and a lowland three to five times steeper than
/// the real one. The retreat follows the rocks beneath the cap, which the
/// escarpment undercuts, not the cap. (V5 also fitted the rocks below the
/// red mudstone as one unit, at 0.0525e-3; refinement pass R3 replaced it
/// with the units themselves, `KWAZULU_NATAL`, the mudstones and shales
/// among them at this value.)
/// The creep is an effective value for hillslopes a cell can hold whole,
/// fifty times the soil creep measured on single slopes (10^-3 to
/// 10^-2 m²/yr): at 0.01 the ridges between valleys could only come down
/// by landsliding, and stood near the threshold angle.
const RED_MUDSTONE: f64 = 0.09e-3;
const KAROO_CREEP: f64 = 0.5;
/// Strong rocks (the flood basalt, the massive sandstone, dolerite, and the
/// strong units beneath: see `strong_caps`) creep at this share of that:
/// their slopes stand steep, and with them
/// creeping as fast as the mudstones the plateau and the escarpment's face
/// were smoothed far beyond the real ones (V5).
const CAP_CREEP: f64 = 0.02;
/// How fast the continental interior beyond the inland edge wears down, as
/// apatite fission tracks in the Ladybrand borehole, west of the Lesotho
/// Highlands, record it: 1.7 ± 0.5 km since about 78 Ma, at 82 ± 43 m/Myr
/// from about 78 to 64 Ma and about 10 m/Myr through much of the Tertiary
/// (Brown et al. 2002). The burst matches van der Beek et al.'s (2002) fall
/// of the interior's base level 40 to 50 Myr after breakup, perhaps the
/// Orange River cutting back. Before 78 Ma the borehole does not say; the
/// Tertiary rate there too is a guess. (V5 used a steady 20 m/Myr, the
/// mean since 78 Ma; at the 3 m/Myr first guessed for an old interior, the
/// plateau's rivers had almost nothing to cut down to.)
const KAROO_INTERIOR: f64 = 10.0e-6;
/// The burst, m on top of the steady rate (82 less 10 m/Myr over 14 Myr),
/// and when it came, Ma.
const INTERIOR_BURST: f64 = 72.0 * 14.0;
const INTERIOR_BURST_FROM: f64 = 78.0;
const INTERIOR_BURST_TO: f64 = 64.0;

/// Give a Karoo scenario whose clock starts `start` Ma the interior's
/// lowering, steady and in its Late Cretaceous burst.
fn karoo_interior(params: &mut Params, start: f64) {
    params.inland_lowering = KAROO_INTERIOR;
    params.inland_burst = INTERIOR_BURST;
    params.inland_burst_start = (start - INTERIOR_BURST_FROM) * 1.0e6;
    params.inland_burst_end = (start - INTERIOR_BURST_TO) * 1.0e6;
}

/// Make the strong rocks of a Karoo succession creep slowly: the cap
/// rocks, and the sandstones, tillite and basement beneath.
fn strong_caps(strat: &mut Stratigraphy) {
    for material in &mut strat.materials {
        let strong = matches!(material.name.as_str(), "Flood basalt" | "Massive sandstone" | "Dolerite")
            || KWAZULU_NATAL.iter().any(|unit| unit.name == material.name && unit.strong);
        if strong {
            material.creep = CAP_CREEP;
        }
    }
}

/// One unit of the rock column beneath the Elliot red beds.
struct Unit {
    name: &'static str,
    /// Thickness, m (the last unit goes down without end).
    thickness: f64,
    erodibility: f64,
    color: [f32; 3],
    density: f64,
    /// Whether it creeps as the strong rocks do.
    strong: bool,
}

/// The rocks beneath the Drakensberg's red beds as they are in KwaZulu-Natal,
/// top down (Drakensberg refinement pass, R3). Before R3 they were one unit,
/// fitted in V5 to today's slow erosion seaward of the escarpment, which is in
/// the hard rocks at the bottom of the column: in the Cretaceous the coast was
/// cutting through the soft mudstones and shales above them.
///
/// Thicknesses, from what is published, northward-thinning units at the
/// thin end of their range:
/// * Molteno Formation, sandstone: at most 460 to 625 m in the south, thinning
///   north (Catuneanu et al. 2005); 100 m here, an estimate.
/// * Beaufort Group, mudstone with sandstone: thickest far to the south; no
///   figure for KwaZulu-Natal found; 600 m, an estimate.
/// * Ecca Group, shale with sandstone: the Pietermaritzburg Formation 150 to
///   200 m on average and up to about 400 m, the Vryheid about 250 m, and
///   the Volksrust a shale unit without a published figure found: 700 m.
/// * Dwyka Group, tillite: about 800 m at most, in the south, thinning north;
///   150 m, an estimate.
/// * Natal Group, quartzitic sandstone: at least 1.3 to 2.6 km originally,
///   less now; 500 m, an estimate.
/// * Granite-gneiss basement beneath.
///
/// Erodibilities by rock type. The mudstones and shales take the red
/// mudstone's value fitted in V5; the Molteno sandstone the massive
/// sandstone's; the tillite the dolerite's; the quartzitic sandstone and the
/// gneiss, more resistant than any rock above them, are plausible relative
/// values, not measurements.
const KWAZULU_NATAL: [Unit; 6] = [
    Unit { name: "Molteno sandstone", thickness: 100.0, erodibility: 0.05e-3, color: color::MOLTENO, density: density::SANDSTONE, strong: true },
    Unit { name: "Beaufort mudstone", thickness: 600.0, erodibility: RED_MUDSTONE, color: color::MUDSTONE, density: density::MUDSTONE, strong: false },
    Unit { name: "Ecca shale", thickness: 700.0, erodibility: RED_MUDSTONE, color: color::ECCA, density: density::MUDSTONE, strong: false },
    Unit { name: "Dwyka tillite", thickness: 150.0, erodibility: 0.04e-3, color: color::DWYKA, density: density::TILLITE, strong: true },
    Unit { name: "Natal Group sandstone", thickness: 500.0, erodibility: 0.03e-3, color: color::NATAL, density: density::QUARTZITE, strong: true },
    Unit { name: "Granite-gneiss", thickness: f64::INFINITY, erodibility: 0.025e-3, color: color::GNEISS, density: density::CRYSTALLINE, strong: false },
];

/// The KwaZulu-Natal units as layers beneath rock-frame elevation `top`,
/// each with its material: `(material, base)`.
fn kwazulu_natal_below(top: f64) -> Vec<(Material, f64)> {
    let mut base = top;
    KWAZULU_NATAL
        .iter()
        .map(|unit| {
            base -= unit.thickness;
            let material = Material::new(unit.name, unit.erodibility, unit.color).with_density(unit.density);
            // The basement goes down without end: its base is minus infinity.
            (material, base)
        })
        .collect()
}

/// Depth about which a rifting lithosphere necks, m (accuracy pass A6).
const NECKING_DEPTH: f64 = 10_000.0;

/// Bulk densities, kg/m³: typical values for each rock type (as tabulated,
/// for example, by Telford et al. 1990), rounded.
mod density {
    pub const SANDSTONE: f64 = 2350.0;
    pub const MUDSTONE: f64 = 2400.0;
    pub const QUARTZITE: f64 = 2600.0;
    pub const TILLITE: f64 = 2600.0;
    pub const CRYSTALLINE: f64 = 2700.0;
    pub const BASALT: f64 = 2900.0;
    pub const DOLERITE: f64 = 2950.0;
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
    pub const DOLERITE: [f32; 3] = [0.10, 0.20, 0.16];
    pub const MOLTENO: [f32; 3] = [0.52, 0.55, 0.56];
    pub const ECCA: [f32; 3] = [0.30, 0.31, 0.30];
    pub const DWYKA: [f32; 3] = [0.44, 0.45, 0.42];
    pub const NATAL: [f32; 3] = [0.60, 0.38, 0.30];
    pub const GNEISS: [f32; 3] = [0.62, 0.55, 0.55];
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

    // Flat-lying Karoo-style succession, top down. The cap's erodibilities
    // are plausible relative values; the red mudstone is fitted to the
    // Drakensberg (validation pass V5; see `RED_MUDSTONE`), and beneath it
    // lie KwaZulu-Natal's units (`KWAZULU_NATAL`).
    let mut materials = vec![
        Material::new("Flood basalt", 0.075e-3, color::BASALT).with_density(density::BASALT),
        Material::new("Massive sandstone", 0.05e-3, color::CAVE_SANDSTONE).with_density(density::SANDSTONE),
        Material::new("Red mudstone", RED_MUDSTONE, color::RED_BEDS).with_density(density::MUDSTONE),
    ];
    let mut layers = vec![
        Layer { material: 0, base: 1300.0 },
        Layer { material: 1, base: 1150.0 },
        Layer { material: 2, base: 800.0 },
    ];
    for (material, base) in kwazulu_natal_below(800.0) {
        layers.push(Layer { material: materials.len() as u8, base });
        materials.push(material);
    }
    let mut strat = Stratigraphy::new(materials, layers);
    strong_caps(&mut strat);

    let params = Params {
        dt: 50_000.0,
        diffusivity: KAROO_CREEP,
        uplift_rate: 0.0,
        isostasy: 0.8,
        // A plate of moderate strength, as at a rifted continental margin.
        elastic_thickness: 25_000.0,
        inland_lowering: KAROO_INTERIOR,
        deposition: 1.0,
        multiple_flow: true,
        flow_exponent: 1.0,
        // Moist air comes in off the new ocean to the east.
        orographic: true,
        wind_from: 90.0,
        precipitation: 0.5,
        // Calibrated so the wall gets up to about two metres a year and
        // the interior about half a metre, as the Drakensberg does.
        storm_fraction: 0.008,
        // Model time 0 stands for about 150 million years ago. A stylised
        // sea-level history, not a reconstruction: a 150 m highstand
        // peaking 90 million years ago, shaped like the Late Cretaceous high
        // of long-term curves (whose height estimates run from about 100 to
        // 250 m), then ice-age cycles over the last 2.6 million years.
        highstand: 150.0,
        highstand_time: 60.0e6,
        highstand_width: 25.0e6,
        cycle_period: 100_000.0,
        cycles_from: 147.4e6,
        cycle_sea_fall: 120.0,
        // Hillslopes and rock texture (accuracy pass, A1).
        channel_area: CHANNEL_AREA,
        critical_slope: CRITICAL_SLOPE,
        texture_strength: TEXTURE_STRENGTH,
        texture_scale: TEXTURE_SCALE,
        texture_seed: seed,
        // Sediment offshore (accuracy pass A2).
        marine_diffusivity: MARINE_DIFFUSIVITY,
        wave_depth: WAVE_DEPTH,
        ..Params::default()
    };
    let mut params = params;
    karoo_interior(&mut params, 150.0);
    let mut model = Model::new(grid, z, base, vec![1.0; n], strat, params);
    // An old land surface has integrated drainage: start without lakes.
    model.fill_depressions();
    model
}

fn lava_plateau(nx: usize, ny: usize, seed: u64) -> Model {
    let grid = Grid::new(nx, ny, 400.0);
    let (width, height) = grid.extent();
    let n = grid.len();

    // A rolling plain that drains south, toward the rest of the continent.
    let mut z = vec![0.0; n];
    let mut base = vec![false; n];
    for y in 0..ny {
        for x in 0..nx {
            let i = grid.idx(x, y);
            let south = (y as f64 + 1.0) * grid.dx / height;
            z[i] = 900.0 - 250.0 * south
                + 40.0 * noise::fbm(x as f64 / 40.0, y as f64 / 40.0, 5, seed)
                + 2.0 * noise::white(x, y, seed ^ 0xA5A5);
            if y == ny - 1 {
                z[i] = 600.0;
                base[i] = true;
            }
        }
    }

    // The plain's own rocks, top down, with a sill of dolerite intruded into
    // the mudstones. Erodibilities are plausible relative values.
    let mut materials = vec![
        Material::new("Massive sandstone", 0.05e-3, color::CAVE_SANDSTONE).with_density(density::SANDSTONE),
        Material::new("Red mudstone", RED_MUDSTONE, color::RED_BEDS).with_density(density::MUDSTONE),
        Material::new("Dolerite", 0.04e-3, color::DOLERITE).with_density(density::DOLERITE),
    ];
    let mut layers = vec![
        Layer { material: 0, base: 600.0 },
        Layer { material: 1, base: 450.0 },
        Layer { material: 2, base: 400.0 },
        Layer { material: 1, base: 250.0 },
    ];
    for (material, base) in kwazulu_natal_below(250.0) {
        layers.push(Layer { material: materials.len() as u8, base });
        materials.push(material);
    }
    let mut strat = Stratigraphy::new(materials, layers);
    let lava = strat.add_material(
        Material::new("Flood basalt", 0.075e-3, color::BASALT).with_density(density::BASALT),
    );
    strong_caps(&mut strat);

    let params = Params {
        dt: 25_000.0,
        diffusivity: KAROO_CREEP,
        isostasy: 0.8,
        // A plate of moderate strength, as at a rifted continental margin.
        elastic_thickness: 25_000.0,
        inland_lowering: 3.0e-6,
        deposition: 1.0,
        multiple_flow: true,
        flow_exponent: 1.0,
        // Hillslopes and rock texture (accuracy pass, A1).
        channel_area: CHANNEL_AREA,
        critical_slope: CRITICAL_SLOPE,
        texture_strength: TEXTURE_STRENGTH,
        texture_scale: TEXTURE_SCALE,
        texture_seed: seed,
        // Sediment offshore (accuracy pass A2).
        marine_diffusivity: MARINE_DIFFUSIVITY,
        wave_depth: WAVE_DEPTH,
        ..Params::default()
    };
    let mut model = Model::new(grid, z, base, vec![0.0; n], strat, params);
    model.fill_depressions();

    // Fissures trending a little west of north, each fed by a dolerite dyke.
    let fissure = |x0: f64, y0: f64, x1: f64, y1: f64| Fissure {
        from: (x0 * width, y0 * height),
        to: (x1 * width, y1 * height),
    };
    let fissures = vec![
        fissure(0.22, 0.12, 0.14, 0.52),
        fissure(0.48, 0.08, 0.40, 0.46),
        fissure(0.72, 0.20, 0.63, 0.62),
        fissure(0.36, 0.50, 0.30, 0.80),
        fissure(0.86, 0.10, 0.82, 0.40),
    ];
    // Enough lava to bury the map 1200 m deep on average. Flood-basalt flows
    // are sheets tens of metres thick that travel a hundred kilometres or
    // more: here 15 m thick and 2 km wide, erupted at 4000 m³/s (the order
    // estimated for Columbia River flows; Thordarson & Self 1998), which
    // cools to a stop after about 140 km. Each unit carries enough lava to
    // cover the length of the map about three cells wide; whatever is
    // still flowing at the map's edge carries on beyond it.
    let cell_area = grid.dx * grid.dx;
    let (start, end) = (0.5e6, 3.5e6);
    let volume = 1200.0 * n as f64 * cell_area;
    model.volcanism = Some(Volcanism::new(
        n,
        fissures,
        lava,
        Some(2),
        (start, end),
        volume / (end - start),
        15.0,
        3.0 * ny as f64 * 15.0 * cell_area,
        (4000.0, 2000.0),
        seed,
    ));
    model
}

/// The Karoo-like succession of the lava plateau, with a dolerite sill.
fn karoo_rocks() -> (Stratigraphy, u8, u8) {
    let mut materials = vec![
        Material::new("Massive sandstone", 0.05e-3, color::CAVE_SANDSTONE).with_density(density::SANDSTONE),
        Material::new("Red mudstone", RED_MUDSTONE, color::RED_BEDS).with_density(density::MUDSTONE),
        Material::new("Dolerite", 0.04e-3, color::DOLERITE).with_density(density::DOLERITE),
    ];
    let mut layers = vec![
        Layer { material: 0, base: 600.0 },
        Layer { material: 1, base: 450.0 },
        Layer { material: 2, base: 400.0 },
        Layer { material: 1, base: 250.0 },
    ];
    for (material, base) in kwazulu_natal_below(250.0) {
        layers.push(Layer { material: materials.len() as u8, base });
        materials.push(material);
    }
    let mut strat = Stratigraphy::new(materials, layers);
    let lava = strat.add_material(
        Material::new("Flood basalt", 0.075e-3, color::BASALT).with_density(density::BASALT),
    );
    strong_caps(&mut strat);
    (strat, lava, 2)
}

fn basalt_to_escarpment(nx: usize, ny: usize, seed: u64) -> Model {
    let grid = Grid::new(nx, ny, 400.0);
    let (width, height) = grid.extent();
    let mut model = karoo_plain(grid, seed);

    // Flood basalt over 2 million years, about 1.2 km deep on average, from
    // fissures trending a little west of north; as in the lava plateau.
    let fissure = |x0: f64, y0: f64, x1: f64, y1: f64| Fissure {
        from: (x0 * width, y0 * height),
        to: (x1 * width, y1 * height),
    };
    let fissures = vec![
        fissure(0.20, 0.10, 0.14, 0.50),
        fissure(0.42, 0.06, 0.36, 0.46),
        fissure(0.64, 0.18, 0.57, 0.60),
        fissure(0.32, 0.52, 0.27, 0.86),
        fissure(0.84, 0.12, 0.80, 0.44),
    ];
    model.volcanism = Some(flood_basalt(&model.grid, fissures, seed));

    // Rifting from 3 to 25 million years. Stretching grows from nothing at a
    // hinge just east of the middle to a factor of 4 at the east edge, where
    // the continent finally breaks; three normal faults step the margin down
    // toward the east.
    let beta: Vec<f64> = (0..grid.len())
        .map(|i| {
            let x = (i % nx) as f64 / (nx - 1) as f64;
            1.0 + 3.0 * smoothstep((x - 0.55) / 0.45)
        })
        .collect();
    let faults = vec![rift_fault(0.62 * width, height), rift_fault(0.72 * width, height), rift_fault(0.82 * width, height)];
    // The lithosphere necks about a level 10 km down, the shallow end of
    // the 10 to 25 km found at rifted margins (Kooi et al. 1992): the push
    // back from the necking lifts the land beside the rift about a
    // kilometre (accuracy pass A6). Deeper necking lifts it more than the
    // 1 to 2 km seen at most margins.
    model.rift = Some(Rift::new(&model.grid, RIFT_START, RIFT_END, beta, faults).with_necking(NECKING_DEPTH));
    model
}

/// The margin scenario's rifting, years of model time (3 to 25 Myr, 180 to
/// 158 Ma). When this margin broke up is debated: recent work puts the
/// birth of the ocean off KwaZulu-Natal at about 165 to 160 Ma, after a
/// plume phase about 180 Ma (Roche et al.), where older readings of the
/// Natal Valley's magnetic anomalies put spreading there at about 133 to
/// 125 Ma (Goodlad et al. 1982; Tikku et al. 2000).
const RIFT_START: f64 = 3.0e6;
const RIFT_END: f64 = 25.0e6;

/// One of the margin's normal faults, running the length of the map at
/// `x` metres from the west edge, its hanging wall to the east.
fn rift_fault(x: f64, height: f64) -> Fault {
    Fault {
        from: (x, 0.0),
        to: (x, height),
        hanging_wall: (1.0, 0.0),
        throw: 1200.0,
        footwall_ratio: 0.25,
        decay: 6000.0,
    }
}

/// About 1.2 km of flood basalt, on average over the map, from `fissures`
/// over 2 million years from 0.2 Myr, with the Karoo rocks' dolerite left in
/// the feeders.
fn flood_basalt(grid: &Grid, fissures: Vec<Fissure>, seed: u64) -> Volcanism {
    let (n, ny) = (grid.len(), grid.ny);
    let cell_area = grid.dx * grid.dx;
    let (start, end) = (0.2e6, 2.2e6);
    let volume = 1200.0 * n as f64 * cell_area;
    let (_, lava, dolerite) = karoo_rocks();
    Volcanism::new(
        n,
        fissures,
        lava,
        Some(dolerite),
        (start, end),
        volume / (end - start),
        15.0,
        3.0 * ny as f64 * 15.0 * cell_area,
        (4000.0, 2000.0),
        seed,
    )
}

/// The Karoo plain the margin scenarios start from: about 800 m up,
/// draining gently to both edges (west to the continental interior, east
/// to land that is still part of the same continent, the other side of
/// Gondwana), with the margin's settings.
fn karoo_plain(grid: Grid, seed: u64) -> Model {
    let (nx, ny) = (grid.nx, grid.ny);
    let n = grid.len();

    let mut z = vec![0.0; n];
    let mut base = vec![false; n];
    for y in 0..ny {
        for x in 0..nx {
            let i = grid.idx(x, y);
            z[i] = 800.0
                + 40.0 * noise::fbm(x as f64 / 40.0, y as f64 / 40.0, 5, seed)
                + 2.0 * noise::white(x, y, seed ^ 0xA5A5);
            if x == 0 || x == nx - 1 {
                z[i] = 760.0;
                base[i] = true;
            }
        }
    }
    let (strat, _, _) = karoo_rocks();

    let params = Params {
        dt: 50_000.0,
        diffusivity: KAROO_CREEP,
        // Crust over mantle: 2700 / 3300.
        isostasy: 2700.0 / 3300.0,
        elastic_thickness: 25_000.0,
        inland_lowering: KAROO_INTERIOR,
        deposition: 1.0,
        multiple_flow: true,
        flow_exponent: 1.0,
        // Moist air from the east, once there is an ocean there.
        orographic: true,
        wind_from: 90.0,
        precipitation: 0.5,
        storm_fraction: 0.008,
        // The escarpment's stylised sea-level history, on this clock: the
        // Late Cretaceous high 90 million years ago, ice ages at the end.
        highstand: 150.0,
        highstand_time: 93.0e6,
        highstand_width: 25.0e6,
        cycle_period: 100_000.0,
        cycles_from: 180.4e6,
        cycle_sea_fall: 120.0,
        // Hillslopes and rock texture (accuracy pass A1).
        channel_area: CHANNEL_AREA,
        critical_slope: CRITICAL_SLOPE,
        texture_strength: TEXTURE_STRENGTH,
        texture_scale: TEXTURE_SCALE,
        texture_seed: seed,
        // Sediment offshore (accuracy pass A2).
        marine_diffusivity: MARINE_DIFFUSIVITY,
        wave_depth: WAVE_DEPTH,
        // Southern Africa rose about a kilometre in the Late Cretaceous as it
        // moved over the African superswell (Braun et al. 2014): here from
        // 100 to 70 million years ago, 83 to 113 Myr on this clock.
        dynamic_uplift: 1000.0,
        dynamic_start: 83.0e6,
        dynamic_end: 113.0e6,
        ..Params::default()
    };
    let mut params = params;
    karoo_interior(&mut params, 183.0);
    let mut model = Model::new(grid, z, base, vec![0.0; n], strat, params);
    model.fill_depressions();
    model
}

/// How far the land is bent down toward the rift in the Drakensberg margin
/// scenario, m. Not measured: in Pondoland and Zululand the monocline takes
/// Beaufort and even Stormberg beds below sea level, and in Natal its dips
/// are gentler. A guess of the right order. At half of it or this, the
/// escarpment still forms beside the coast; at twice, the divide stays
/// inland but no wall forms there (Drakensberg refinement pass, R1).
pub const MONOCLINE_DROP: f64 = 1000.0;
/// The Drakensberg margin's layout, m from the map's east edge: the rift's
/// hinge, where stretching starts, and its three faults, as on the margin
/// scenario's 205 km map; then the divide, the hinge of the monocline,
/// 200 km inland of the rift, where Brown et al. (2002) put the drainage
/// divide the escarpment grew from (just east of where it stands now, about
/// 195 km from the coast on the south swath). The plateau behind it runs to
/// the west edge, about 100 km on the swaths.
const RIFT_HINGE: f64 = 92_000.0;
const RIFT_FAULTS: [f64; 3] = [78_000.0, 57_000.0, 37_000.0];
const DIVIDE: f64 = RIFT_HINGE + 200_000.0;
/// Elastic thickness of the plate beneath this margin, m: van der Beek et
/// al. (2002), modelling its landscape against the fission-track data,
/// needed "a relatively low flexural rigidity", about 10 km. (The other
/// Karoo scenarios use 25 km, a moderate plate for a rifted margin.)
const DRAKENSBERG_PLATE: f64 = 10_000.0;

/// The flood basalt to escarpment story laid out like the KwaZulu-Natal
/// margin, with the land bent down by `drop` metres toward the rift.
pub fn drakensberg_margin(nx: usize, ny: usize, seed: u64, drop: f64) -> Model {
    let grid = Grid::new(nx, ny, 400.0);
    let (width, height) = grid.extent();
    assert!(
        width >= DIVIDE + 40_000.0,
        "the Drakensberg margin needs a map at least {} cells long, for some plateau behind its divide",
        ((DIVIDE + 40_000.0) / grid.dx).ceil()
    );
    let mut model = karoo_plain(grid, seed);
    model.params.elastic_thickness = DRAKENSBERG_PLATE;

    // Flood basalt from fissures trending a little west of north, about
    // 40 km apart along the strip, as far apart as on the margin's map.
    let count = (width / 40_000.0).round().max(1.0) as usize;
    let fissures = (0..count)
        .map(|k| {
            let x = (k as f64 + 0.5) * width / count as f64;
            let (lower, upper) = if k % 2 == 0 { (0.08, 0.62) } else { (0.38, 0.92) };
            Fissure { from: (x + 0.03 * height, lower * height), to: (x - 0.03 * height, upper * height) }
        })
        .collect();
    model.volcanism = Some(flood_basalt(&model.grid, fissures, seed));

    // The margin's rift, measured from the east edge, and the land bending
    // down toward it from the divide as it rifts.
    let hinge = width - RIFT_HINGE;
    let beta: Vec<f64> = (0..model.grid.len())
        .map(|i| {
            let x = (i % nx) as f64 * model.grid.dx;
            1.0 + 3.0 * smoothstep((x - hinge) / RIFT_HINGE)
        })
        .collect();
    let faults = RIFT_FAULTS.iter().map(|&from_east| rift_fault(width - from_east, height)).collect();
    let divide = width - DIVIDE;
    let monocline = Monocline {
        from: (divide, 0.0),
        to: (divide, height),
        seaward: (1.0, 0.0),
        drop,
        width: hinge - divide,
    };
    let grid = model.grid;
    model.rift = Some(
        Rift::new(&grid, RIFT_START, RIFT_END, beta, faults)
            .with_monocline(&grid, monocline)
            .with_necking(NECKING_DEPTH),
    );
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
        Material::new("Quartzite", 2.0e-3, color::HARD).with_density(density::QUARTZITE),
        Material::new("Shale", 8.0e-3, color::SOFT).with_density(density::MUDSTONE),
        Material::new("Crystalline core", 3.0e-3, color::CORE).with_density(density::CRYSTALLINE),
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
        // Rain-bearing wind from the north: a wet northern flank and a
        // rain shadow to the south.
        orographic: true,
        wind_from: 0.0,
        precipitation: 0.8,
        // Hillslopes and rock texture (accuracy pass, A1).
        channel_area: CHANNEL_AREA,
        critical_slope: CRITICAL_SLOPE,
        texture_strength: TEXTURE_STRENGTH,
        texture_scale: TEXTURE_SCALE,
        texture_seed: seed,
        // Sediment offshore (accuracy pass A2).
        marine_diffusivity: MARINE_DIFFUSIVITY,
        wave_depth: WAVE_DEPTH,
        ..Params::default()
    };
    Model::new(grid, z, base, uplift, strat, params)
}

/// The old range's rock, the crystalline rocks of the Blue Ridge, and its
/// erodibility. Nothing published ties this model's erodibility to them.
/// With the orogeny's uplift (0.18 mm/yr), it is one of the scenario's two
/// calibrated settings: together they give the Great Smoky Mountains as they
/// are now, 2.1 km high with 1.6 km of relief, wearing down 27 m/Myr
/// (scenarios pass, C1). What was not fitted is checked: erosion even across
/// the range, and fast while it was built.
const OLD_RANGE_ROCK: f64 = 0.3e-3;

/// The southern Appalachians, from the Alleghanian orogeny to today: a belt
/// of crystalline rock thrust up, then left to wear down, on a strong plate.
/// * Uplift from 330 to 260 Ma (model time 0 to 70 Myr), the Alleghanian
///   orogeny, up to 0.18 mm/yr on the belt's axis: zircon fission-track ages
///   of about 280 to 305 Ma record rapid unroofing as the Blue Ridge's thrust
///   sheets were stacked, and unroofing ran at 100 m/Myr or more (Matmon et
///   al. 2003). How much rock it raised sets how fast the range still wears
///   today (scenarios pass, C1).
/// * A plate 50 km thick: 40 to 70 km beneath the southern Appalachians
///   (Stewart & Watts 1997), 51 km on average (Armstrong & Watts 2001).
/// * Rain 1.5 m/yr, about the Great Smoky Mountains' average (1.4 m/yr in
///   the valleys to 2.1 m/yr on Clingmans Dome; the rise with height is left
///   out).
/// * The map's edges are the sea, where the range's rivers end. (As inland
///   edges they would float up with the plate's rebound, and the whole
///   region with them.)
/// * Creep at the effective value fitted for 400 m cells (V5): the Smokies'
///   slopes are soil-mantled.
fn old_range(nx: usize, ny: usize, seed: u64) -> Model {
    let grid = Grid::new(nx, ny, 400.0);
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
            // A belt along the map's middle, varying gently along strike,
            // with lowland forelands on both sides.
            let across = (y as f64 * grid.dx - 0.5 * height) / (0.12 * height);
            let along = 1.0 + 0.25 * noise::fbm(x as f64 / 96.0, 0.5, 3, seed ^ 0x51);
            let bell = (-0.5 * across * across).exp();
            uplift[i] = if bell > 0.02 { bell * along } else { 0.0 };
        }
    }
    let strat = Stratigraphy::new(
        vec![Material::new("Crystalline rock", OLD_RANGE_ROCK, color::CORE).with_density(density::CRYSTALLINE)],
        vec![Layer { material: 0, base: 0.0 }],
    );

    let params = Params {
        dt: 50_000.0,
        diffusivity: KAROO_CREEP,
        uplift_rate: 0.18e-3,
        uplift_end: 70.0e6,
        isostasy: 2700.0 / 3300.0,
        elastic_thickness: 50_000.0,
        deposition: 1.0,
        multiple_flow: true,
        flow_exponent: 1.0,
        precipitation: 1.5,
        // Hillslopes and rock texture (accuracy pass, A1).
        channel_area: CHANNEL_AREA,
        critical_slope: CRITICAL_SLOPE,
        texture_strength: TEXTURE_STRENGTH,
        texture_scale: TEXTURE_SCALE,
        texture_seed: seed,
        marine_diffusivity: MARINE_DIFFUSIVITY,
        wave_depth: WAVE_DEPTH,
        ..Params::default()
    };
    Model::new(grid, z, base, uplift, strat, params)
}

fn glaciated_range(nx: usize, ny: usize, seed: u64) -> Model {
    let mut model = mountain_belt(nx, ny, seed);
    let p = &mut model.params;
    // Rising twice as fast as the mountain belt. Its peaks still reach only
    // about 2 km, because higher ground wrings more rain from the wind and
    // erodes faster.
    p.uplift_rate = 2.0e-3;
    // Snowlines of a high-latitude range, like Patagonia's or Norway's:
    // about 1500 m between glacials and 800 m lower at glacial maxima. Sea
    // level falls 120 m at each maximum, as at the last one.
    p.glaciers = true;
    p.ela = 1500.0;
    p.cycle_period = 100_000.0;
    p.cycle_ela_fall = 800.0;
    p.cycle_sea_fall = 120.0;
    model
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
