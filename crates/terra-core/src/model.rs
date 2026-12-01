//! The landscape model: state, parameters and the time step.

use crate::climate::{Atmosphere, Orography, Rain, REFERENCE_PRECIPITATION};
use crate::flexure::Flexure;
use crate::flood::FloodLaw;
use crate::flow::{Flow, Routing};
use crate::glacier;
use crate::hillslope::{self, Landslides};
use crate::lava::Volcanism;
use crate::marine::Marine;
use crate::rift::Rift;
use crate::maths;
use crate::sea;
use crate::strat::{Cover, Dyke, Stratigraphy, CRUST_DENSITY};
use crate::{Grid, A0};
use rayon::prelude::*;

/// The starting sea level, m, which the sea-level settings are measured
/// from. Base-level cells at or below it at the start are the open ocean;
/// those above it stand for land beyond the map.
pub const SEA_LEVEL: f64 = 0.0;

/// A bed thinner than this is treated as a veneer when reporting which
/// material is at the surface; what lies beneath shows through, as on a
/// geological map. It does not affect the physics.
pub const VISIBLE_COVER: f64 = 5.0;

/// Least runoff a cell is credited with when working out how much of its
/// sediment load settles, as a fraction of the reference rainfall.
const MIN_RUNOFF: f64 = 1.0e-3;
/// Cells to a piece of work when a loop over cells is shared between cores.
const PAR_CELLS: usize = 4096;

/// Marks a cell that no dyke cuts.
const NO_INTRUSION: u8 = u8::MAX;

/// Most beds and layers a river may cut through at one cell in one step.
const MAX_BED_PASSES: usize = 8;

/// The sediment solver stops when no cell moved more than this between two
/// sweeps (metres), or after `MAX_SEDIMENT_PASSES` sweeps.
const SEDIMENT_TOLERANCE: f64 = 1.0e-3;
const MAX_SEDIMENT_PASSES: usize = 60;
/// A cell lies in a hollow when the flow's filled surface stands this far
/// above it, m.
const HOLLOW: f64 = 0.01;

/// Process parameters. All may be changed between steps.
#[derive(Clone, Debug, PartialEq)]
pub struct Params {
    /// Time step in years.
    pub dt: f64,
    /// Drainage-area exponent of the stream-power law.
    pub m: f64,
    /// Slope exponent of the stream-power law.
    pub n: f64,
    /// Multiplier applied to every layer's erodibility.
    pub k_scale: f64,
    /// Hillslope diffusivity in square metres per year.
    pub diffusivity: f64,
    /// Rock uplift rate in m/yr where the uplift pattern equals 1.
    pub uplift_rate: f64,
    /// When that uplift stops, years of model time (infinite for never):
    /// an orogeny ending (see [`Params::uplift_over`]).
    pub uplift_end: f64,
    /// Effective runoff multiplier on drainage area (1 = reference climate).
    pub runoff: f64,
    /// Isostatic compensation, 0 to 1: the fraction of a broad load that the
    /// mantle makes good, by raising the land where rock is eroded and
    /// sinking it where lava or sediment is added. Crust over mantle gives
    /// about 0.8 (density ratio 2700/3300); 0 turns it off.
    pub isostasy: f64,
    /// Elastic thickness of the lithosphere, m: how strongly the plate
    /// resists bending, and so how widely it spreads its answer to a load
    /// (see [`crate::flexure`]). Infinite means a rigid plate that rises and
    /// sinks as one; 0 means every place answers on its own.
    pub elastic_thickness: f64,
    /// Rate at which inland base-level cells are lowered, m/yr: the assumed
    /// erosion rate of the continental interior beyond the map edge.
    pub inland_lowering: f64,
    /// A burst of lowering of the interior on top of that, m, spread evenly
    /// over the years from `inland_burst_start` to `inland_burst_end`: the
    /// interior's base level falling fast for a while, as when a river
    /// system cuts back into it (see [`Params::inland_rate`]).
    pub inland_burst: f64,
    pub inland_burst_start: f64,
    pub inland_burst_end: f64,
    /// Deposition coefficient `G` of the erosion-deposition river model
    /// (dimensionless). 0 means rivers never deposit (detachment-limited);
    /// around 1 is typical; larger values approach transport-limited rivers.
    pub deposition: f64,
    /// Share each cell's flow between all its lower neighbours instead of
    /// sending it all to the steepest one.
    pub multiple_flow: bool,
    /// With `multiple_flow`, shares go as `slope^flow_exponent`: 1 spreads
    /// flow widely, larger values concentrate it toward the steepest path.
    pub flow_exponent: f64,
    /// Multiplier on the eruption rate of the scenario's volcanic episode;
    /// 0 keeps the volcanoes quiet.
    pub eruption_scale: f64,
    /// Threshold a river must exceed to cut its bed, as an erosion rate in
    /// m/yr (see [`crate::flood`]). 0 means every flow cuts.
    pub erosion_threshold: f64,
    /// Shape `k` of the distribution of daily river flow: below 1 is flashy,
    /// with rare great floods; several is steady. Only matters with a
    /// threshold.
    pub flood_variability: f64,
    /// How much harder a flood cuts than its share of the flow: the exponent
    /// on daily flow in the cutting rate.
    pub discharge_exponent: f64,
    /// Rain that falls regardless of terrain, m/yr. Rock erodibilities are
    /// calibrated for 1 m/yr.
    pub precipitation: f64,
    /// Let mountains shape the rain: wet where the wind climbs, dry in the
    /// lee (see [`crate::climate`]). Off, rain is uniform.
    pub orographic: bool,
    /// Speed of the rain-bearing wind, m/s.
    pub wind_speed: f64,
    /// Compass bearing the rain-bearing wind blows from, degrees.
    pub wind_from: f64,
    /// Fraction of the time that rain-bearing weather prevails. It scales
    /// how strongly terrain redistributes the rain, and is a calibration
    /// setting rather than a measured one.
    pub storm_fraction: f64,

    /// Sea level relative to the starting coastline, m, apart from the
    /// highstand and the cycles below (see [`crate::sea`]).
    pub sea_level: f64,
    /// A long-term highstand: how high it rises at its peak (m), the model
    /// time of the peak (yr), and its spread (yr, one standard deviation).
    pub highstand: f64,
    pub highstand_time: f64,
    pub highstand_width: f64,
    /// Glacial cycles: their period (yr), the model time they begin (yr),
    /// and how far sea level and the snowline fall at each glacial maximum
    /// (m). Both are averaged over each step.
    pub cycle_period: f64,
    pub cycles_from: f64,
    pub cycle_sea_fall: f64,
    pub cycle_ela_fall: f64,
    /// Let glaciers form above the snowline (see [`crate::glacier`]).
    pub glaciers: bool,
    /// Snowline (equilibrium-line altitude) between glacials, m.
    pub ela: f64,
    /// How fast mass balance rises with height above the snowline, metres of
    /// ice per year per metre.
    pub balance_gradient: f64,
    /// Most ice a year's snow can make, m/yr.
    pub max_accumulation: f64,
    /// Speed at which a glacier slides over its bed, as a multiple of the
    /// mean speed at which it deforms (see [`crate::glacier`]). Temperate
    /// glaciers commonly slide faster than they deform, sliding making up
    /// half to nine-tenths of their surface speed (Cuffey & Paterson 2010);
    /// the default of 2 makes it about 60%.
    pub sliding_fraction: f64,
    /// Glacial erosion per metre of sliding (dimensionless).
    pub glacial_erodibility: f64,

    /// Drainage area, m², below which no channel forms: rivers neither cut
    /// nor deposit there, and the land is shaped by hillslope processes.
    /// Measured at the reference rainfall, so drier ground needs a larger
    /// catchment. 0 means a river begins in every cell.
    pub channel_area: f64,
    /// Steepest gradient (rise over run) a hillslope holds before failing in
    /// landslides. Infinite means no landslides.
    pub critical_slope: f64,
    /// Rock texture: the standard deviation of the natural log of a
    /// multiplier on erodibility that varies smoothly from place to place,
    /// over distances of about `texture_scale` metres. 0 means uniform rock.
    pub texture_strength: f64,
    pub texture_scale: f64,
    pub texture_seed: u64,

    /// Marine diffusivity, m²/yr: how fast sediment that reaches the sea
    /// spreads over the sea floor (see [`crate::marine`]). 0 leaves it where
    /// it arrives.
    pub marine_diffusivity: f64,
    /// Water depth over which wave-driven spreading dies away by a factor of
    /// e, m (Kaufman et al. 1991). Infinite keeps it the same at all depths.
    pub wave_depth: f64,
    /// Deepest the open ocean's floor may sit below sea level at the map's
    /// ocean edge, m. 0 puts the ocean edge at sea level.
    pub ocean_depth: f64,
    /// Uplift driven by the mantle (dynamic topography), m, spread evenly
    /// over the years from `dynamic_start` to `dynamic_end` and the same
    /// everywhere on the map, sea floor included. It is held up by the
    /// mantle's flow, not by any load, so isostasy does not answer it.
    pub dynamic_uplift: f64,
    pub dynamic_start: f64,
    pub dynamic_end: f64,
}

impl Default for Params {
    fn default() -> Self {
        Self {
            dt: 10_000.0,
            m: 0.5,
            n: 1.0,
            k_scale: 1.0,
            diffusivity: 0.01,
            uplift_rate: 0.0,
            uplift_end: f64::INFINITY,
            runoff: 1.0,
            isostasy: 0.0,
            elastic_thickness: f64::INFINITY,
            inland_lowering: 0.0,
            inland_burst: 0.0,
            inland_burst_start: 0.0,
            inland_burst_end: 0.0,
            deposition: 0.0,
            multiple_flow: false,
            flow_exponent: 1.0,
            eruption_scale: 1.0,
            erosion_threshold: 0.0,
            flood_variability: 1.0,
            discharge_exponent: 1.0,
            precipitation: REFERENCE_PRECIPITATION,
            orographic: false,
            wind_speed: 10.0,
            wind_from: 90.0,
            storm_fraction: 0.05,
            sea_level: 0.0,
            highstand: 0.0,
            highstand_time: 0.0,
            highstand_width: 20.0e6,
            cycle_period: 100_000.0,
            cycles_from: 0.0,
            cycle_sea_fall: 0.0,
            cycle_ela_fall: 0.0,
            glaciers: false,
            ela: 3000.0,
            balance_gradient: 0.005,
            max_accumulation: 2.0,
            sliding_fraction: 2.0,
            glacial_erodibility: 1.0e-4,
            channel_area: 0.0,
            critical_slope: f64::INFINITY,
            texture_strength: 0.0,
            texture_scale: 3000.0,
            texture_seed: 1,
            marine_diffusivity: 0.0,
            wave_depth: f64::INFINITY,
            ocean_depth: 0.0,
            dynamic_uplift: 0.0,
            dynamic_start: 0.0,
            dynamic_end: 0.0,
        }
    }
}

/// Summary numbers for display.
#[derive(Clone, Copy, Debug, Default)]
pub struct Stats {
    pub min_elevation: f64,
    pub max_elevation: f64,
    pub mean_elevation: f64,
    /// Mean surface lowering rate relative to the rock, m/yr.
    pub mean_erosion_rate: f64,
    /// Fraction of cells under lakes (unfilled depressions).
    pub lake_fraction: f64,
    /// Mean thickness of deposited cover, m.
    pub mean_cover: f64,
    /// Sediment leaving the map through its outlets, cubic metres per year.
    pub sediment_export: f64,
    /// Sweeps the sediment solver needed in the last step.
    pub solver_passes: usize,
    /// Slowest and fastest vertical motion of the plate from isostasy over
    /// the map, m/yr (negative is sinking).
    pub rebound_min: f64,
    pub rebound_max: f64,
    /// Least, mean and greatest precipitation over the map, m/yr.
    pub rain_min: f64,
    pub rain_mean: f64,
    pub rain_max: f64,
    /// Lava erupted so far, cubic metres.
    pub lava_erupted: f64,
    /// Whether lava erupted during the last step.
    pub erupting: bool,
    /// Sea level over the last step, relative to the starting coastline, m.
    pub sea_level: f64,
    /// Snowline over the last step, m.
    pub ela: f64,
    /// Fraction of the map under the sea, and under ice.
    pub sea_fraction: f64,
    pub ice_fraction: f64,
    /// Thickest ice on the map, m.
    pub max_ice: f64,
    /// Mean rate at which landslides lowered the land in the last step, m/yr.
    pub landslide_rate: f64,
    /// Sediment laid down on the sea floor in the last step, m³/yr.
    pub marine_deposition: f64,
}

#[derive(Clone, Copy, PartialEq)]
enum NodeKind {
    /// An outlet: its elevation is not the river solver's to change.
    Fixed,
    /// Under standing water.
    Lake,
    /// Under the sea: rivers end here, at the sea surface, and their
    /// sediment is handed to the sea floor (see `Model::marine`).
    Sea,
    River,
}

/// One cell as the river solver sees it.
#[derive(Clone, Copy)]
struct RiverNode {
    /// This cell's downhill links: a run of `drops` entries in the solver's
    /// link list starting at `first_drop`. None for an outlet.
    first_drop: u32,
    drops: u8,
    kind: NodeKind,
    /// Surface after uplift, before this step's erosion, m.
    top: f64,
    /// Current estimate of the new surface, m.
    z: f64,
    /// Net lowering summed over the cells upstream, m.
    inflow: f64,
    /// Lake: depth of water that sediment can fill. River: thickness of the
    /// unit at the top of the column. Metres.
    cap: f64,
    /// Erodibility of the top unit times stream power.
    rate: f64,
    /// Thickness and rate of the unit beneath the top one. Thin veneers of
    /// sediment over rock are common, and this lets the solver handle them
    /// without visiting the column.
    cap_below: f64,
    rate_below: f64,
    /// Deposition coefficient times cell area over drainage area.
    gain: f64,
    /// Rock released here this step by ice (at its snouts) and by
    /// landslides, m, which the rivers carry away.
    source: f64,
    /// Highest level of the cells that drain into this one, m: sediment
    /// cannot build the cell above it, for the water carrying it would go
    /// round. Set in each downstream sweep, from the donors' new levels.
    ceiling: f64,
}

impl RiverNode {
    /// The level that cells draining into this one are cutting down toward:
    /// its surface, or for a lake or the sea the water surface, which a river
    /// cannot cut below.
    #[inline]
    fn level(&self) -> f64 {
        match self.kind {
            NodeKind::Lake | NodeKind::Sea => self.top + self.cap,
            _ => self.z,
        }
    }
}

impl RiverNode {
    /// A placeholder, overwritten before the solver reads it.
    const EMPTY: RiverNode = RiverNode {
        first_drop: 0,
        drops: 0,
        kind: NodeKind::Fixed,
        top: 0.0,
        z: 0.0,
        inflow: 0.0,
        cap: 0.0,
        rate: 0.0,
        cap_below: 0.0,
        rate_below: 0.0,
        gain: 0.0,
        source: 0.0,
        ceiling: 0.0,
    };
}

/// Depth of standing water over cell `i`: the sea, or a lake filling a
/// depression to its spill level, m.
fn water_depth(i: usize, sea: &[bool], sea_level: f64, flow: &Flow, z: &[f64]) -> f64 {
    if sea[i] {
        (sea_level - z[i]).max(0.0)
    } else if flow.lake[i] {
        (flow.filled[i] - z[i]).max(0.0)
    } else {
        0.0
    }
}

/// How fast the rock of each column rises, read-only, so that cells can be
/// looked at on separate cores.
#[derive(Clone, Copy)]
struct Uplift<'a> {
    pattern: &'a [f64],
    rate: f64,
    tectonic: &'a [f64],
    rebound: &'a [f64],
    lowering: f64,
}

impl<'a> Uplift<'a> {
    /// `rate` is the patterned uplift's rate for the step
    /// (`Params::uplift_over`), `lowering` the interior's
    /// (`Params::inland_rate`).
    fn new(rate: f64, lowering: f64, pattern: &'a [f64], tectonic: &'a [f64], rebound: &'a [f64]) -> Self {
        Self { pattern, rate, tectonic, rebound, lowering }
    }

    /// Total rock uplift rate at a cell, m/yr: tectonic (uplift and rifting)
    /// plus isostatic.
    #[inline]
    fn at(&self, i: usize) -> f64 {
        self.pattern[i] * self.rate + self.tectonic[i] + self.rebound[i]
    }

    /// Rate at which an inland base-level cell's elevation changes, m/yr.
    /// It stands for the continental interior beyond the map: it floats on
    /// the same plate, so it rises with rebound, and it wears down at the
    /// prescribed interior rate.
    fn outlet(&self, i: usize) -> f64 {
        self.rebound[i] + self.tectonic[i] - self.lowering
    }
}

/// The rock of every column, read-only: what lies under a cell, without the
/// rest of the model, so that cells can be looked at on separate cores.
#[derive(Clone, Copy)]
struct Rock<'a> {
    nx: usize,
    dx: f64,
    strat: &'a Stratigraphy,
    cover: &'a Cover,
    z: &'a [f64],
    rock_uplift: &'a [f64],
    intrusion: &'a [u8],
}

impl<'a> Rock<'a> {
    fn new(
        grid: Grid,
        strat: &'a Stratigraphy,
        cover: &'a Cover,
        z: &'a [f64],
        rock_uplift: &'a [f64],
        intrusion: &'a [u8],
    ) -> Self {
        Self { nx: grid.nx, dx: grid.dx, strat, cover, z, rock_uplift, intrusion }
    }

    /// As `Model::bedrock_height`.
    fn bedrock_height(&self, i: usize) -> f64 {
        self.z[i] - self.cover.total(i) - self.rock_uplift[i]
    }

    fn intrusion_at(&self, i: usize) -> Option<u8> {
        (self.intrusion[i] != NO_INTRUSION).then_some(self.intrusion[i])
    }

    fn position(&self, i: usize) -> (f64, f64) {
        ((i % self.nx) as f64 * self.dx, (i / self.nx) as f64 * self.dx)
    }

    /// Density of the bedrock at the rock surface, kg/m³.
    fn bedrock_density(&self, i: usize) -> f64 {
        let (x, y) = self.position(i);
        let material = self.strat.unit_below(self.bedrock_height(i), x, y, self.intrusion_at(i)).0;
        self.strat.materials[material as usize].density
    }

    /// The material at the surface: the uppermost bed thick enough to
    /// count, else the bedrock.
    fn surface_material(&self, i: usize) -> u8 {
        match self.cover.beds(i).iter().rev().find(|b| b.thickness > VISIBLE_COVER) {
            Some(bed) => bed.material,
            None => {
                let (x, y) = self.position(i);
                let rock_h = self.z[i] - self.cover.total(i) - self.rock_uplift[i];
                self.strat.unit_below(rock_h, x, y, self.intrusion_at(i)).0
            }
        }
    }
}

/// One downhill link as the river solver sees it.
#[derive(Clone, Copy)]
struct Drop {
    /// Place of the lower neighbour in the drainage order.
    to: u32,
    /// Share of the cell's water and sediment taking this link.
    share: f64,
    /// `share / length^n`: this link's contribution to the erosion rate per
    /// unit of `(height difference)^n`.
    pull: f64,
}

impl Params {
    /// Mean rate of the patterned uplift over the step `[from, from + dt]`,
    /// m/yr where the pattern equals 1: the full rate until `uplift_end`, the
    /// share of the step before it in the step it falls in, nothing after.
    pub fn uplift_over(&self, from: f64, dt: f64) -> f64 {
        if from + dt <= self.uplift_end {
            self.uplift_rate
        } else if from >= self.uplift_end || dt <= 0.0 {
            0.0
        } else {
            self.uplift_rate * (self.uplift_end - from) / dt
        }
    }

    /// Mean rate at which the interior beyond the inland edge is lowered
    /// over the step `[from, from + dt]`, m/yr: the steady rate, and the
    /// share of any burst that falls in the step.
    pub fn inland_rate(&self, from: f64, dt: f64) -> f64 {
        let (start, end) = (self.inland_burst_start, self.inland_burst_end);
        if self.inland_burst == 0.0 || end <= start || dt <= 0.0 {
            return self.inland_lowering;
        }
        let overlap = ((from + dt).min(end) - from.max(start)).max(0.0);
        self.inland_lowering + self.inland_burst / (end - start) * overlap / dt
    }
}

pub struct Model {
    pub grid: Grid,
    pub params: Params,
    pub strat: Stratigraphy,
    /// Elapsed model time in years.
    pub time: f64,

    /// Surface elevation, m.
    pub z: Vec<f64>,
    /// Cumulative rock uplift, m. `z - cover - rock_uplift` is the bedrock
    /// surface's position in the rock frame, which selects the bedrock layer.
    pub rock_uplift: Vec<f64>,
    /// Beds deposited on top of the bedrock during the run.
    pub cover: Cover,
    /// Dimensionless uplift pattern, scaled by `params.uplift_rate`.
    pub uplift_pattern: Vec<f64>,
    /// Cells held at fixed elevation; the drainage network ends here.
    pub base_level: Vec<bool>,

    /// Material at the surface of each cell (index into `strat.materials`).
    pub material: Vec<u8>,
    /// Erosion rate over the last step, m/yr (negative where the surface was
    /// built up by hillslope deposition).
    pub erosion_rate: Vec<f64>,
    /// Flow routing from the last step.
    pub flow: Flow,
    /// Rock uplift rate from isostasy at each cell, m/yr, set by the erosion
    /// and loading of the previous step. Negative where the plate is sinking.
    pub rebound: Vec<f64>,
    /// The mean of `rebound` over the map, m/yr.
    pub rebound_rate: f64,
    /// Sediment carried out of each cell by rivers over the last step, cubic
    /// metres per year. At an outlet this is what leaves the map.
    pub sediment_flux: Vec<f64>,
    /// Sweeps the sediment solver needed in the last step.
    pub solver_passes: usize,
    /// The scenario's volcanic episode, if it has one.
    pub volcanism: Option<Volcanism>,
    /// The scenario's rifting episode, if it has one.
    pub rift: Option<Rift>,
    /// Vertical velocity of the rock from rifting at each cell over the last
    /// step, m/yr (negative is sinking).
    pub tectonic: Vec<f64>,
    /// Rate at which a necking rift's columns push back up, m/yr (see
    /// [`crate::rift`]); the plate answers it by bending.
    pub necking: Vec<f64>,
    /// Long-term mean precipitation at each cell, m/yr.
    pub precipitation: Vec<f64>,
    /// The air during rain-bearing weather.
    pub air: Atmosphere,
    /// Mean thickness of lava added over the land in the last step, m.
    pub lava_added: f64,
    /// Base-level cells that are open ocean: they sit at sea level.
    pub ocean: Vec<bool>,
    /// Cells under the sea in the last step.
    pub sea: Vec<bool>,
    /// Sea level and snowline over the last step, m.
    pub sea_level: f64,
    pub ela: f64,
    /// Ice thickness at each cell in the last step, m.
    pub ice: Vec<f64>,
    /// Ice crossing each cell in the last step, m³/yr.
    pub ice_flux: Vec<f64>,
    /// Shear stress the ice put on its bed at each cell in the last step,
    /// Pa, and the speed it slid at, m/yr.
    pub ice_stress: Vec<f64>,
    pub sliding: Vec<f64>,
    /// Rock the ice carried to its snouts in the last step and released to
    /// the rivers at each cell, m.
    pub outwash: Vec<f64>,
    /// The glaciers on their own, coarser grid (see [`glacier::IceGrid`]).
    pub ice_grid: glacier::IceGrid,
    /// Slope of the ice surface over each cell, and the thickness of the
    /// ice on the coarse grid above it, m.
    ice_slope: Vec<f64>,
    ice_coarse: Vec<f64>,
    /// Each cell's creep multiplier this step (from its surface material).
    creep: Vec<f64>,
    /// For each cell in a hollow: the level of the hollow's lip and the
    /// distance to it along the water's path (0 where there is no hollow).
    lip: Vec<f64>,
    lip_distance: Vec<f64>,
    /// Load taken off each cell in the last step, as a thickness of crust
    /// per year (negative where load was added). The plate answers this.
    pub unloading: Vec<f64>,
    /// Multiplier on erodibility at each cell from the rock's texture.
    pub texture: Vec<f64>,
    /// Floor of each open-ocean cell as the plate moves it, m. The cell sits
    /// at the lower of this and the deepest the ocean edge may be.
    pub ocean_floor: Vec<f64>,
    /// Depth of sea or lake water over each cell at the end of the last
    /// step, m.
    pub water: Vec<f64>,

    /// For each cell, the material of the dyke cutting it, or `NO_INTRUSION`.
    intrusion: Vec<u8>,
    lava_gain: Vec<f64>,
    /// Cells whose elevation rivers and hillslopes leave alone: base level
    /// and sea.
    fixed: Vec<bool>,
    /// Inland outlets, which lava does not cross.
    lava_wall: Vec<bool>,
    /// The surface water flows over: the land, and the sea's surface.
    surface: Vec<f64>,
    /// Rock eroded by ice at each cell in the last step, m.
    pub glacial: Vec<f64>,
    /// Rock brought down by landslides at each cell in the last step, m.
    slid: Vec<f64>,
    landslides: Landslides,
    /// The settings `texture` was made with.
    texture_for: (f64, f64, u64),
    pub marine: Marine,
    /// Sediment reaching each sea cell from the rivers in the last step, m.
    marine_supply: Vec<f64>,
    /// Sediment lying on each cell as the marine step begins, m.
    marine_cover: Vec<f64>,
    /// Share of the marine diffusivity that applies at each cell this step.
    marine_mobility: Vec<f64>,
    /// Sediment leaving the map in the last step, m³/yr, and laid down on the
    /// sea floor, m³/yr.
    sediment_export: f64,
    marine_deposited: f64,
    /// Each column at the start of the step, for isostasy: elevation, the
    /// bedrock surface in the rock frame and its density, the mass of its
    /// beds, and its water and ice.
    z_start: Vec<f64>,
    bedrock_start: Vec<f64>,
    density_start: Vec<f64>,
    beds_start: Vec<f64>,
    water_start: Vec<f64>,
    ice_start: Vec<f64>,
    flood_stack: Vec<u32>,
    orography: Orography,
    flexure: Flexure,
    /// The river erosion law for the current flood settings.
    law: FloodLaw,
    /// Surface after uplift, before this step's erosion.
    scratch: Vec<f64>,
    before_creep: Vec<f64>,
    /// Stream power per unit erodibility and slope, per cell.
    power: Vec<f64>,
    /// Each cell's place in the drainage order.
    position: Vec<u32>,
    /// Where the links of the cell at each place in the drainage order
    /// start in the river solver's link list; last, the number of links.
    first_drops: Vec<u32>,
    /// The cells in drainage order, as the river solver sees them, and
    /// their downhill links.
    nodes: Vec<RiverNode>,
    drops: Vec<Drop>,
    /// Net lowering summed over each cell's upstream cells, m, from the last
    /// step.
    inflow: Vec<f64>,
}

impl Model {
    /// Build a model from an initial surface. `base_level` cells keep their
    /// initial elevation for the whole run.
    pub fn new(
        grid: Grid,
        z: Vec<f64>,
        base_level: Vec<bool>,
        uplift_pattern: Vec<f64>,
        strat: Stratigraphy,
        params: Params,
    ) -> Self {
        let n = grid.len();
        assert_eq!(z.len(), n);
        assert_eq!(base_level.len(), n);
        assert_eq!(uplift_pattern.len(), n);
        let ocean: Vec<bool> = (0..n).map(|i| base_level[i] && z[i] <= SEA_LEVEL).collect();
        let ocean_floor = z.clone();
        let mut model = Self {
            grid,
            params,
            strat,
            time: 0.0,
            z,
            rock_uplift: vec![0.0; n],
            cover: Cover::new(n),
            uplift_pattern,
            base_level,
            material: vec![0; n],
            erosion_rate: vec![0.0; n],
            flow: Flow::new(n),
            rebound: vec![0.0; n],
            rebound_rate: 0.0,
            sediment_flux: vec![0.0; n],
            solver_passes: 0,
            volcanism: None,
            rift: None,
            tectonic: vec![0.0; n],
            necking: vec![0.0; n],
            precipitation: vec![REFERENCE_PRECIPITATION; n],
            air: Atmosphere::default(),
            lava_added: 0.0,
            intrusion: vec![NO_INTRUSION; n],
            lava_gain: vec![0.0; n],
            ocean,
            sea: vec![false; n],
            sea_level: SEA_LEVEL,
            ela: f64::INFINITY,
            ice: vec![0.0; n],
            fixed: vec![false; n],
            lava_wall: vec![false; n],
            surface: vec![0.0; n],
            ice_flux: vec![0.0; n],
            ice_stress: vec![0.0; n],
            sliding: vec![0.0; n],
            outwash: vec![0.0; n],
            ice_grid: glacier::IceGrid::new(&grid),
            ice_slope: vec![0.0; n],
            ice_coarse: vec![0.0; n],
            creep: vec![1.0; n],
            lip: vec![0.0; n],
            lip_distance: vec![0.0; n],
            glacial: vec![0.0; n],
            slid: vec![0.0; n],
            landslides: Landslides::new(n),
            texture: vec![1.0; n],
            texture_for: (0.0, 0.0, 0),
            ocean_floor,
            water: vec![0.0; n],
            marine: Marine::new(n),
            marine_supply: vec![0.0; n],
            marine_cover: vec![0.0; n],
            marine_mobility: vec![1.0; n],
            sediment_export: 0.0,
            marine_deposited: 0.0,
            z_start: vec![0.0; n],
            bedrock_start: vec![0.0; n],
            density_start: vec![0.0; n],
            beds_start: vec![0.0; n],
            water_start: vec![0.0; n],
            ice_start: vec![0.0; n],
            flood_stack: Vec::new(),
            law: FloodLaw::none(),
            orography: Orography::new(&grid),
            flexure: Flexure::new(&grid),
            unloading: vec![0.0; n],
            scratch: vec![0.0; n],
            before_creep: vec![0.0; n],
            power: vec![0.0; n],
            position: vec![0; n],
            first_drops: Vec::with_capacity(n + 1),
            nodes: Vec::with_capacity(n),
            drops: Vec::with_capacity(2 * n),
            inflow: vec![0.0; n],
        };
        model.update_texture();
        model.update_climate(0.0, model.params.dt);
        for i in 0..n {
            if model.ocean[i] {
                model.z[i] = model.ocean_floor[i].min(model.sea_level - model.params.ocean_depth);
            }
        }
        model.flood();
        for dyke in model.strat.dykes.clone() {
            model.mark_dyke(&dyke);
        }
        model.update_surface();
        model.route();
        for i in 0..n {
            model.water[i] = model.water_depth(i);
        }
        model
    }

    /// Depth of sea or lake water over cell `i` now, m.
    fn water_depth(&self, i: usize) -> f64 {
        water_depth(i, &self.sea, self.sea_level, &self.flow, &self.z)
    }

    /// Density of the bedrock at the bedrock surface of cell `i`, kg/m³.
    /// Remake the rock texture if its settings have changed.
    fn update_texture(&mut self) {
        let p = &self.params;
        let wanted = (p.texture_strength, p.texture_scale, p.texture_seed);
        if wanted != self.texture_for {
            self.texture = hillslope::texture(&self.grid, wanted.0, wanted.1, wanted.2);
            self.texture_for = wanted;
        }
    }

    /// Sea level and snowline for the step starting at `from`, averaged over
    /// the step.
    fn update_climate(&mut self, from: f64, dt: f64) {
        let p = &self.params;
        let phase = sea::glacial_phase_mean(from, dt, p.cycles_from, p.cycle_period);
        let middle = from + 0.5 * dt;
        let high = sea::highstand(middle, p.highstand, p.highstand_time, p.highstand_width);
        self.sea_level = p.sea_level + high - p.cycle_sea_fall * phase;
        self.ela = p.ela - p.cycle_ela_fall * phase;
    }

    /// Let the sea in over whatever low land it can reach. An inland map edge
    /// that has sunk below sea level opens to the ocean first.
    fn flood(&mut self) {
        for i in 0..self.z.len() {
            if self.base_level[i] && !self.ocean[i] && self.z[i] < self.sea_level {
                self.ocean[i] = true;
                self.ocean_floor[i] = self.z[i];
            }
        }
        sea::flood(
            &self.grid,
            &self.z,
            &self.ocean,
            self.sea_level,
            &mut self.sea,
            &mut self.flood_stack,
        );
        for i in 0..self.z.len() {
            self.fixed[i] = self.base_level[i] || self.sea[i];
        }
    }

    /// Record which cells a dyke cuts. Whatever was deposited on those cells
    /// is cut too, and becomes dyke rock.
    fn mark_dyke(&mut self, dyke: &Dyke) {
        let Grid { nx, dx, .. } = self.grid;
        // Wide enough that the cells along any trace form an unbroken line.
        let reach = dyke.half_width.max(0.51 * dx);
        for i in 0..self.z.len() {
            let (x, y) = ((i % nx) as f64 * dx, (i / nx) as f64 * dx);
            if dyke.distance(x, y) <= reach {
                self.intrusion[i] = dyke.material;
                self.cover.replace(i, dyke.material);
            }
        }
    }

    /// Intrude a dyke during the run.
    pub fn add_dyke(&mut self, dyke: Dyke) {
        self.mark_dyke(&dyke);
        self.strat.dykes.push(dyke);
        self.update_surface();
    }

    #[inline]
    fn intrusion_at(&self, i: usize) -> Option<u8> {
        let material = self.intrusion[i];
        (material != NO_INTRUSION).then_some(material)
    }

    /// Erupt this step's share of the volcanic episode: flow units pour from
    /// random points along the fissures and freeze into beds of lava. Returns
    /// the mean thickness added over the land, in metres.
    fn erupt(&mut self, dt: f64) -> f64 {
        let Some(mut episode) = self.volcanism.take() else { return 0.0 };
        let Grid { nx, ny, dx } = self.grid;
        self.lava_gain.fill(0.0);
        // The lava field carries on beyond the map, so at an inland edge as
        // much lava flows in from beyond as flows out: the edge reflects it.
        // Lava that reaches the sea is lost to it.
        for i in 0..self.z.len() {
            self.lava_wall[i] = self.base_level[i] && !self.sea[i];
        }
        let due = episode.rate * self.params.eruption_scale * episode.overlap(self.time, dt);
        let mut added = 0.0;
        if due > 0.0 && !episode.fissures.is_empty() {
            episode.pending += due;
            while episode.pending >= episode.flow_volume {
                episode.pending -= episode.flow_volume;
                let which = (episode.random() * episode.fissures.len() as f64) as usize;
                let which = which.min(episode.fissures.len() - 1);
                let fissure = episode.fissures[which];
                if let (Some(material), false) = (episode.dyke, episode.fed[which]) {
                    // The first eruption along a fissure leaves its feeder.
                    episode.fed[which] = true;
                    let dyke =
                        Dyke { from: fissure.from, to: fissure.to, half_width: 0.0, material };
                    self.mark_dyke(&dyke);
                    self.strat.dykes.push(dyke);
                }
                let along = episode.random();
                let x = fissure.from.0 + along * (fissure.to.0 - fissure.from.0);
                let y = fissure.from.1 + along * (fissure.to.1 - fissure.from.1);
                let cx = ((x / dx).round().max(0.0) as usize).min(nx - 1);
                let cy = ((y / dx).round().max(0.0) as usize).min(ny - 1);
                let lost = episode.flows.pour(
                    &self.grid,
                    &mut self.z,
                    &mut self.lava_gain,
                    &self.sea,
                    &self.lava_wall,
                    cy * nx + cx,
                    episode.flow_volume,
                    episode.flow_thickness,
                    episode.reach(),
                );
                episode.erupted += episode.flow_volume;
                episode.lost += lost;
            }
            let mut land = 0usize;
            for i in 0..self.z.len() {
                land += !self.base_level[i] as usize;
                if self.lava_gain[i] > 0.0 {
                    self.cover.deposit(i, episode.lava, self.lava_gain[i]);
                    added += self.lava_gain[i];
                }
            }
            added /= land.max(1) as f64;
            // The lava field carries on beyond the map, so the land that an
            // inland outlet stands for is buried as deeply as the land
            // beside it.
            for i in 0..self.z.len() {
                if !(self.base_level[i] && !self.ocean[i]) {
                    continue;
                }
                let (cx, cy) = ((i % nx) as i32, (i / nx) as i32);
                let (mut sum, mut count) = (0.0, 0);
                for &(ox, oy, _, _) in &crate::flow::NEIGHBOURS {
                    let (x, y) = (cx + ox, cy + oy);
                    if x < 0 || y < 0 || x >= nx as i32 || y >= ny as i32 {
                        continue;
                    }
                    let j = y as usize * nx + x as usize;
                    if !self.base_level[j] {
                        sum += self.lava_gain[j];
                        count += 1;
                    }
                }
                if count > 0 && sum > 0.0 {
                    let burial = sum / count as f64;
                    self.z[i] += burial;
                    self.cover.deposit(i, episode.lava, burial);
                }
            }
        }
        self.volcanism = Some(episode);
        added
    }

    /// Fill every closed depression to its spill level with sediment, as an
    /// old land surface with integrated drainage would have done long ago.
    pub fn fill_depressions(&mut self) {
        self.route();
        for i in 0..self.z.len() {
            let depth = self.flow.filled[i] - self.z[i];
            if depth > 0.0 && !self.fixed[i] {
                self.cover.deposit(i, self.strat.sediment, depth);
                self.z[i] = self.flow.filled[i];
            }
        }
        self.update_surface();
        self.route();
    }

    /// Work out the rain over the current surface, then route it.
    fn route(&mut self) {
        for i in 0..self.z.len() {
            self.surface[i] = if self.sea[i] { self.z[i].max(self.sea_level) } else { self.z[i] };
        }
        let p = &self.params;
        if p.orographic {
            let rain = Rain {
                background: p.precipitation,
                wind_speed: p.wind_speed,
                wind_from: p.wind_from,
                storm_fraction: p.storm_fraction,
            };
            self.orography.precipitation(
                &self.grid,
                &self.surface,
                &rain,
                &self.air,
                &mut self.precipitation,
            );
        } else {
            self.precipitation.fill(p.precipitation);
        }
        let routing = if p.multiple_flow {
            Routing::Multiple { exponent: p.flow_exponent }
        } else {
            Routing::Steepest
        };
        self.flow.route_weighted(
            &self.grid,
            &self.surface,
            &self.fixed,
            p.runoff / REFERENCE_PRECIPITATION,
            &self.precipitation,
            routing,
        );
    }

    /// Advance the model by `params.dt` years.
    pub fn step(&mut self) {
        let dt = self.params.dt;
        let n_cells = self.grid.len();

        // This step's sea level and snowline, and the rift's motion.
        self.update_climate(self.time, dt);
        // The plate can push a necking rift back up only if it bends.
        let flexural = self.params.isostasy > 0.0
            && self.params.elastic_thickness.is_finite();
        match &self.rift {
            Some(rift) => rift.rates(self.time, dt, flexural, &mut self.tectonic, &mut self.necking),
            None => {
                self.tectonic.fill(0.0);
                self.necking.fill(0.0);
            }
        }
        // Uplift driven by the mantle, the same everywhere on the map.
        let Params { dynamic_uplift, dynamic_start, dynamic_end, .. } = self.params;
        if dynamic_uplift != 0.0 && dynamic_end > dynamic_start {
            let overlap = ((self.time + dt).min(dynamic_end) - self.time.max(dynamic_start)).max(0.0);
            let rate = dynamic_uplift / (dynamic_end - dynamic_start) * overlap / dt;
            for value in &mut self.tectonic {
                *value += rate;
            }
        }

        // Each column as the step begins, so that isostasy can respond to
        // the change in its mass.
        let rock = Rock::new(self.grid, &self.strat, &self.cover, &self.z, &self.rock_uplift, &self.intrusion);
        self.z_start
            .par_iter_mut()
            .zip(self.bedrock_start.par_iter_mut())
            .zip(self.density_start.par_iter_mut().zip(self.beds_start.par_iter_mut()))
            .enumerate()
            .with_min_len(PAR_CELLS)
            .for_each(|(i, ((z_start, bedrock), (density, beds)))| {
                *z_start = rock.z[i];
                *bedrock = rock.bedrock_height(i);
                *density = rock.bedrock_density(i);
                *beds = rock.cover.mass(i, &rock.strat.materials);
            });
        self.water_start.copy_from_slice(&self.water);
        self.ice_start.copy_from_slice(&self.ice);

        // Rock uplift. The rock frame rises everywhere; base-level cells
        // follow the sea or the land beyond the map, and rock rising through
        // them faster than that is removed.
        {
            let lowering = self.params.inland_rate(self.time, dt);
            let rate = self.params.uplift_over(self.time, dt);
            let uplift = Uplift::new(rate, lowering, &self.uplift_pattern, &self.tectonic, &self.rebound);
            let (base_level, ocean) = (&self.base_level, &self.ocean);
            let deepest = self.sea_level - self.params.ocean_depth;
            self.rock_uplift
                .par_iter_mut()
                .zip(self.z.par_iter_mut().zip(self.ocean_floor.par_iter_mut()))
                .enumerate()
                .with_min_len(PAR_CELLS)
                .for_each(|(i, (rock, (z, floor)))| {
                    let du = uplift.at(i) * dt;
                    *rock += du;
                    if !base_level[i] {
                        *z += du;
                    } else if ocean[i] {
                        *floor += du;
                        *z = floor.min(deepest);
                    } else {
                        *z += uplift.outlet(i) * dt;
                    }
                });
        }
        self.flood();
        self.lava_added = self.erupt(dt);
        self.scratch.copy_from_slice(&self.z);

        // Slopes made too steep by uplift or by last step's cutting fail.
        // The debris joins the rivers' load where it falls.
        self.update_texture();
        let critical = self.params.critical_slope;
        self.landslides.trim(&self.grid, &mut self.z, &self.fixed, critical, &mut self.slid);
        for i in 0..n_cells {
            if self.slid[i] > 0.0 {
                self.cover.erode(i, self.slid[i]);
            }
        }

        self.route();
        self.glaciers(dt);
        let exported = self.rivers(dt);
        let offshore = self.marine(dt);
        let cell_area = self.grid.dx * self.grid.dx;
        self.sediment_export = (exported + offshore) * cell_area / dt;
        self.before_creep.copy_from_slice(&self.z);
        // Each cell creeps as its surface material does.
        let materials = &self.strat.materials;
        self.creep.par_iter_mut().zip(self.material.par_iter()).with_min_len(PAR_CELLS).for_each(|(creep, &m)| {
            *creep = materials[m as usize].creep;
        });
        diffuse_varying(
            &self.grid,
            &mut self.z,
            &self.fixed,
            self.params.diffusivity,
            &self.creep,
            dt,
            &mut self.erosion_rate, // reused as scratch; overwritten below
        );
        // Creep strips material where the surface fell and lays it down as
        // sediment where the surface rose.
        let (z, before, sediment) = (&self.z, &self.before_creep, self.strat.sediment);
        self.cover.columns().enumerate().with_min_len(PAR_CELLS).for_each(|(i, mut column)| {
            let change = z[i] - before[i];
            if change > 0.0 {
                column.deposit(sediment, change);
            } else if change < 0.0 {
                column.erode(-change);
            }
        });

        // The plate answers the change in each column's mass: rock eroded,
        // beds laid down (lava among them), water and ice. Loads are counted
        // as thicknesses of crust. It responds to what happens on the map
        // itself, not to the rock carried out through the boundary cells.
        {
            let rock = Rock::new(self.grid, &self.strat, &self.cover, &self.z, &self.rock_uplift, &self.intrusion);
            let (z, z_start, scratch) = (&self.z, &self.z_start, &self.scratch);
            let (base_level, sea, sea_level, flow) = (&self.base_level, &self.sea, self.sea_level, &self.flow);
            // (Only `at` is used here, which the interior's lowering leaves out.)
            let rate = self.params.uplift_over(self.time, dt);
            let uplift = Uplift::new(rate, 0.0, &self.uplift_pattern, &self.tectonic, &self.rebound);
            let (density_start, bedrock_start, beds_start) = (&self.density_start, &self.bedrock_start, &self.beds_start);
            let (water_start, ice, ice_start) = (&self.water_start, &self.ice, &self.ice_start);
            self.erosion_rate
                .par_iter_mut()
                .zip(self.unloading.par_iter_mut().zip(self.water.par_iter_mut()))
                .enumerate()
                .with_min_len(PAR_CELLS)
                .for_each(|(i, (erosion, (unloading, water)))| {
                    let depth = water_depth(i, sea, sea_level, flow, z);
                    *erosion = if base_level[i] {
                        // Rock rising faster than the cell itself is removed
                        // there.
                        uplift.at(i) - (z[i] - z_start[i]) / dt
                    } else {
                        let mass_change = density_start[i] * (rock.bedrock_height(i) - bedrock_start[i])
                            + (rock.cover.mass(i, &rock.strat.materials) - beds_start[i])
                            + sea::WATER_DENSITY * (depth - water_start[i])
                            + glacier::ICE_DENSITY * (ice[i] - ice_start[i]);
                        *unloading = -mass_change / (CRUST_DENSITY * dt);
                        (scratch[i] - z[i]) / dt
                    };
                    *water = depth;
                });
        }
        // Summed in cell order, so the mean is the same whatever the cores.
        let (mut total, mut land) = (0.0, 0usize);
        for i in 0..n_cells {
            if !self.base_level[i] {
                total += self.unloading[i];
                land += 1;
            }
        }
        // The land beyond the map is taken to be, on average, like the map.
        let mean = total / land.max(1) as f64;
        for i in 0..n_cells {
            if self.base_level[i] {
                self.unloading[i] = mean;
            }
        }
        let factor = self.params.isostasy.clamp(0.0, 1.0);
        // A necking rift's columns push back up (see `crate::rift`): a load
        // taken off, scaled so that where the plate cannot spread it the
        // push exactly cancels the extra pull.
        if factor > 0.0 {
            for i in 0..n_cells {
                self.unloading[i] += self.necking[i] / factor;
            }
        }
        let te = self.params.elastic_thickness;
        if te.is_infinite() || factor == 0.0 {
            self.rebound.fill(factor * mean);
            self.rebound_rate = factor * mean;
        } else {
            self.flexure.respond(&self.grid, te, &self.unloading, &mut self.rebound);
            for rate in &mut self.rebound {
                *rate *= factor;
            }
            self.rebound_rate = self.rebound.iter().sum::<f64>() / n_cells as f64;
        }
        self.update_surface();
        self.time += dt;
    }

    /// Spread the sediment that reached the sea over the sea floor (see
    /// [`crate::marine`]), and record what it laid down. Returns the
    /// thickness, summed over cells, that reached the open ocean.
    fn marine(&mut self, dt: f64) -> f64 {
        let r = self.params.marine_diffusivity * dt / (self.grid.dx * self.grid.dx);
        self.before_creep.copy_from_slice(&self.z);
        let wave_depth = self.params.wave_depth;
        for i in 0..self.z.len() {
            self.marine_cover[i] = self.cover.total(i);
            self.marine_mobility[i] = crate::marine::mobility(self.sea_level - self.z[i], wave_depth);
        }
        let out = self.marine.step(
            &self.grid,
            &mut self.z,
            &self.sea,
            &self.ocean,
            &self.marine_supply,
            &self.marine_cover,
            &self.marine_mobility,
            r,
        );
        // A delta builds up to sea level, not above it: what the sea floor
        // within reach cannot hold this step is carried on past the coast
        // (counted with what reaches the open ocean). Without this a river
        // emptying into a small pocket of sea piles kilometres of sediment
        // into it in a single step.
        let mut bypassed = 0.0;
        for i in 0..self.z.len() {
            if self.sea[i] && !self.ocean[i] && self.z[i] > self.sea_level {
                bypassed += self.z[i] - self.sea_level.max(self.before_creep[i]);
                self.z[i] = self.sea_level.max(self.before_creep[i]);
            }
        }
        let out = out + bypassed;
        let mut deposited = 0.0;
        for i in 0..self.z.len() {
            if !self.sea[i] || self.ocean[i] {
                continue;
            }
            let change = self.z[i] - self.before_creep[i];
            if change > 0.0 {
                self.cover.deposit(i, self.strat.sediment, change);
                deposited += change;
            } else if change < 0.0 {
                self.cover.erode(i, -change);
            }
        }
        self.marine_deposited = deposited * self.grid.dx * self.grid.dx / dt;
        out
    }

    /// Glaciers for this step (see [`crate::glacier`]): ice gathered and
    /// moved on the coarse ice grid, spread over the model's cells, its load
    /// on the bed shared out, and the bed worn by sliding. Rock the ice
    /// removes is carried to the snouts and handed to the rivers there.
    fn glaciers(&mut self, dt: f64) {
        self.glacial.fill(0.0);
        self.outwash.fill(0.0);
        self.ice.fill(0.0);
        self.ice_flux.fill(0.0);
        self.ice_stress.fill(0.0);
        self.sliding.fill(0.0);
        let Params {
            glaciers,
            balance_gradient,
            max_accumulation,
            sliding_fraction,
            glacial_erodibility,
            ..
        } = self.params;
        if !glaciers {
            self.ice_grid.clear();
            return;
        }
        let sheet = &mut self.ice_grid;
        sheet.gather(&self.z, &self.fixed, self.ela, balance_gradient, max_accumulation);
        sheet.spread(&self.z, &mut self.ice, &mut self.ice_flux, &mut self.ice_slope, &mut self.ice_coarse);
        sheet.stress(&self.grid, &self.ice, &self.ice_slope, &self.ice_coarse, &mut self.ice_stress);
        // Where the bed lies in a hollow, the level of its lip and the
        // distance to it along the water's path, from the outlets up.
        for k in 0..self.flow.stack.len() {
            let i = self.flow.stack[k] as usize;
            let r = self.flow.receiver[i] as usize;
            if r == i || self.flow.filled[i] - self.z[i] < HOLLOW {
                (self.lip[i], self.lip_distance[i]) = (self.z[i], 0.0);
            } else {
                (self.lip[i], self.lip_distance[i]) = (self.lip[r], self.lip_distance[r] + self.flow.dist[i]);
            }
        }
        // Weaker rock is worn faster, relative to the typical rock of the
        // map (the geometric mean of the rocks' erodibilities).
        let rocks: Vec<f64> = (0..self.strat.materials.len())
            .filter(|&m| m != self.strat.sediment as usize)
            .map(|m| self.strat.materials[m].erodibility.ln())
            .collect();
        let typical = (rocks.iter().sum::<f64>() / rocks.len().max(1) as f64).exp();
        for i in 0..self.z.len() {
            if self.ice[i] <= 0.0 || self.fixed[i] {
                continue;
            }
            // Ice in water deeper than it can stand in floats off its bed
            // and wears nothing: a fjord is cut only as deep as its glacier
            // stays grounded.
            if !glacier::grounded(self.ice[i], self.sea_level - self.z[i]) {
                continue;
            }
            let sliding = sliding_fraction * glacier::deformation_speed(self.ice_stress[i], self.ice_coarse[i]);
            self.sliding[i] = sliding;
            let relative = self.strat.materials[self.material[i] as usize].erodibility / typical;
            let climb = if self.lip_distance[i] > 0.0 { (self.lip[i] - self.z[i]) / self.lip_distance[i] } else { 0.0 };
            let limit = glacier::supercooling(climb, self.ice_slope[i]);
            let depth = dt * glacial_erodibility * self.texture[i] * relative * sliding * limit;
            if depth > 0.0 {
                self.z[i] -= depth;
                self.glacial[i] = depth;
                self.cover.erode(i, depth);
            }
        }
        self.ice_grid.carry(&self.glacial, &self.flow.area, &mut self.outwash);
    }

    /// River erosion and deposition (Davy & Lague 2009, in the implicit form
    /// of Yuan et al. 2019):
    ///
    /// ```text
    /// dz/dt = U - K (A/A0)^m S^n + G Qs / A
    /// ```
    ///
    /// where `Qs` is the sediment flux arriving from upstream, itself the sum
    /// of everything eroded up there minus everything laid back down. Where a
    /// cell's flow is shared between several lower neighbours, `S^n` is the
    /// flow-weighted mean over them and sediment is shared like the water.
    ///
    /// Each cell's new elevation depends on the cells below it (solved from
    /// the outlets upstream) and on the sediment coming down to it (summed
    /// from the headwaters downstream), so the two sweeps are repeated until
    /// the surface stops changing. With `G = 0` one sweep is exact and
    /// sediment leaves the model as soon as it is eroded.
    ///
    /// Returns the thickness of sediment, summed over cells, that left the
    /// map through outlets other than the sea; what reaches the sea is left
    /// in `marine_supply`.
    fn rivers(&mut self, dt: f64) -> f64 {
        let Params { m, n, k_scale, deposition, channel_area, .. } = self.params;
        let Params { erosion_threshold, flood_variability, discharge_exponent, .. } = self.params;
        if !self.law.matches(erosion_threshold, flood_variability, discharge_exponent) {
            self.law = FloodLaw::new(erosion_threshold, flood_variability, discharge_exponent);
        }
        let Grid { nx, dx, .. } = self.grid;
        let cell_area = dx * dx;
        let transport = deposition > 0.0;

        // Lay the cells out in drainage order, each with everything a sweep
        // needs, so the sweeps run through memory in sequence. Most cells
        // never cut through the top two units of their column in a step;
        // those units' rates and thicknesses are enough to tell, and to skip
        // the walk down the column.
        let count = self.flow.stack.len();
        for k in 0..count {
            self.position[self.flow.stack[k] as usize] = k as u32;
        }
        // Stream power, cell by cell. Above the channel head there is no
        // river: hillslope cells pass whatever reaches them straight down to
        // the channels.
        let (area, texture) = (&self.flow.area, &self.texture);
        self.power.par_iter_mut().enumerate().with_min_len(PAR_CELLS).for_each(|(i, power)| {
            *power = if area[i] >= channel_area {
                k_scale * texture[i] * maths::pow(area[i] / A0, m)
            } else {
                0.0
            };
        });
        // Where each cell's links will start in the solver's link list.
        self.first_drops.clear();
        let mut links = 0;
        for &i in &self.flow.stack {
            let i = i as usize;
            self.first_drops.push(links);
            if !self.sea[i] && !self.flow.outlet[i] && !self.base_level[i] {
                links += self.flow.links(i).len() as u32;
            }
        }
        self.first_drops.push(links);
        self.nodes.clear();
        self.nodes.resize(count, RiverNode::EMPTY);
        self.drops.clear();
        self.drops.resize(links as usize, Drop { to: 0, share: 0.0, pull: 0.0 });
        // The cells in pieces of the drainage order, each with its share of
        // the link list, on separate cores.
        let mut pieces = Vec::with_capacity(count.div_ceil(PAR_CELLS));
        let mut rest: &mut [Drop] = &mut self.drops;
        for (p, nodes) in self.nodes.chunks_mut(PAR_CELLS).enumerate() {
            let from = p * PAR_CELLS;
            let to = from + nodes.len();
            let (drops, tail) = std::mem::take(&mut rest)
                .split_at_mut((self.first_drops[to] - self.first_drops[from]) as usize);
            pieces.push((from, nodes, drops));
            rest = tail;
        }
        let first_drops = &self.first_drops;
        pieces.into_par_iter().for_each(|(from, nodes, drops)| {
            let first = first_drops[from];
            for k in from..from + nodes.len() {
                let i = self.flow.stack[k] as usize;
                let top = self.z[i];
                let channel = self.flow.area[i] >= channel_area;
                let mut node = RiverNode {
                    first_drop: first_drops[k],
                    drops: 0,
                    kind: NodeKind::Fixed,
                    top,
                    z: top,
                    // Sediment loads change slowly from one step to the next, so
                    // the last step's answer is a good first guess and saves
                    // most of the sweeps.
                    inflow: if transport { self.inflow[i] } else { 0.0 },
                    cap: 0.0,
                    rate: 0.0,
                    cap_below: 0.0,
                    rate_below: 0.0,
                    gain: 0.0,
                    source: self.outwash[i] + self.slid[i],
                    ceiling: f64::INFINITY,
                };
                if self.sea[i] {
                    node.kind = NodeKind::Sea;
                    node.cap = (self.sea_level - top).max(0.0);
                } else if !self.flow.outlet[i] && !self.base_level[i] {
                    for (d, link) in self.flow.links(i).iter().enumerate() {
                        drops[(first_drops[k] - first) as usize + d] = Drop {
                            to: self.position[link.to as usize],
                            share: link.weight,
                            pull: link.weight / slope_power(link.len, n),
                        };
                    }
                    node.drops = self.flow.links(i).len() as u8;
                    if self.flow.lake[i] {
                        node.kind = NodeKind::Lake;
                        node.cap = self.flow.filled[i] - top;
                    } else {
                        // The top two units of the column: beds first, then the
                        // bedrock layer at the rock surface and the one under it.
                        let beds = self.cover.beds(i);
                        let (x, y) = ((i % nx) as f64 * dx, (i / nx) as f64 * dx);
                        let rock_h = top - self.cover.total(i) - self.rock_uplift[i];
                        let intrusion = (self.intrusion[i] != NO_INTRUSION).then_some(self.intrusion[i]);
                        // Material and thickness of the bedrock unit beneath `h`.
                        let rock = |h: f64| {
                            let (material, base) = self.strat.unit_below(h, x, y, intrusion);
                            (material, h - base)
                        };
                        let (first, second) = match beds.len() {
                            0 => {
                                let upper = rock(rock_h);
                                let lower = if upper.1.is_finite() {
                                    rock(rock_h - upper.1)
                                } else {
                                    (upper.0, f64::INFINITY)
                                };
                                (upper, lower)
                            }
                            1 => ((beds[0].material, beds[0].thickness), rock(rock_h)),
                            len => (
                                (beds[len - 1].material, beds[len - 1].thickness),
                                (beds[len - 2].material, beds[len - 2].thickness),
                            ),
                        };
                        let rate = |material: u8| {
                            self.strat.materials[material as usize].erodibility * self.power[i]
                        };
                        node.kind = NodeKind::River;
                        (node.cap, node.rate) = (first.1, rate(first.0));
                        (node.cap_below, node.rate_below) = (second.1, rate(second.0));
                        // Where no rain falls at all a cell has no water to carry
                        // sediment; treat it as having a trickle so the share
                        // that settles stays finite.
                        let discharge = self.flow.area[i].max(MIN_RUNOFF * cell_area);
                        node.gain = if channel { deposition * cell_area / discharge } else { 0.0 };
                        if self.ice[i] > 0.0 {
                            // Under ice, meltwater carries sediment through but
                            // the river neither cuts nor builds: the ice does.
                            (node.rate, node.rate_below, node.gain) = (0.0, 0.0, 0.0);
                        }
                    }
                }
                nodes[k - from] = node;
            }
        });

        self.solver_passes = 0;
        for _ in 0..MAX_SEDIMENT_PASSES {
            self.solver_passes += 1;
            // Outlets upstream: each cell sees the new elevations of the
            // cells below it, and the sediment that reached it in the last
            // downstream sweep.
            for k in 0..count {
                if let Some(z) = self.settle(k, dt) {
                    self.nodes[k].z = z;
                }
            }
            // Headwaters downstream: pass each cell's net lowering, plus what
            // it received, down its links. By the time a cell is reached
            // everything upstream of it has been counted, so it is settled
            // again with its sediment supply now exact. Where most of the
            // supply settles (lakes, very dry ground) this is what lets a
            // long chain of cells be resolved in one pass rather than one
            // cell per pass.
            for node in &mut self.nodes {
                node.inflow = 0.0;
                node.ceiling = node.top;
            }
            let mut worst: f64 = 0.0;
            for k in (0..count).rev() {
                if transport {
                    if let Some(z) = self.settle(k, dt) {
                        worst = worst.max((z - self.nodes[k].z).abs());
                        self.nodes[k].z = z;
                    }
                }
                let node = self.nodes[k];
                let carried = node.inflow + node.source + node.top - node.z;
                for d in node.first_drop as usize..node.first_drop as usize + node.drops as usize {
                    let drop = self.drops[d];
                    let below = &mut self.nodes[drop.to as usize];
                    below.inflow += carried * drop.share;
                    below.ceiling = below.ceiling.max(node.level());
                }
            }
            // Done when the second look changed nothing that matters.
            if !transport || worst < SEDIMENT_TOLERANCE {
                break;
            }
        }
        // Record the outcome in the columns: net deposition becomes a bed of
        // sediment, net erosion comes off the top. Sediment arriving at the
        // sea is handed on; at any other outlet it leaves the map.
        // Summed in drainage order, so it is the same whatever the cores.
        let mut exported = 0.0;
        for node in &self.nodes {
            if node.kind == NodeKind::Fixed {
                exported += (node.inflow + node.source).max(0.0);
            }
        }
        let (nodes, position, base_level, sediment) = (&self.nodes, &self.position, &self.base_level, self.strat.sediment);
        self.z
            .par_iter_mut()
            .zip(self.inflow.par_iter_mut())
            .zip(self.sediment_flux.par_iter_mut().zip(self.marine_supply.par_iter_mut()))
            .zip(self.cover.columns())
            .enumerate()
            .with_min_len(PAR_CELLS)
            .for_each(|(i, (((z, inflow), (flux, supply)), mut column))| {
                let node = nodes[position[i] as usize];
                let lowering = node.top - node.z;
                *z = node.z;
                *inflow = node.inflow;
                *flux = (node.inflow + node.source + lowering).max(0.0) * cell_area / dt;
                *supply = if node.kind == NodeKind::Sea { (node.inflow + node.source).max(0.0) } else { 0.0 };
                if base_level[i] {
                    return;
                }
                if lowering < 0.0 {
                    column.deposit(sediment, -lowering);
                } else if lowering > 0.0 {
                    column.erode(lowering);
                }
            });
        exported
    }

    /// New surface for the cell at place `k` in the drainage order, given the
    /// present estimates of the cells below it and of the sediment reaching
    /// it. `None` for an outlet, which the rivers do not move.
    fn settle(&self, k: usize, dt: f64) -> Option<f64> {
        let n = self.params.n;
        let node = self.nodes[k];
        let arriving = node.inflow.max(0.0);
        match node.kind {
            NodeKind::Fixed | NodeKind::Sea => None,
            // A lake: no incision, and arriving sediment settles until the
            // lake is full.
            NodeKind::Lake => Some(node.top + arriving.min(node.cap)),
            // Yuan et al.'s update, rearranged: deposition raises the level
            // the river starts cutting from and slows the cut.
            NodeKind::River => {
                let mut below = [(0.0, 0.0); 8];
                let links = node.drops as usize;
                for (slot, drop) in
                    self.drops[node.first_drop as usize..][..links].iter().enumerate()
                {
                    below[slot] = (self.nodes[drop.to as usize].level(), drop.pull);
                }
                let below = &below[..links];
                let start = node.top + node.gain * arriving / (1.0 + node.gain);
                let time = dt / (1.0 + node.gain);
                let base = node.top - node.cap;
                let law = &self.law;
                let first = time_to_cut(start, base, node.rate, below, n, law, time);
                // The last estimate for this cell is a good first guess.
                let guess = node.z;
                // Sediment cannot heap the cell above the cells feeding it:
                // what would rise higher is carried on.
                let ceiling = node.ceiling;
                Some(if first >= time {
                    // The top unit outlasts the step.
                    solve_incision(start, node.rate, time, below, n, law, guess)
                } else if time_to_cut(
                    base,
                    base - node.cap_below,
                    node.rate_below,
                    below,
                    n,
                    law,
                    time - first,
                ) >= time - first
                {
                    // So does the one beneath it.
                    solve_incision(base, node.rate_below, time - first, below, n, law, guess)
                } else {
                    let i = self.flow.stack[k] as usize;
                    self.cut_column(i, node.top, start, below, time)
                }.min(ceiling))
            }
        }
    }

    /// New elevation of cell `i` after a river has cut for `time` years,
    /// starting from elevation `start`, toward the cells `below` (each given
    /// as its elevation and its link's pull). The cell's column has its top
    /// at `top`; `start` is higher when sediment arrived.
    ///
    /// The river works down through the column. For each bed or layer it asks
    /// how long the implicit scheme needs to reach the bed's base; if that is
    /// within the time left it moves on to what lies beneath, otherwise it
    /// spends the remaining time in this material.
    fn cut_column(&self, i: usize, top: f64, start: f64, below: &[(f64, f64)], time: f64) -> f64 {
        let n = self.params.n;
        let Grid { nx, dx, .. } = self.grid;
        let (x, y) = ((i % nx) as f64 * dx, (i / nx) as f64 * dx);
        let power = self.power[i];

        let beds = self.cover.beds(i);
        let mut bed = beds.len();
        let mut rock_h = top - self.cover.total(i) - self.rock_uplift[i];
        let intrusion = self.intrusion_at(i);
        let mut z = start;
        let mut bed_top = top;
        let mut time_left = time;
        for pass in 0..MAX_BED_PASSES {
            let (material, thickness) = if bed > 0 {
                (beds[bed - 1].material, beds[bed - 1].thickness)
            } else {
                let (material, base) = self.strat.unit_below(rock_h, x, y, intrusion);
                (material, rock_h - base)
            };
            let rate = self.strat.materials[material as usize].erodibility * power;
            let bed_base = bed_top - thickness;
            let needed = time_to_cut(z, bed_base, rate, below, n, &self.law, time_left);
            if needed >= time_left || pass + 1 == MAX_BED_PASSES {
                return solve_incision(z, rate, time_left, below, n, &self.law, z);
            }
            time_left -= needed;
            z = bed_base;
            bed_top = bed_base;
            if bed > 0 {
                bed -= 1;
            } else {
                rock_h -= thickness;
            }
        }
        z
    }

    /// Record which material is at the surface of each cell.
    fn update_surface(&mut self) {
        let rock = Rock::new(self.grid, &self.strat, &self.cover, &self.z, &self.rock_uplift, &self.intrusion);
        self.material.par_iter_mut().enumerate().with_min_len(PAR_CELLS).for_each(|(i, material)| {
            *material = rock.surface_material(i);
        });
    }

    /// Elevation of the bedrock surface in the rock frame, m. It can only
    /// fall: deposition adds cover, never bedrock.
    pub fn bedrock_height(&self, i: usize) -> f64 {
        self.z[i] - self.cover.total(i) - self.rock_uplift[i]
    }

    pub fn stats(&self) -> Stats {
        let n = self.z.len() as f64;
        let mut s = Stats {
            min_elevation: f64::INFINITY,
            max_elevation: f64::NEG_INFINITY,
            ..Stats::default()
        };
        let mut lakes = 0usize;
        for i in 0..self.z.len() {
            let z = self.z[i];
            s.min_elevation = s.min_elevation.min(z);
            s.max_elevation = s.max_elevation.max(z);
            s.mean_elevation += z / n;
            s.mean_erosion_rate += self.erosion_rate[i] / n;
            lakes += self.flow.lake[i] as usize;
            s.mean_cover += self.cover.total(i) / n;
        }
        s.lake_fraction = lakes as f64 / n;
        s.solver_passes = self.solver_passes;
        s.rain_min = self.precipitation.iter().copied().fold(f64::INFINITY, f64::min);
        s.rain_max = self.precipitation.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        s.rain_mean = self.precipitation.iter().sum::<f64>() / n;
        s.rebound_min = self.rebound.iter().copied().fold(f64::INFINITY, f64::min);
        s.rebound_max = self.rebound.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        s.lava_erupted = self.volcanism.as_ref().map_or(0.0, |v| v.erupted);
        s.sea_level = self.sea_level;
        s.ela = self.ela;
        s.sea_fraction = self.sea.iter().filter(|&&w| w).count() as f64 / n;
        s.ice_fraction = self.ice.iter().filter(|&&h| h > 0.0).count() as f64 / n;
        s.max_ice = self.ice.iter().copied().fold(0.0, f64::max);
        s.landslide_rate = self.slid.iter().sum::<f64>() / n / self.params.dt;
        s.marine_deposition = self.marine_deposited;
        s.sediment_export = self.sediment_export;
        s.erupting = self.lava_added > 0.0;
        s
    }
}

/// `x^n`, skipping the power function in the common linear case.
#[inline]
fn slope_power(x: f64, n: f64) -> f64 {
    if n == 1.0 {
        x
    } else {
        maths::pow(x, n)
    }
}

/// Erosion rate per unit of erodibility and stream power for a cell at
/// elevation `z` above the cells `below`: the flow-weighted mean of `slope^n`
/// over its downhill links. A neighbour at or above `z` contributes nothing.
#[inline]
fn pull(z: f64, below: &[(f64, f64)], n: f64) -> f64 {
    below.iter().map(|&(z_j, pull)| pull * slope_power((z - z_j).max(0.0), n)).sum()
}

/// Time the implicit update needs to lower a cell from `from` to `base`. This
/// is the update of `solve_incision` solved for time instead of elevation, so
/// cutting to a bed's base and then carrying on beneath it is consistent with
/// cutting in one go. Infinite if the cell cannot get there.
///
/// Only an upper bound on the erosion rate is needed to rule out cutting
/// through within `limit` years, and a threshold only ever slows cutting, so
/// the flood law is evaluated only when the bound without it falls short.
/// The result is exact whenever it is below `limit`.
#[inline]
fn time_to_cut(
    from: f64,
    base: f64,
    rate: f64,
    below: &[(f64, f64)],
    n: f64,
    law: &FloodLaw,
    limit: f64,
) -> f64 {
    let unchecked = rate * pull(base, below, n);
    if unchecked <= 0.0 || (from - base) >= unchecked * limit {
        return f64::INFINITY;
    }
    let (erosion, _) = law.rate(unchecked);
    if erosion > 0.0 {
        (from - base) / erosion
    } else {
        f64::INFINITY
    }
}

/// Solve the implicit river update
///
/// ```text
/// z + time * E(rate * sum_j pull_j * max(z - z_j, 0)^n) = start
/// ```
///
/// for the new elevation `z`, given the new elevations `z_j` of the cells
/// below. `E` is the flood law: the identity when there is no threshold. The
/// left side rises steadily with `z`, so the root is unique and lies between
/// the lowest neighbour and `start`. `guess` is where Newton's method starts
/// when the closed form does not apply.
fn solve_incision(
    start: f64,
    rate: f64,
    time: f64,
    below: &[(f64, f64)],
    n: f64,
    law: &FloodLaw,
    guess: f64,
) -> f64 {
    let rate_time = rate * time;
    if rate_time <= 0.0 {
        return start;
    }
    if n == 1.0 && law.is_none() {
        // Piecewise linear. Take the neighbours from the lowest up; each one
        // that is still below the current answer joins in and pulls the
        // answer down toward it, never past it.
        let mut sorted = [(0.0, 0.0); 8];
        let sorted = &mut sorted[..below.len()];
        sorted.copy_from_slice(below);
        sorted.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let (mut numerator, mut denominator, mut z) = (start, 1.0, start);
        for &(z_j, pull) in sorted.iter() {
            if z_j >= z {
                break;
            }
            numerator += rate_time * pull * z_j;
            denominator += rate_time * pull;
            z = numerator / denominator;
        }
        return z;
    }

    let lowest = below.iter().map(|b| b.0).fold(f64::INFINITY, f64::min);
    if lowest >= start {
        // An adverse slope: nothing is eroded.
        return start;
    }
    // Newton's method from the guess, kept within a bracket that shrinks as
    // it goes. The left side is monotonic in `z`, so the root is unique;
    // when it is convex (rivers, `n >= 1`) Newton approaches from above,
    // when concave (ice, slope exponent 0.6) from below, and bisection is
    // only a guard against rounding.
    let (mut lo, mut hi) = (lowest, start);
    let mut z = if guess > lowest && guess <= start { guess } else { start };
    for _ in 0..60 {
        let (erosion, steepness) = law.rate(rate * pull(z, below, n));
        if z == start && erosion <= 0.0 {
            return start;
        }
        let f = z - start + time * erosion;
        if f > 0.0 {
            hi = z;
        } else {
            lo = z;
        }
        let slope: f64 = below
            .iter()
            .filter(|b| b.0 < z)
            .map(|&(z_j, pull)| if n == 1.0 { pull } else { pull * n * maths::pow(z - z_j, n - 1.0) })
            .sum();
        let step = f / (1.0 + time * steepness * rate * slope);
        if step.abs() < 1.0e-10 {
            // Converged. A step this small may not even change `z` in
            // floating point, which is why it is tested before the bracket.
            return (z - step).clamp(lo, hi);
        }
        let mut next = z - step;
        if !(next > lo && next < hi) {
            next = 0.5 * (lo + hi);
        }
        if hi - lo < 1.0e-10 {
            return next;
        }
        z = next;
    }
    z
}

/// Linear hillslope diffusion whose diffusivity varies from cell to cell:
/// `diffusivity` times each cell's `factor`, a link between two cells
/// taking the mean of theirs, so what one cell loses its neighbour gains.
/// Explicit with sub-steps for stability. Grid edges are no-flux;
/// base-level cells are held fixed.
#[allow(clippy::too_many_arguments)]
pub fn diffuse_varying(
    grid: &Grid,
    z: &mut [f64],
    fixed: &[bool],
    diffusivity: f64,
    factor: &[f64],
    dt: f64,
    scratch: &mut [f64],
) {
    let highest = factor.iter().cloned().fold(0.0, f64::max);
    if diffusivity <= 0.0 || highest <= 0.0 {
        return;
    }
    let (nx, ny) = (grid.nx, grid.ny);
    let total = diffusivity * highest * dt / (grid.dx * grid.dx);
    let substeps = (total / 0.2).ceil().max(1.0);
    let r = diffusivity * dt / (grid.dx * grid.dx) / substeps;
    for _ in 0..substeps as usize {
        scratch.copy_from_slice(z);
        let scratch = &*scratch;
        // Each cell's new height depends only on the old ones: rows can be
        // done on separate cores.
        z.par_chunks_mut(nx).enumerate().with_min_len(PAR_CELLS / nx.max(1)).for_each(|(y, z)| {
            let row = y * nx;
            for x in 0..nx {
                let i = row + x;
                if fixed[i] {
                    continue;
                }
                let c = scratch[i];
                let mut change = 0.0;
                let neighbours = [
                    (x > 0).then(|| i - 1),
                    (x + 1 < nx).then(|| i + 1),
                    (y > 0).then(|| i - nx),
                    (y + 1 < ny).then(|| i + nx),
                ];
                for j in neighbours.into_iter().flatten() {
                    change += 0.5 * (factor[i] + factor[j]) * (scratch[j] - c);
                }
                z[x] = c + r * change;
            }
        });
    }
}

/// Linear hillslope diffusion, explicit with sub-steps for stability. Grid
/// edges are no-flux; base-level cells are held fixed.
pub fn diffuse(
    grid: &Grid,
    z: &mut [f64],
    fixed: &[bool],
    diffusivity: f64,
    dt: f64,
    scratch: &mut [f64],
) {
    if diffusivity <= 0.0 {
        return;
    }
    let (nx, ny) = (grid.nx, grid.ny);
    let total = diffusivity * dt / (grid.dx * grid.dx);
    let substeps = (total / 0.2).ceil().max(1.0);
    let r = total / substeps;
    for _ in 0..substeps as usize {
        scratch.copy_from_slice(z);
        for y in 0..ny {
            let row = y * nx;
            let up = if y > 0 { row - nx } else { row };
            let down = if y + 1 < ny { row + nx } else { row };
            for x in 0..nx {
                let i = row + x;
                if fixed[i] {
                    continue;
                }
                let c = scratch[i];
                let w = scratch[if x > 0 { i - 1 } else { i }];
                let e = scratch[if x + 1 < nx { i + 1 } else { i }];
                z[i] = c + r * (w + e + scratch[up + x] + scratch[down + x] - 4.0 * c);
            }
        }
    }
}
