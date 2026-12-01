//! Interactive viewer for the landscape evolution model.
//!
//! ```text
//! cargo run --release -p terra-view [-- escarpment|lava|belt|block]
//! cargo run --release -p terra-view -- --capture out/view.png escarpment 1000 256
//! ```

mod sim;
mod terrain;

use egui_wgpu::wgpu;
use sim::{Command, LayerInfo, Sim, Snapshot};
use std::num::NonZeroU32;
use std::sync::Arc;
use terra_core::{Params, Scenario, Stats};
use terrain::{Camera, ColorMode, Terrain, View};
use winit::application::ApplicationHandler;
use winit::event::WindowEvent;
use winit::event_loop::{ActiveEventLoop, EventLoop};
use winit::window::{Window, WindowId};

const GRID_SIZES: [usize; 3] = [128, 256, 512];

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().map(String::as_str) == Some("--capture") {
        capture(&args[1..]);
        return;
    }
    let scenario = args.first().map_or(Scenario::Escarpment, |name| parse_scenario(name));
    let event_loop = EventLoop::new().expect("create event loop");
    event_loop.run_app(&mut App { scenario, gfx: None }).expect("run event loop");
}

fn parse_scenario(name: &str) -> Scenario {
    match name {
        "escarpment" => Scenario::Escarpment,
        "lava" => Scenario::LavaPlateau,
        "margin" => Scenario::BasaltToEscarpment,
        "belt" => Scenario::MountainBelt,
        "ice" => Scenario::GlaciatedRange,
        "block" => Scenario::UpliftingBlock,
        "old" => Scenario::OldRange,
        other => panic!("unknown scenario {other:?}: use escarpment, lava, margin, belt, ice, block or old"),
    }
}

/// A sensible end point for each scenario's story, in Myr.
fn default_stop(scenario: Scenario) -> f64 {
    match scenario {
        Scenario::Escarpment => 150.0,
        Scenario::LavaPlateau => 40.0,
        Scenario::BasaltToEscarpment | Scenario::DrakensbergMargin => 183.0,
        Scenario::OldRange => 330.0,
        Scenario::MountainBelt => 30.0,
        Scenario::GlaciatedRange => 10.0,
        Scenario::UpliftingBlock => 20.0,
    }
}

/// What the control panel shows and edits.
struct Panel {
    scenario: Scenario,
    size: usize,
    seed: u64,
    stop_at_myr: f64,

    // Mirrors of simulation state, refreshed from snapshots.
    generation: Option<u64>,
    params: Params,
    layers: Vec<LayerInfo>,
    time: f64,
    running: bool,
    stats: Stats,
    step_ms: f32,
    extent_km: f32,
    volcanic: bool,

    view: View,
    camera: Camera,
    viewport_px: (u32, u32),
    texture: Option<egui::TextureId>,
}

impl Panel {
    fn new(scenario: Scenario, size: usize) -> Self {
        Self {
            scenario,
            size,
            seed: 1,
            stop_at_myr: default_stop(scenario),
            generation: None,
            params: Params::default(),
            layers: Vec::new(),
            time: 0.0,
            running: false,
            stats: Stats::default(),
            step_ms: 0.0,
            extent_km: 100.0,
            volcanic: false,
            view: View::default(),
            camera: Camera::framing(100.0),
            viewport_px: (1, 1),
            texture: None,
        }
    }

    fn absorb(&mut self, snapshot: &Snapshot) {
        self.time = snapshot.time;
        self.running = snapshot.running;
        self.stats = snapshot.stats;
        self.step_ms = snapshot.step_ms;
        self.volcanic = snapshot.volcanic;
        self.extent_km = (snapshot.nx as f64 * snapshot.dx / 1000.0) as f32;
        if self.generation != Some(snapshot.generation) {
            // A freshly built model: adopt its parameters and reframe.
            self.generation = Some(snapshot.generation);
            self.params = snapshot.params.clone();
            self.layers = snapshot.layers.clone();
            self.camera = Camera::framing(self.extent_km);
        }
    }

    fn reset(&mut self, sim: &Sim) {
        sim.send(Command::Reset { scenario: self.scenario, size: self.size, seed: self.seed });
        sim.send(Command::StopAt(self.stop_at_myr * 1.0e6));
    }

    fn ui(&mut self, ui: &mut egui::Ui, sim: &Sim) {
        egui::Panel::left("controls").default_size(330.0).show(ui, |ui| {
            egui::ScrollArea::vertical().show(ui, |ui| self.controls(ui, sim));
        });
        egui::CentralPanel::default().frame(egui::Frame::NONE).show(ui, |ui| self.viewport(ui));
    }

    fn controls(&mut self, ui: &mut egui::Ui, sim: &Sim) {
        ui.add_space(6.0);
        ui.heading("Landscape evolution");
        ui.add_space(6.0);

        let before = self.scenario;
        egui::ComboBox::from_id_salt("scenario")
            .width(ui.available_width() - 8.0)
            .selected_text(self.scenario.name())
            .show_ui(ui, |ui| {
                for scenario in Scenario::ALL {
                    ui.selectable_value(&mut self.scenario, scenario, scenario.name());
                }
            });
        if self.scenario != before {
            self.stop_at_myr = default_stop(self.scenario);
            self.reset(sim);
        }
        ui.label(egui::RichText::new(self.scenario.description()).small().weak());

        ui.horizontal(|ui| {
            ui.label("Grid");
            egui::ComboBox::from_id_salt("grid")
                .selected_text(format!("{0} x {0}", self.size))
                .show_ui(ui, |ui| {
                    for size in GRID_SIZES {
                        ui.selectable_value(&mut self.size, size, format!("{size} x {size}"));
                    }
                });
            ui.label("Seed");
            ui.add(egui::DragValue::new(&mut self.seed));
        });
        if ui.button("Rebuild from the start").clicked() {
            self.reset(sim);
        }

        ui.separator();
        ui.label(egui::RichText::new(format!("{:.2} Myr", self.time / 1.0e6)).size(26.0).strong());
        ui.horizontal(|ui| {
            let label = if self.running { "Pause" } else { "Run" };
            if ui.button(label).clicked() {
                sim.send(Command::Run(!self.running));
            }
            if ui.add_enabled(!self.running, egui::Button::new("Step")).clicked() {
                sim.send(Command::Step);
            }
            ui.label("Stop at");
            let stop = egui::DragValue::new(&mut self.stop_at_myr)
                .range(0.0..=5000.0)
                .speed(1.0)
                .suffix(" Myr");
            if ui.add(stop).changed() {
                sim.send(Command::StopAt(self.stop_at_myr * 1.0e6));
            }
        });
        if self.step_ms > 0.0 {
            let rate = self.params.dt / 1.0e6 / (self.step_ms as f64 / 1000.0);
            ui.label(
                egui::RichText::new(format!(
                    "{:.1} ms per step, up to {:.1} Myr per second",
                    self.step_ms, rate
                ))
                .small()
                .weak(),
            );
        }

        ui.separator();
        ui.strong("Processes");
        let mut changed = false;
        let p = &mut self.params;

        let mut dt_kyr = p.dt / 1000.0;
        changed |= slider(ui, &mut dt_kyr, 1.0..=200.0, true, "Time step (kyr)");
        p.dt = dt_kyr * 1000.0;

        let mut uplift_mm = p.uplift_rate * 1000.0;
        changed |= slider(ui, &mut uplift_mm, 0.0..=2.0, false, "Uplift (mm/yr)");
        p.uplift_rate = uplift_mm / 1000.0;
        if p.uplift_rate > 0.0 {
            let mut stops = p.uplift_end.is_finite();
            if ui.checkbox(&mut stops, "Uplift stops").changed() {
                p.uplift_end = if stops { self.time.max(p.dt) } else { f64::INFINITY };
                changed = true;
            }
            if stops {
                let mut end = p.uplift_end / 1.0e6;
                changed |= slider(ui, &mut end, 0.0..=400.0, false, "Uplift stops at (Myr)");
                p.uplift_end = end * 1.0e6;
            }
        }

        changed |= slider(ui, &mut p.k_scale, 0.1..=10.0, true, "Erodibility x");
        changed |= slider(ui, &mut p.runoff, 0.1..=10.0, true, "Runoff x");
        changed |= slider(ui, &mut p.deposition, 0.0..=3.0, false, "River deposition G");
        changed |= ui.checkbox(&mut p.multiple_flow, "Split flow between downhill neighbours").changed();
        if p.multiple_flow {
            changed |= slider(ui, &mut p.flow_exponent, 0.5..=6.0, false, "Flow concentration");
        }
        if self.volcanic {
            changed |= slider(ui, &mut p.eruption_scale, 0.0..=3.0, false, "Eruption rate x");
        }
        let mut threshold = p.erosion_threshold * 1.0e6;
        changed |= slider(ui, &mut threshold, 0.0..=100.0, false, "Erosion threshold (m/Myr)");
        p.erosion_threshold = threshold / 1.0e6;
        if p.erosion_threshold > 0.0 {
            changed |= slider(ui, &mut p.flood_variability, 0.2..=5.0, true, "Flood steadiness k");
            changed |= slider(ui, &mut p.discharge_exponent, 0.5..=1.5, false, "Flood exponent");
        }
        changed |= slider(ui, &mut p.precipitation, 0.1..=3.0, false, "Rainfall (m/yr)");
        changed |= ui.checkbox(&mut p.orographic, "Mountains shape the rain").changed();
        if p.orographic {
            changed |= slider(ui, &mut p.wind_from, 0.0..=360.0, false, "Wind from (deg)");
            changed |= slider(ui, &mut p.wind_speed, 2.0..=25.0, false, "Wind speed (m/s)");
            let mut percent = p.storm_fraction * 100.0;
            changed |= slider(ui, &mut percent, 0.0..=20.0, false, "Storm time (%)");
            p.storm_fraction = percent / 100.0;
        }
        changed |= slider(ui, &mut p.isostasy, 0.0..=1.0, false, "Isostatic rebound");
        let mut rigid = p.elastic_thickness.is_infinite();
        if ui.checkbox(&mut rigid, "Rigid plate (rises and sinks as one)").changed() {
            p.elastic_thickness = if rigid { f64::INFINITY } else { 25_000.0 };
            changed = true;
        }
        if !rigid {
            let mut km = p.elastic_thickness / 1000.0;
            changed |= slider(ui, &mut km, 0.0..=100.0, false, "Plate thickness (km)");
            p.elastic_thickness = km * 1000.0;
        }
        let mut inland = p.inland_lowering * 1.0e6;
        changed |= slider(ui, &mut inland, 0.0..=20.0, false, "Interior lowering (m/Myr)");
        p.inland_lowering = inland / 1.0e6;
        changed |= slider(ui, &mut p.inland_burst, 0.0..=3000.0, false, "Interior burst (m)");
        if p.inland_burst != 0.0 {
            let (mut from, mut to) = (p.inland_burst_start / 1.0e6, p.inland_burst_end / 1.0e6);
            changed |= slider(ui, &mut from, 0.0..=300.0, false, "Interior burst from (Myr)");
            changed |= slider(ui, &mut to, 0.0..=300.0, false, "Interior burst to (Myr)");
            p.inland_burst_start = from * 1.0e6;
            p.inland_burst_end = to.max(from + 0.1) * 1.0e6;
        }
        ui.label(format!("Interior lowering now: {:.0} m/Myr", p.inland_rate(self.time, p.dt) * 1.0e6));
        changed |= slider(ui, &mut p.dynamic_uplift, -2000.0..=3000.0, false, "Mantle uplift (m)");
        if p.dynamic_uplift != 0.0 {
            let (mut from, mut to) = (p.dynamic_start / 1.0e6, p.dynamic_end / 1.0e6);
            changed |= slider(ui, &mut from, 0.0..=300.0, false, "Mantle uplift from (Myr)");
            changed |= slider(ui, &mut to, 0.0..=300.0, false, "Mantle uplift to (Myr)");
            p.dynamic_start = from * 1.0e6;
            p.dynamic_end = to.max(from + 0.1) * 1.0e6;
        }
        changed |= slider(ui, &mut p.diffusivity, 0.001..=1.0, true, "Hillslope creep (m2/yr)");
        changed |= slider(ui, &mut p.m, 0.3..=0.7, false, "Area exponent m");
        changed |= slider(ui, &mut p.n, 0.7..=2.0, false, "Slope exponent n");

        egui::CollapsingHeader::new("Hillslopes and rock").id_salt("hillslopes").show(ui, |ui| {
            let mut km2 = p.channel_area / 1.0e6;
            changed |= slider(ui, &mut km2, 0.0..=3.0, false, "Channel head area (km2)");
            p.channel_area = km2 * 1.0e6;
            let mut landslides = p.critical_slope.is_finite();
            if ui.checkbox(&mut landslides, "Landslides").changed() {
                p.critical_slope = if landslides { 0.65 } else { f64::INFINITY };
                changed = true;
            }
            if landslides {
                let mut degrees = p.critical_slope.atan().to_degrees();
                changed |= slider(ui, &mut degrees, 10.0..=60.0, false, "Landslide angle (deg)");
                p.critical_slope = degrees.to_radians().tan();
            }
            changed |= slider(ui, &mut p.texture_strength, 0.0..=1.5, false, "Rock texture");
            if p.texture_strength > 0.0 {
                let mut km = p.texture_scale / 1000.0;
                changed |= slider(ui, &mut km, 0.5..=20.0, true, "Texture scale (km)");
                p.texture_scale = km * 1000.0;
            }
        });
        egui::CollapsingHeader::new("Sea level and ice").id_salt("sea-ice").show(ui, |ui| {
            changed |= slider(ui, &mut p.sea_level, -200.0..=300.0, false, "Sea level (m)");
            let mut spreading = p.marine_diffusivity > 0.0;
            if ui.checkbox(&mut spreading, "Sediment spreads offshore").changed() {
                p.marine_diffusivity = if spreading { 300.0 } else { 0.0 };
                changed = true;
            }
            if spreading {
                changed |= slider(ui, &mut p.marine_diffusivity, 10.0..=3000.0, true, "Offshore spreading (m2/yr)");
                let mut deep_too = p.wave_depth.is_infinite();
                if ui.checkbox(&mut deep_too, "Spreads as fast at any depth").changed() {
                    p.wave_depth = if deep_too { f64::INFINITY } else { 100.0 };
                    changed = true;
                }
                if !deep_too {
                    changed |= slider(ui, &mut p.wave_depth, 10.0..=500.0, true, "Wave depth (m)");
                }
            }
            changed |= slider(ui, &mut p.ocean_depth, 0.0..=3000.0, false, "Ocean edge depth (m)");
            changed |= slider(ui, &mut p.highstand, 0.0..=300.0, false, "Highstand (m)");
            if p.highstand > 0.0 {
                let mut peak = p.highstand_time / 1.0e6;
                changed |= slider(ui, &mut peak, 0.0..=300.0, false, "Highstand peak (Myr)");
                p.highstand_time = peak * 1.0e6;
                let mut width = p.highstand_width / 1.0e6;
                changed |= slider(ui, &mut width, 1.0..=100.0, true, "Highstand spread (Myr)");
                p.highstand_width = width * 1.0e6;
            }
            ui.add_space(4.0);
            ui.label(egui::RichText::new("Ice-age cycles").small().weak());
            changed |= slider(ui, &mut p.cycle_sea_fall, 0.0..=200.0, false, "Sea falls by (m)");
            changed |= slider(ui, &mut p.cycle_ela_fall, 0.0..=1500.0, false, "Snowline falls by (m)");
            let mut period = p.cycle_period / 1000.0;
            changed |= slider(ui, &mut period, 20.0..=400.0, true, "Cycle length (kyr)");
            p.cycle_period = period * 1000.0;
            let mut from = p.cycles_from / 1.0e6;
            changed |= slider(ui, &mut from, 0.0..=300.0, false, "Cycles begin (Myr)");
            p.cycles_from = from * 1.0e6;
            if (p.cycle_sea_fall > 0.0 || p.cycle_ela_fall > 0.0) && p.dt > 0.1 * p.cycle_period {
                ui.label(
                    egui::RichText::new(
                        "The time step is too long to follow the cycles; each step sees \
                         their average. Shorten it below a tenth of a cycle to see them.",
                    )
                    .small()
                    .weak(),
                );
            }
            ui.add_space(4.0);
            changed |= ui.checkbox(&mut p.glaciers, "Glaciers").changed();
            if p.glaciers {
                changed |= slider(ui, &mut p.ela, 0.0..=5000.0, false, "Snowline (m)");
                let mut gradient = p.balance_gradient * 1000.0;
                changed |= slider(ui, &mut gradient, 1.0..=15.0, false, "Balance gradient (mm/yr per m)");
                p.balance_gradient = gradient / 1000.0;
                changed |= slider(ui, &mut p.max_accumulation, 0.2..=5.0, true, "Most snowfall (m/yr)");
                changed |= slider(ui, &mut p.sliding_fraction, 0.0..=10.0, false, "Sliding (x deformation)");
                let mut k = p.glacial_erodibility * 1.0e4;
                changed |= slider(ui, &mut k, 0.1..=10.0, true, "Glacial erodibility (x1e-4)");
                p.glacial_erodibility = k / 1.0e4;
            }
        });
        if changed {
            sim.send(Command::Params(self.params.clone()));
        }

        ui.separator();
        ui.strong("Materials");
        ui.label(egui::RichText::new("Erodibility in mm/yr at 1 km2 and unit slope").small().weak());
        let mut layers_changed = false;
        for layer in &mut self.layers {
            ui.horizontal(|ui| {
                let (rect, _) =
                    ui.allocate_exact_size(egui::vec2(14.0, 14.0), egui::Sense::hover());
                let c = layer.color.map(|v| (v.clamp(0.0, 1.0).powf(1.0 / 2.2) * 255.0) as u8);
                ui.painter().rect_filled(rect, 2.0, egui::Color32::from_rgb(c[0], c[1], c[2]));
                let mut k_mm = layer.erodibility * 1000.0;
                let drag = egui::DragValue::new(&mut k_mm).range(0.01..=50.0).speed(0.01);
                if ui.add(drag).changed() {
                    layer.erodibility = k_mm / 1000.0;
                    layers_changed = true;
                }
                ui.label(&layer.name);
            });
        }
        if layers_changed {
            sim.send(Command::Erodibility(self.layers.iter().map(|l| l.erodibility).collect()));
        }

        ui.separator();
        ui.strong("View");
        ui.horizontal(|ui| {
            ui.label("Colour");
            egui::ComboBox::from_id_salt("colour")
                .selected_text(self.view.color_mode.label())
                .show_ui(ui, |ui| {
                    for mode in ColorMode::ALL {
                        ui.selectable_value(&mut self.view.color_mode, mode, mode.label());
                    }
                });
            ui.checkbox(&mut self.view.rivers, "Rivers");
        });
        ui.add(
            egui::Slider::new(&mut self.view.exaggeration, 1.0..=30.0)
                .text("Vertical exaggeration"),
        );
        if ui.button("Reset camera").clicked() {
            self.camera = Camera::framing(self.extent_km);
        }
        ui.label(
            egui::RichText::new("Drag to orbit, right-drag to pan, scroll to zoom").small().weak(),
        );

        ui.separator();
        ui.strong("Now");
        let s = &self.stats;
        egui::Grid::new("stats").num_columns(2).show(ui, |ui| {
            ui.label("Elevation");
            ui.label(format!(
                "{:.0} to {:.0} m, mean {:.0} m",
                s.min_elevation, s.max_elevation, s.mean_elevation
            ));
            ui.end_row();
            ui.label("Mean erosion");
            ui.label(format!("{:.1} m/Myr", s.mean_erosion_rate * 1.0e6));
            ui.end_row();
            ui.label("Rainfall");
            ui.label(format!(
                "{:.2} to {:.2} m/yr, mean {:.2}",
                s.rain_min, s.rain_max, s.rain_mean
            ));
            ui.end_row();
            ui.label("Sea level");
            ui.label(format!("{:+.0} m, {:.1} % of the map", s.sea_level, s.sea_fraction * 100.0));
            ui.end_row();
            if s.marine_deposition > 0.0 {
                ui.label("Offshore deposits");
                ui.label(format!("{:.2} km3/Myr", s.marine_deposition * 1.0e-3));
                ui.end_row();
            }
            if self.params.glaciers {
                ui.label("Ice");
                ui.label(format!(
                    "{:.1} % of the map, up to {:.0} m thick; snowline {:.0} m",
                    s.ice_fraction * 100.0,
                    s.max_ice,
                    s.ela
                ));
                ui.end_row();
            }
            if self.params.critical_slope.is_finite() {
                ui.label("Landslides");
                ui.label(format!("{:.1} m/Myr on average", s.landslide_rate * 1.0e6));
                ui.end_row();
            }
            ui.label("Plate motion");
            ui.label(format!(
                "{:+.1} to {:+.1} m/Myr",
                s.rebound_min * 1.0e6,
                s.rebound_max * 1.0e6
            ));
            ui.end_row();
            ui.label("Sediment cover");
            ui.label(format!("{:.2} m on average", s.mean_cover));
            ui.end_row();
            if self.volcanic {
                ui.label("Lava erupted");
                let state = if s.erupting { ", erupting" } else { "" };
                ui.label(format!("{:.0} km3{state}", s.lava_erupted * 1.0e-9));
                ui.end_row();
            }
            ui.label("Sediment out");
            ui.label(format!("{:.1} km3/Myr", s.sediment_export * 1.0e-3));
            ui.end_row();
            ui.label("Lakes");
            ui.label(format!("{:.1} % of cells", s.lake_fraction * 100.0));
            ui.end_row();
            ui.label("Extent");
            ui.label(format!("{0:.0} x {0:.0} km", self.extent_km));
            ui.end_row();
        });
        ui.add_space(8.0);
    }

    fn viewport(&mut self, ui: &mut egui::Ui) {
        let (rect, response) =
            ui.allocate_exact_size(ui.available_size(), egui::Sense::click_and_drag());
        let scale = ui.ctx().pixels_per_point();
        self.viewport_px =
            ((rect.width() * scale).round() as u32, (rect.height() * scale).round() as u32);
        if let Some(texture) = self.texture {
            let uv = egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0));
            ui.painter().image(texture, rect, uv, egui::Color32::WHITE);
        }

        let drag = response.drag_delta();
        if response.dragged_by(egui::PointerButton::Primary) {
            self.camera.orbit(drag.x, drag.y);
        }
        if response.dragged_by(egui::PointerButton::Secondary)
            || response.dragged_by(egui::PointerButton::Middle)
        {
            self.camera.pan(drag.x, drag.y);
        }
        if response.hovered() {
            let scroll = ui.input(|i| i.smooth_scroll_delta.y);
            if scroll != 0.0 {
                self.camera.zoom(scroll);
            }
        }
    }
}

fn slider(
    ui: &mut egui::Ui,
    value: &mut f64,
    range: std::ops::RangeInclusive<f64>,
    logarithmic: bool,
    label: &str,
) -> bool {
    ui.add(egui::Slider::new(value, range).logarithmic(logarithmic).text(label)).changed()
}

struct Gfx {
    window: Arc<Window>,
    ctx: egui::Context,
    input: egui_winit::State,
    painter: egui_wgpu::winit::Painter,
    terrain: Terrain,
    sim: Sim,
    panel: Panel,
}

impl Gfx {
    fn new(event_loop: &ActiveEventLoop, scenario: Scenario) -> Self {
        let attributes = Window::default_attributes()
            .with_title("Landscape evolution")
            .with_inner_size(winit::dpi::LogicalSize::new(1400.0, 880.0));
        let window = Arc::new(event_loop.create_window(attributes).expect("create window"));

        let ctx = egui::Context::default();
        let redraw = Arc::clone(&window);
        ctx.set_request_repaint_callback(move |_| redraw.request_redraw());

        let mut painter = pollster::block_on(egui_wgpu::winit::Painter::new(
            ctx.clone(),
            egui_wgpu::WgpuConfiguration::default(),
            false,
            egui_wgpu::RendererOptions::default(),
        ));
        pollster::block_on(painter.set_window(egui::ViewportId::ROOT, Some(Arc::clone(&window))))
            .expect("attach renderer to window");
        let render_state = painter.render_state().expect("renderer initialised");

        let input = egui_winit::State::new(
            ctx.clone(),
            egui::ViewportId::ROOT,
            &window,
            Some(window.scale_factor() as f32),
            window.theme(),
            painter.max_texture_side(),
        );

        let panel = Panel::new(scenario, 256);
        let wake = ctx.clone();
        let sim = Sim::spawn(panel.scenario, panel.size, panel.seed, move || wake.request_repaint());
        sim.send(Command::StopAt(panel.stop_at_myr * 1.0e6));

        Self {
            terrain: Terrain::new(&render_state.device),
            window,
            ctx,
            input,
            painter,
            sim,
            panel,
        }
    }

    fn redraw(&mut self) {
        let Some(render_state) = self.painter.render_state() else { return };
        let (device, queue) = (&render_state.device, &render_state.queue);

        if let Some(snapshot) = self.sim.take() {
            self.terrain.upload(device, queue, &snapshot);
            self.panel.absorb(&snapshot);
        }

        let raw_input = self.input.take_egui_input(&self.window);
        let (panel, sim) = (&mut self.panel, &self.sim);
        let mut output = self.ctx.run_ui(raw_input, |ui| panel.ui(ui, sim));
        self.input.handle_platform_output(&self.window, output.platform_output);

        // Draw the terrain at the size the UI just laid out for it.
        let (width, height) = self.panel.viewport_px;
        if self.terrain.resize(device, width, height) {
            let view = self.terrain.target_view().expect("target exists after resize");
            let mut renderer = render_state.renderer.write();
            let filter = wgpu::FilterMode::Linear;
            match self.panel.texture {
                Some(id) => renderer.update_egui_texture_from_wgpu_texture(device, view, filter, id),
                None => {
                    self.panel.texture = Some(renderer.register_native_texture(device, view, filter));
                }
            }
            // The image was laid out before the target existed at this size.
            self.ctx.request_repaint();
        }
        self.terrain.draw(device, queue, &self.panel.camera, &self.panel.view);

        let primitives = self.ctx.tessellate(output.shapes, output.pixels_per_point);
        self.painter.paint_and_update_textures(
            egui::ViewportId::ROOT,
            output.pixels_per_point,
            [0.0, 0.0, 0.0, 1.0],
            &primitives,
            &mut output.textures_delta,
            Vec::new(),
            &self.window,
        );
    }
}

struct App {
    /// Scenario to open with.
    scenario: Scenario,
    gfx: Option<Gfx>,
}

impl ApplicationHandler for App {
    fn resumed(&mut self, event_loop: &ActiveEventLoop) {
        if self.gfx.is_none() {
            self.gfx = Some(Gfx::new(event_loop, self.scenario));
        }
    }

    fn window_event(&mut self, event_loop: &ActiveEventLoop, _id: WindowId, event: WindowEvent) {
        let Some(gfx) = &mut self.gfx else { return };
        // A redraw must not ask for another one, or the window never idles.
        let is_redraw = matches!(event, WindowEvent::RedrawRequested);
        if gfx.input.on_window_event(&gfx.window, &event).repaint && !is_redraw {
            gfx.window.request_redraw();
        }
        match event {
            WindowEvent::CloseRequested => event_loop.exit(),
            WindowEvent::Resized(size) => {
                if let (Some(w), Some(h)) = (NonZeroU32::new(size.width), NonZeroU32::new(size.height))
                {
                    gfx.painter.on_window_resized(egui::ViewportId::ROOT, w, h);
                }
            }
            WindowEvent::RedrawRequested => {
                let size = gfx.window.inner_size();
                if size.width > 0 && size.height > 0 {
                    gfx.redraw();
                }
            }
            _ => {}
        }
    }
}

/// Run a scenario without a window and save one rendered frame.
///
/// Arguments: `<png path> [escarpment|lava|belt|block] [steps] [grid size]
/// [rock|elevation|erosion|rain|deposits|plate] [vertical exaggeration]`.
fn capture(args: &[String]) {
    let path = args.first().expect("usage: --capture <png> [scenario] [steps] [size]");
    let scenario = parse_scenario(args.get(1).map(String::as_str).unwrap_or("escarpment"));
    let steps: usize = args.get(2).map_or(1000, |s| s.parse().expect("steps"));
    let size: usize = args.get(3).map_or(256, |s| s.parse().expect("size"));

    let mut model = scenario.build(size, size, 1);
    for _ in 0..steps {
        model.step();
    }
    let snapshot = Snapshot::capture(&model, 0, false, 0.0);

    let instance = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle());
    let adapter = pollster::block_on(instance.request_adapter(&Default::default()))
        .expect("no graphics adapter");
    let (device, queue) = pollster::block_on(adapter.request_device(&Default::default()))
        .expect("no graphics device");

    let mut terrain = Terrain::new(&device);
    terrain.upload(&device, &queue, &snapshot);
    terrain.resize(&device, 1280, 800);
    let camera = Camera::framing((snapshot.nx as f64 * snapshot.dx / 1000.0) as f32);
    let color_mode = match args.get(4).map(String::as_str).unwrap_or("rock") {
        "rock" => ColorMode::Rock,
        "elevation" => ColorMode::Elevation,
        "erosion" => ColorMode::Erosion,
        "rain" => ColorMode::Rainfall,
        "deposits" => ColorMode::Deposits,
        "plate" => ColorMode::PlateMotion,
        other => panic!("unknown colour mode {other:?}"),
    };
    let exaggeration: f32 = args.get(5).map_or(View::default().exaggeration, |s| s.parse().expect("exaggeration"));
    terrain.draw(&device, &queue, &camera, &View { color_mode, exaggeration, ..View::default() });
    let (width, height, pixels) = terrain.read_pixels(&device, &queue).expect("read frame");

    if let Some(dir) = std::path::Path::new(path).parent() {
        std::fs::create_dir_all(dir).expect("create output directory");
    }
    let file = std::io::BufWriter::new(std::fs::File::create(path).expect("create png"));
    let mut encoder = png::Encoder::new(file, width, height);
    encoder.set_color(png::ColorType::Rgba);
    encoder.set_depth(png::BitDepth::Eight);
    encoder.write_header().unwrap().write_image_data(&pixels).unwrap();
    println!(
        "{} at {:.2} Myr on {} -> {path}",
        scenario.name(),
        model.time / 1.0e6,
        adapter.get_info().name
    );
}
