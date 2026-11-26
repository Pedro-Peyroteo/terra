//! Runs the model on its own thread so the window stays responsive.

use std::sync::mpsc::{self, Receiver, Sender, TryRecvError};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};
use terra_core::{Model, Params, Scenario, Stats};

/// Minimum time between snapshots while running.
const PUBLISH_INTERVAL: Duration = Duration::from_millis(33);

pub enum Command {
    Reset { scenario: Scenario, size: usize, seed: u64 },
    Params(Params),
    /// New erodibility for each material, in table order.
    Erodibility(Vec<f64>),
    Run(bool),
    Step,
    /// Pause automatically on reaching this model time (years).
    StopAt(f64),
}

#[derive(Clone)]
pub struct LayerInfo {
    pub name: String,
    pub color: [f32; 3],
    pub erodibility: f64,
}

/// Everything the viewer needs to draw one moment of the model.
pub struct Snapshot {
    /// Increases every time the model is rebuilt.
    pub generation: u64,
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    pub time: f64,
    pub running: bool,
    /// Whether the scenario has a volcanic episode.
    pub volcanic: bool,
    pub stats: Stats,
    /// Smoothed wall-clock cost of one step.
    pub step_ms: f32,
    /// Per cell: elevation (m), surface material index, log10 drainage area
    /// (square km), erosion rate (m/Myr).
    pub cells: Vec<[f32; 4]>,
    /// Per cell: precipitation (m/yr), thickness of deposited cover (m),
    /// vertical plate motion (m/Myr), and ice thickness (m) or -1 for sea.
    pub extras: Vec<[f32; 4]>,
    /// Sea level over the last step, m.
    pub sea_level: f64,
    pub params: Params,
    /// The material table: bedrock materials first, then sediment.
    pub layers: Vec<LayerInfo>,
}

impl Snapshot {
    pub fn capture(model: &Model, generation: u64, running: bool, step_ms: f32) -> Self {
        let cells = (0..model.grid.len())
            .map(|i| {
                [
                    model.z[i] as f32,
                    model.material[i] as f32,
                    (model.flow.area[i] / 1.0e6).max(1.0e-6).log10() as f32,
                    (model.erosion_rate[i] * 1.0e6) as f32,
                ]
            })
            .collect();
        let extras = (0..model.grid.len())
            .map(|i| {
                [
                    model.precipitation[i] as f32,
                    model.cover.total(i) as f32,
                    ((model.rebound[i] + model.tectonic[i]) * 1.0e6) as f32,
                    if model.sea[i] { -1.0 } else { model.ice[i] as f32 },
                ]
            })
            .collect();
        let layers = model
            .strat
            .materials
            .iter()
            .map(|m| LayerInfo { name: m.name.clone(), color: m.color, erodibility: m.erodibility })
            .collect();
        Self {
            generation,
            nx: model.grid.nx,
            ny: model.grid.ny,
            dx: model.grid.dx,
            time: model.time,
            running,
            volcanic: model.volcanism.is_some(),
            stats: model.stats(),
            step_ms,
            cells,
            extras,
            sea_level: model.sea_level,
            params: model.params.clone(),
            layers,
        }
    }
}

/// Handle to the simulation thread.
pub struct Sim {
    commands: Sender<Command>,
    latest: Arc<Mutex<Option<Snapshot>>>,
}

impl Sim {
    /// Start the thread. `wake` is called whenever a new snapshot is ready.
    pub fn spawn(
        scenario: Scenario,
        size: usize,
        seed: u64,
        wake: impl Fn() + Send + 'static,
    ) -> Self {
        let (commands, inbox) = mpsc::channel();
        let latest = Arc::new(Mutex::new(None));
        let shared = Arc::clone(&latest);
        std::thread::Builder::new()
            .name("simulation".into())
            .spawn(move || run(scenario.build(size, size, seed), inbox, shared, wake))
            .expect("spawn simulation thread");
        Self { commands, latest }
    }

    pub fn send(&self, command: Command) {
        // The thread only stops when this handle is dropped.
        let _ = self.commands.send(command);
    }

    /// Take the newest snapshot, if one has arrived since the last call.
    pub fn take(&self) -> Option<Snapshot> {
        self.latest.lock().unwrap().take()
    }
}

fn run(
    mut model: Model,
    inbox: Receiver<Command>,
    latest: Arc<Mutex<Option<Snapshot>>>,
    wake: impl Fn(),
) {
    let mut generation = 0u64;
    let mut running = false;
    let mut stop_at = f64::INFINITY;
    let mut dirty = true;
    let mut step_ms = 0.0f32;
    let mut last_publish = Instant::now() - PUBLISH_INTERVAL;

    loop {
        // Drain commands; sleep on the channel when there is nothing to do.
        loop {
            let command = if running || dirty {
                match inbox.try_recv() {
                    Ok(command) => command,
                    Err(TryRecvError::Empty) => break,
                    Err(TryRecvError::Disconnected) => return,
                }
            } else {
                match inbox.recv() {
                    Ok(command) => command,
                    Err(_) => return,
                }
            };
            match command {
                Command::Reset { scenario, size, seed } => {
                    model = scenario.build(size, size, seed);
                    generation += 1;
                    running = false;
                    dirty = true;
                }
                Command::Params(params) => model.params = params,
                Command::Erodibility(values) => {
                    for (material, k) in model.strat.materials.iter_mut().zip(values) {
                        material.erodibility = k;
                    }
                }
                Command::Run(run) => {
                    running = run && model.time < stop_at;
                    dirty = true;
                }
                Command::Step => {
                    step(&mut model, &mut step_ms);
                    dirty = true;
                }
                Command::StopAt(time) => stop_at = time,
            }
        }

        if running {
            step(&mut model, &mut step_ms);
            dirty = true;
            if model.time >= stop_at {
                running = false;
            }
        }

        if dirty && (!running || last_publish.elapsed() >= PUBLISH_INTERVAL) {
            *latest.lock().unwrap() = Some(Snapshot::capture(&model, generation, running, step_ms));
            last_publish = Instant::now();
            dirty = false;
            wake();
        }
    }
}

fn step(model: &mut Model, step_ms: &mut f32) {
    let started = Instant::now();
    model.step();
    let ms = started.elapsed().as_secs_f32() * 1000.0;
    *step_ms = if *step_ms == 0.0 { ms } else { *step_ms * 0.9 + ms * 0.1 };
}
