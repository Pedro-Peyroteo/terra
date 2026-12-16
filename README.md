# terra

A landscape evolution simulator in Rust. Terrain is shaped over geological time by rivers and sediment, hillslopes and landslides, layered rock, flexure and isostasy, rifting, volcanism, rain shadow, glaciers and the sea.

![A modelled escarpment in 3D: a high plateau on the left, cut by branching rivers, ends in a steep wall; below it, rivers cross a green lowland to the map edge on the right.](docs/escarpment.png)

*A modelled escarpment, coloured by elevation. Vertical exaggeration 3×.*

I started it during a month in Lydenburg, South Africa. I drove over the Drakensberg escarpment at Long Tom Pass several times and wanted to understand how that terrain formed. The model is checked against the higher southern stretch of the same escarpment, in KwaZulu-Natal and Lesotho.

The aim is a model that can be defended. Each process follows a published approach, the settings are cited to their sources, and the scenarios are measured against real terrain.

Exploratory and in progress. It works, but the code has not had a refactor pass.

## Crates

- `terra-core`: the model and the scenarios. Sources for the settings are in `crates/terra-core/src/scenario.rs`.
- `terra-view`: an interactive 3D viewer (wgpu, egui), with a headless `--capture` mode for PNGs.
- `terra-validate`: reads real elevation data, measures terrain, and compares scenarios with published values.

## Validation

`terra-validate` reads the Copernicus DEM at 90 m (GLO-90) for the Drakensberg escarpment in South Africa and Lesotho. It measures the real terrain and the model with the same code, zone by zone. It then compares the model with published erosion and retreat rates from cosmogenic-nuclide and fission-track studies.

Some measures match and some do not. `ROADMAP.md` records both, with the sources, every fitted setting, and what the model cannot reproduce.

## Run

```text
cargo test --release
cargo run --release -p terra-view -- [escarpment|lava|margin|belt|ice|block|old]
```

Validation needs the elevation tiles. See `crates/terra-validate/README.md`.

## Notes

- `ROADMAP.md` is the devlog: what each pass did, the plan, the backlog and the known limitations.
- Built with Claude as a coding agent. I plan each pass, choose the sources and review the results.
