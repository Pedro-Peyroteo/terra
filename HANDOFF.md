# Handoff: laptop to workstation (December 2026)

For the Claude session that picks this project up on the workstation. The
work so far was done in one long session on the laptop; that conversation
stays there. Everything you need is here, in `ROADMAP.md` and in the memory
notes. Delete this file, in a commit, once the workstation is set up and
nothing in it is still needed.

## The project

`terra` is a landscape evolution simulator in Rust, built to be physically
defensible rather than just good-looking. It has three crates:

- `terra-core`: the model (rivers and sediment, hillslopes and landslides,
  rock columns, flexure and isostasy, rifting, volcanism, rain and rain
  shadow, glaciers, the sea and its floor) and the scenarios.
- `terra-view`: an interactive viewer (wgpu and egui), with a headless
  `--capture` mode for PNGs.
- `terra-validate`: reads real elevation data, measures terrain, and
  compares the scenarios with published values (`measure`, `compare`,
  `check`).

`ROADMAP.md` is the devlog and the plan. **Read it first.** It has:

- `## Done`: what each slice and pass did, newest last;
- `## Later passes`: the passes, each with its slices and their records;
- `## Backlog`;
- `## Known limitations`.

The scenarios' settings are cited to published sources in
`crates/terra-core/src/scenario.rs`.

## Where things stand

- **Branch `scenarios-c1-old-range`** has the latest work: scenarios pass
  C1 (an old range wearing down, the Great Smoky Mountains), plus two
  roadmap commits.
  - `main` is behind it, at the scenarios-pass plan. The convention is to
    fast-forward `main` to the finished slice's branch when the next slice
    starts, then branch from it.
  - Everything is pushed to `github.com/Pedro-Peyroteo/terra` (private),
    all 23 branches.
- **Passes, in order:** accuracy (done) → validation (V1 to V5 done; V6
  later) → speed (done) → Drakensberg refinement (done) → **scenarios (C1
  done; C2 to C5 planned)** → feature → climate → display → docs.
- **Tests:** 118 passed on the laptop: 54 unit, 58 physics and 6 in
  `terra-validate`. Run them with `cargo test --release`; in debug they are
  slow.

## Waiting on the user

- **Whether to start C2, the Grand Canyon.** This was the open question
  when the move came up. C2 needs one new model feature: a river entering
  from beyond the map, with its catchment's water and sediment. The
  Drakensberg pass hit the same gap (the Senqu). The plan for C2 to C5 is
  in the scenarios pass in `ROADMAP.md`.
- **C1 hasn't been looked at in the viewer.** That covers the "old"
  scenario, and the "Uplift stops" checkbox and slider. Neither have the
  refinement pass's interior burst sliders.
- **Erosion thresholds on C1:** the user said "we can try it in the
  future". It's in the Backlog.
- **V6, validating the glaciated range against Norway or Patagonia:**
  later. It needs a download; ask the user first.

## How the user works

The memory notes cover some of this. They come over in a zip and may not be
in place yet.

- **Realism first.** Use published values, with sources. Say plainly when
  something is a guess, a calibrated setting or an artefact. Every fitted
  setting counts against a scenario.
- **Validate within the model's own processes.** Real places guide the
  work, but the model can't recreate events it doesn't have. Make each
  scenario as realistic as the model allows. Record what would need
  unmodelled events in Known limitations, rather than forcing a fit with
  extra settings.
- **Plan, review, implement.**
  - Each pass is planned in `ROADMAP.md`, marked "(planned; for review)".
  - The user reviews the plan, then says to start a slice ("start C1").
  - Report back with a results table against the published numbers, what
    it gets wrong, and the sources, with links.
- **Slices and branches.**
  - Each slice gets its own branch, named like `scenarios-c1-old-range` or
    `speed-s2`.
  - Commit messages are a plain sentence naming the slice: "An old range
    wearing down (scenarios pass C1)". Roadmap-only commits start with
    "Roadmap: ".
  - Commits end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- **The roadmap tracks deferred work.** Every deferred item goes into
  `ROADMAP.md` (a later pass, the Backlog or Known limitations) as it comes
  up. When a slice is done, its record replaces its plan.
- **Plain language** in reports and in `ROADMAP.md`: short sentences, no
  jargon where plain words work, tables for numbers.
- **Ask before any download.** Keep the user's email out of anything sent
  outside the machine.

## This machine

The workstation has an Intel i7-14700K (20 cores, 28 threads) and an
NVIDIA RTX 4070 Ti Super (16 GB). The laptop had a Ryzen 7 5800H (8 cores,
16 threads, DDR4-3200) and an RTX 3060 Laptop GPU. Every timing in
`ROADMAP.md` is from the laptop.

**Setup** (the user may have done some of it):

- Rust uses the **GNU toolchain**, `stable-x86_64-pc-windows-gnu`, as on
  the laptop. It needs no Visual Studio Build Tools, and the numbers
  recorded in the roadmap were all made with it.
  - The GNU toolchain's `ln`, `exp` and `pow` are slow, so the code uses
    the `libm` crate for them. Keep doing so.
  - In Git Bash, cargo may not be on the PATH. Prefix commands with
    `export PATH="$USERPROFILE/.cargo/bin:$PATH"`.
- `data/copernicus-glo90/` holds the eight Copernicus GLO-90 elevation
  tiles that `measure` and `compare` read. Git ignores it; it comes over in
  `workstation-transfer.zip` with the memory notes. The memory notes go in
  `C:\Users\pedro\.claude\projects\C--Users-pedro-Documents-projects-simulations-workspace\memory\`,
  if the project sits at the same path as on the laptop.
- `out/` (renders) and `target/` were not copied.

**Gotchas from the laptop:**

- **Windows locks a running exe.** If a `check`, `compare` or `terra-view`
  is still running, rebuilding fails with "Access is denied". Stop that
  process (only one you started) and rebuild.
- **Long runs belong in the background.** A `check old-range` run covers
  330 Myr and takes a while; so do `compare` runs.
- **Edit non-ASCII text with the Edit tool or explicit UTF-8.** `ROADMAP.md`
  and the sources have characters like ² and é. Scripted edits through
  PowerShell's `Get-Content` garble them.

## First things to check on the workstation

1. `cargo test --release`: all 118 should pass.
2. **Results match the laptop's.** The model is deterministic: sums run in
   a fixed order whatever the number of cores, and the transcendental
   functions come from `libm`. Running
   `cargo run --release -p terra-validate --bin check -- old-range` should
   end with C1's numbers in `ROADMAP.md`: erosion now 27.1 m/Myr, highest
   point 2.11 km, relief 1.62 km.
3. **Speed:**
   - Time a step:
     `cargo run --release -p terra-core --example render -- margin 512 200 1`
     prints ms per step. The laptop took about 369 ms for the margin at
     512.
   - The sea floor's solve has its own pool of four threads
     (`SOLVE_THREADS` in `crates/terra-core/src/marine.rs`). That number
     was chosen on the laptop, where memory held it back. Measure it again
     here (noted in the Backlog).
   - rayon will use all 28 threads, a mix of performance and efficiency
     cores.
4. **The viewer's GPU.** The 14700K has integrated graphics unless it's
   the KF model. `--capture` asks wgpu for an adapter with default options
   (`crates/terra-view/src/main.rs`, `request_adapter(&Default::default())`),
   which might pick the integrated GPU. Check which adapter is used before
   timing anything on the GPU.

## Tools

```text
cargo run --release -p terra-view -- [scenario]                  # the viewer
cargo run --release -p terra-view -- --capture <png> [scenario] [steps] [size]
cargo run --release -p terra-validate --bin measure -- drakensberg [north|south]
cargo run --release -p terra-validate --bin measure -- model <scenario> <size> <Myr> [seed]
cargo run --release -p terra-validate --bin compare -- <escarpment|margin|drakensberg> <size> [...]
cargo run --release -p terra-validate --bin check -- old-range [size] [erodibility] [uplift mm/yr]
cargo run --release -p terra-core --example render -- <scenario> <size> <steps> <frames>
```

Each binary's top-of-file comment explains its arguments. The viewer's
scenario names are `escarpment`, `lava`, `margin`, `belt`, `ice`, `block`
and `old`. The Drakensberg margin needs a long strip, so it runs only
through `compare`, not in the viewer.
