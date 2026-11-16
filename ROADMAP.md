# Roadmap

A landscape evolution simulator: terrain shaped over geological time by rivers,
hillslopes, uplift and rock structure. The aim is a physically defensible model,
so each slice names the published approach it follows and ships with tests
against known solutions.

## Done

- **Core model.** Stream-power river incision (implicit, Braun & Willett 2013),
  depression filling (Priority-Flood, Barnes et al. 2014), linear hillslope
  diffusion, layered rock in a rock-fixed frame, tectonic uplift, rigid-plate
  isostatic rebound.
- **Viewer.** 3D view, live process controls, three scenarios.
- **Slice 1: rock columns that can gain layers.** Materials shared between
  layers; per-cell stacks of deposited beds on top of bedrock; incision that
  works through thin beds within one step; hillslope debris and filled
  depressions recorded as sediment. Inland map edges now wear down at a
  prescribed interior erosion rate instead of staying frozen.

- **Slice 2: river sediment.** Rivers carry what they erode and deposit it
  where they lose power (erosion-deposition model, Davy & Lague 2009; implicit
  scheme of Yuan et al. 2019), with deposition coefficient `G`. Lakes trap
  sediment until full. Tested against the published steady state (slopes
  steepen by `1 + G`) and for exact mass balance. The mountain belt gained
  lowland forelands, where rivers now build alluvial plains.

- **Slice 3: flow routing.** Water and sediment can be shared between all
  lower neighbours in proportion to a power of slope (Freeman 1991; Quinn et
  al. 1991), and the river law then uses the flow-weighted mean slope over
  those links. On a cone, where the exact answer is known, single-direction
  routing leaves a 40-fold spread in drainage area around a ring; shared flow
  brings it within about 10%. The solver's update is checked exactly, cell
  by cell, in this mode.

## Slices

4. **Volcanism.** Lava flows from vents and fissures that pond and freeze into
   new hard beds; dykes and sills as resistant intrusions; a pre-lava start for
   the escarpment scenario.
5. **Bending lithosphere.** Thin elastic plate flexure in place of rigid-plate
   rebound, including the load of lava and sediment.
6. **Climate.** Rain shadow from mountains (linear orographic model, Smith &
   Barstad 2004); storm statistics with an erosion threshold; later, ice and
   sea-level change.
7. **Validation.** Load real elevation data and compare slope-area scaling and
   elevation distributions, to calibrate rock resistance instead of guessing.

## Backlog

- **Polishing pass on how terrain looks.** Mountains currently read as sharp,
  unnatural spikes. Likely causes, to be confirmed: nothing limits how steep a
  slope can get (see landslides below); rivers are assumed to start at every
  cell, so ridges are one cell wide; the default 5x vertical exaggeration; and
  flat per-vertex shading with no smoothing or atmosphere.
- **Rock that varies from place to place.** Real rock is jointed and patchy,
  and that is much of what steers real rivers. A spatially correlated
  variation in erodibility within each material would break up the parallel
  valleys on uniform slopes.
- **A hillslope length.** Rivers are assumed to begin at every cell. A
  threshold drainage area for channels, with hillslope processes above it,
  would set valley spacing physically.
- Cliff collapse and landslides above a threshold slope.
- Faults and lateral tectonic motion.
- Painting uplift and rock with the mouse.
- Recording time-lapses; saving and loading runs.

## Known limitations

- Rock resistances in the scenarios are plausible relative values, tuned so
  erosion rates fall in a realistic range. They are not measurements.
- Cliffs are smaller than a grid cell, so walls appear as steep slopes.
- Sediment that reaches the sea or an inland map edge leaves the model. There
  is no offshore deposition, so coasts do not build out.
- Sediment only accumulates where the land is not rising. The escarpment
  scenario erodes everywhere, so its rivers pass their load to the sea and
  store almost none; alluvial plains appear in the mountain-belt forelands.
- Eroded rock and deposited sediment are counted at the same density.
- When a river meets sediment and rock in one step, incoming sediment is
  re-eroded at the erodibility of whatever is at the top of the column, as in
  the published scheme.
- The escarpment's coastal plain now grows branching river networks rather
  than straight parallel rivers, clearly so on a 512 x 512 grid. A finer
  grain of parallel valleys, one or two cells apart, remains and shows most
  on small grids. That part is structural rather than a routing artefact:
  nothing in the model sets a valley spacing wider than one cell, and the
  rock is perfectly uniform. Candidate fixes are in the backlog (rock
  heterogeneity, a hillslope length).
- The mountain-belt scenario has had less scrutiny than the escarpment one.
- Speed: with river sediment and shared flow on, a step takes about 40 ms at
  256 x 256 (25 ms with single-direction flow), in 5 to 6 solver sweeps.
  Before slice 1 a step at 512 x 512 took 42 ms. Not parallelised.
