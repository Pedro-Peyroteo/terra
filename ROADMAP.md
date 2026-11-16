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

## Slices

2. **River sediment.** Rivers carry what they erode and deposit it where they
   lose power (erosion-deposition model, Davy & Lague 2009; implicit scheme of
   Yuan et al. 2019). Lakes fill with sediment. Gives fans and floodplains.
3. **Flow routing.** Split water between all downhill neighbours when
   accumulating drainage area, to remove the parallel-river artefact of
   single-direction routing.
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

- Cliff collapse and landslides above a threshold slope.
- Faults and lateral tectonic motion.
- Painting uplift and rock with the mouse.
- Recording time-lapses; saving and loading runs.

## Known limitations

- Rock resistances in the scenarios are plausible relative values, tuned so
  erosion rates fall in a realistic range. They are not measurements.
- Cliffs are smaller than a grid cell, so walls appear as steep slopes.
- Rivers still do not carry sediment (slice 2), so sediment only appears as
  thin hillslope debris and in depressions filled at the start.
- The coastal plain grows straight parallel rivers (slice 3).
- The mountain-belt scenario has had less scrutiny than the escarpment one.
- Slice 1 made a step about 50% slower at 512 x 512 (about 64 ms); the
  per-cell bed stacks have not been optimised.
