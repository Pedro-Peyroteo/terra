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

- **Slice 4: volcanism.** Eruptions are emplaced as flow units that run
  downhill from fissures, leave a set thickness, spill sideways, and pond
  level in hollows (residual-thickness flow models: MOLASSES, Connor et al.
  2012; DOWNFLOW, Favalli et al. 2005). Flows freeze into beds in the rock
  columns. Dykes cut the whole column, and each fissure leaves a feeder dyke;
  sills are ordinary layers. The weight of new lava sinks the plate. A new
  scenario, the lava plateau, buries a sedimentary plain about 1 km deep and
  then lets rivers cut it up. Also fixed: rivers beside a lake could cut
  below the lake's water level, and the sediment solver needed one sweep per
  lake cell along a flow path.

- **Slice 5: bending lithosphere.** Isostasy now treats the lithosphere as a
  thin elastic plate of a chosen elastic thickness: each wavelength of a
  load is compensated by the fraction `1 / (1 + (alpha k)^4)`, so broad loads
  are fully compensated and narrow ones are held up by the plate. It answers
  erosion (uplift) and lava (subsidence) alike. Checked against that
  analytic fraction wave by wave. A rigid plate and a strengthless one are
  the two ends of the same control.

- **Slice 6: rain shadow.** Mountains shape the rain by the linear theory of
  Smith & Barstad (2004): wet where the wind climbs, dry in the lee, with the
  rain carried downwind while it forms and falls. Rivers are sized by the
  rain that falls on their catchments. Checked against the theory's own
  transfer function, wave by wave. The viewer gained wind controls and
  views of rainfall, deposit thickness and plate motion. The sediment
  solver now settles each cell in both sweep directions, which it needed
  where nearly all sediment settles (very dry ground).

- **Slice 6b: floods and an erosion threshold.** Rivers only cut their bed
  when the flow exceeds a threshold, and flow varies from day to day, so the
  long-term rate depends on how often and how far floods exceed it
  (stochastic-threshold model, Tucker & Bras 2000; Lague et al. 2005). The
  model uses the closed-form average over an inverse-gamma flood
  distribution, checked against direct numerical averaging over daily
  floods, and at steady state each channel's flood-averaged cutting matches
  the uplift. With no threshold the law reduces exactly to the old one. Off
  by default: on the escarpment at 256 x 256, a 5 m/Myr threshold with
  flashy floods (k = 0.5) slows plateau erosion by about 20% and the wall's
  retreat by about 7% over 75 Myr, at 2.5 times the cost per step, and the
  right threshold is unknown until it can be calibrated (validation pass).

## Slices

6c. **Ice and sea level.** Glacial erosion, and a sea level that changes
   over time.

## Later passes

Agreed to come after the numbered slices.

- **Accuracy pass.** Things the model gets wrong or leaves out that change
  its results:
  - Rifting: faults, and a sea that floods land lowered below sea level, so
    the lava plateau can break up and become the escarpment's starting point
    instead of the two being separate scenarios.
  - Lava that cools: flow reach set by cooling and effusion rate rather than
    by a volume chosen to suit the map.
  - Rock that varies from place to place, and a hillslope length (both
    described in the backlog below), which set valley spacing.
  - Offshore deposition, and different densities for rock, lava and sediment.
- **Validation pass.** Load real elevation data (the Drakensberg first) and
  compare measurable statistics: slope against drainage area, the spread of
  elevations, relief, escarpment shape. Use them, and published erosion
  rates, to calibrate the settings that are currently plausible guesses:
  rock resistances, the erosion threshold and flood variability, and the
  rain model's storm time. Needs data downloaded, which will be asked about
  first.
- **Feature pass: customisable starting conditions.** Choose the starting
  surface, rock layers, map edges, fissures and timings in the viewer rather
  than only picking a built-in scenario. Also choose the map's size and its
  resolution separately: today a scenario fixes the cell size, so the grid
  setting changes how much land is simulated rather than how finely. Making
  it change resolution needs a check that results hold up as cells shrink,
  because several things are tied to the cell (rivers begin in every cell,
  lava flows are about three cells wide, a wall narrower than a cell cannot
  be resolved).
- **Display pass.** Dykes that stand out from the basalt they cut; a view of
  thin surface deposits (currently hidden below 5 m); the terrain polishing
  described in the backlog.
- **Docs pass.** A short handbook for using the tool: running it, what each
  scenario shows, what every control means physically and its sensible
  range, how to read each colour view, and the pitfalls (grid size, battery
  speed, settings that are calibration guesses). Plus a README, and code
  documentation for adding a process or a scenario.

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
- Faults and lateral tectonic motion, and a sea that floods land lowered
  below sea level: together these would let the lava plateau rift and
  become the escarpment scenario's starting point.
- Speed: spread the per-cell work over the CPU's cores, which larger maps
  (1024 x 1024 and up) will need.
- Painting uplift and rock with the mouse.
- Recording time-lapses; saving and loading runs.

## Known limitations

- Rock resistances in the scenarios are plausible relative values, tuned so
  erosion rates fall in a realistic range. They are not measurements.
- Cliffs are smaller than a grid cell, so walls appear as steep slopes.
- Lava flows are not cooled or slowed: a flow unit stops only when it runs
  out of lava, so its reach is set by the volume it is given (scaled to the
  map here). Flows are about three cells wide whatever the cell size.
- The lava plateau and the escarpment are still separate scenarios. Joining
  them needs the continent to rift, which needs faulting and a sea that can
  flood newly lowered land (backlog).
- Rain: the theory is linear and assumes gentle terrain, so it overstates
  rain on a wall as abrupt as the escarpment. "Storm time", the fraction of
  the time rain-bearing weather prevails, is a calibration setting: the
  escarpment's is set so the wall gets up to about 2 m/yr and the interior
  about 0.5, as the Drakensberg does. One wind direction, one fixed
  atmosphere, solved on a coarse grid (at most 64 cells a side), with a
  floor of 20 mm/yr.
- The rain shadow speeds the escarpment's retreat, because the rain now
  falls where the erosion is: on the default grid mean erosion reaches about
  30 m/Myr by 150 Myr against about 15 without it, and the rim rises to about
  3850 m. Rock resistances were calibrated under uniform rain and have not
  been recalibrated.
- How much the plate bends depends on its thickness against the size of the
  map: a 25 km plate spreads a load over a wavelength of about 260 km, and
  the maps are 50 to 200 km across. Measured on the default 256 x 256 grid
  (102 km) with the scenarios' 25 km plate:
  - Escarpment at 75 Myr: rock uplift of 529 m far inland, 710 m mid-map and
    910 m near the coast, against 637 m everywhere for a rigid plate. The
    plateau tilts up toward its rim and the summit stands 114 m higher.
  - Lava plateau at 4 Myr: the plate sinks 886 m in the north, 820 m
    mid-map and 742 m at the thin southern margin, against 805 m everywhere.
    The margin therefore still ends up low (137 m, against 115 m rigid); a
    10 km plate leaves it at 333 m.
- The map is extended by mirror images of itself when solving for bending.
  That stands in for unknown surroundings, and is least true at a coast,
  where the real neighbour is an ocean basin collecting sediment.
- One density ratio is used for every load. Mantle density, Young's modulus
  and Poisson's ratio are fixed constants.
- Dykes are real but hard to see in the lava plateau: they are the same
  colour family as the basalt they cut and are buried by later flows.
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
- Floods: the threshold `Psi` and the flood variability `k` are settings,
  not measurements, and one flood climate applies to the whole map. Real
  floods are flashier where it is drier, which the model does not link to
  the rain shadow. The threshold applies to river cutting only; deposition
  follows the mean flow.
- Grid size is not resolution. The scenarios fix the cell size, so a
  smaller grid is a smaller piece of land. On the escarpment at 128 x 128
  (51 km), the wall soon makes up most of the map, the isostatic response
  (which treats the land beyond the map as like the map) becomes large, and
  the remaining plateau is lifted to about 6 km by 150 Myr. Use 256 x 256
  or larger for that scenario.
- The mountain-belt scenario has had less scrutiny than the escarpment one.
- Speed: with river sediment and shared flow on, a step takes about 50 ms at
  256 x 256 on mains power (about twice that on battery), in 3 to 6 solver
  sweeps; more while lava is erupting. An erosion threshold makes a step
  about 2.5 times slower, because the river law has to be solved by
  Newton's method instead of in closed form. Not parallelised.
- The GNU toolchain on Windows links a C maths library whose `ln`, `exp`
  and `pow` are about ten times slower than usual; the hot paths use the
  pure-Rust `libm` crate instead.
