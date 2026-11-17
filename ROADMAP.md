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

- **Slice 6c: ice and sea level.** Sea level now changes over time: a set
  level, a long-term highstand, and glacial cycles averaged over each step so
  long steps see their mean instead of a false pattern. Low land joined to
  the open sea floods; rivers end at the shore, cut no lower than the sea
  surface, and build deltas into flooded land up to sea level. Glaciers form
  above a snowline: steady-state ice flux is the mass balance gathered
  upstream, thickness and speed come from Glen's flow law in the shallow-ice
  approximation, and erosion is proportional to sliding speed (Humphrey &
  Raymond 1994; Herman et al. 2015), solved implicitly like the rivers, with
  the rock handed to the rivers as sediment. The same cycles lower the
  snowline. Tested against a glacier's analytic snout position, the sliding
  law cell by cell, mass balance with ice and rivers together, and the
  step-averaged cycle. A new scenario, the glaciated range, shows the
  glacial buzzsaw: with ice, land above the 1500 m snowline falls from 3.6%
  of the map to 0.2% and the highest peak from 2187 m to 1632 m.

- **Accuracy pass A1: hillslopes and rock texture.** Rivers now begin only
  where enough water gathers (a channel-head drainage area); above that,
  hillslope cells pass their debris straight down to the channels. Slopes
  steeper than a threshold angle fail as landslides, found exactly in one
  pass, with the debris joining the rivers' load. Rock erodibility varies
  smoothly from place to place. Tested: no slope left above the threshold
  and none lowered more than needed; rock conserved through landslides;
  no river activity above the channel head; at steady state each channel's
  slope follows its own rock; and under fast uplift landslides hold
  hillslopes near the threshold angle, as in real ranges (Burbank et al.
  1996; Montgomery & Brandon 2002). Landslides roughly doubled the
  escarpment's erosion, because before them the ridges between gorges
  never came down; its rock resistances (and the lava plateau's) were
  halved to restore the earlier retreat. The escarpment now has a scalloped
  wall of amphitheatre-headed valleys over branching river networks, and
  the parallel grain is largely gone. Default vertical exaggeration dropped
  from 5x to 1.5x, which was much of the spiky look. No slower per step.

## Slices

All numbered slices are done; what remains is in the later passes below.

## Later passes

Agreed to come after the numbered slices.

- **Accuracy pass** (in progress). Things the model gets wrong or leaves out
  that change its results, in the order they will be done:
  - **A1. Hillslopes and rock texture** (done). Rivers begin only where enough
    water gathers (a channel-head threshold), with hillslope processes above
    them; slopes steeper than a threshold angle fail as landslides; rock
    varies from place to place within each material. Together these set
    valley spacing, remove the grain of parallel valleys, and should account
    for much of the sharp, spiky look.
  - **A2. Sediment offshore and loads.** Deposition below sea level,
    building shelves and slopes (today sediment only fills flooded land up
    to sea level, as deltas); different densities for rock, lava and
    sediment; the weight of sea water and of ice on the plate.
  - **A3. Rifting.** Faults, and the slow sinking of a rifted margin as it
    cools, so the lava plateau can break up and become the escarpment's
    starting point instead of the two being separate scenarios. The sea
    already floods low land (slice 6c); what is missing is land that sinks
    below it. Without it, the escarpment's coast rises with isostatic
    rebound faster than its highstand rises, and the highstand never floods
    it.
  - **A4. Lava that cools.** Flow reach set by cooling and effusion rate
    rather than by a volume chosen to suit the map.
  - **A5. Glaciers.** Mass balance taken on the ice surface rather than the
    bed; ice that flows by its surface slope and spreads across a valley
    (today it follows one flow path one cell wide, so troughs are not
    U-shaped and cannot be overdeepened below their outlet); erodibility
    that depends on the rock; moraines; rivers that stop cutting under thick
    ice.
- **Validation pass.** Load real elevation data (the Drakensberg first) and
  compare measurable statistics: slope against drainage area, the spread of
  elevations, relief, escarpment shape. Use them, and published erosion
  rates, to calibrate the settings that are currently plausible guesses:
  rock resistances, the erosion threshold and flood variability, the rain
  model's storm time, and the snowline and glacial erodibility. Needs data
  downloaded, which will be asked about first.
- **Scenarios pass.** More starting points, each with its settings taken
  from published values (uplift rates, rock types, climate) and cited in
  the scenario. Candidates, some needing accuracy-pass work first:
  - an old range wearing down after uplift stops (Appalachian-style);
  - a layered plateau cut by a river whose base level falls (Colorado
    Plateau-style canyons);
  - a fast collisional range with a strong rain shadow (Himalaya-style);
  - a rift with tilted fault blocks and basins (needs A3);
  - a volcanic island on a sinking plate (needs A2 and A3);
  - a glaciated fjord coast (better after A5).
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
  thin surface deposits (currently hidden below 5 m); the snowline drawn on
  the terrain, and an ice-thickness colour view; the terrain polishing
  described in the backlog.
- **Docs pass.** A short handbook for using the tool: running it, what each
  scenario shows, what every control means physically and its sensible
  range, how to read each colour view, and the pitfalls (grid size, battery
  speed, settings that are calibration guesses). Plus a README, and code
  documentation for adding a process or a scenario.

## Backlog

- **Polishing pass on how terrain looks.** Mountains read as sharp,
  unnatural spikes. Three causes are now dealt with: nothing limited how
  steep a slope could get, rivers started in every cell, and the default
  vertical exaggeration was 5x (all A1). Left: flat per-vertex shading with
  no smoothing, ambient light or atmosphere.
- Faults and lateral tectonic motion, and a sea that floods land lowered
  below sea level: together these would let the lava plateau rift and
  become the escarpment scenario's starting point.
- Speed: spread the per-cell work over the CPU's cores, which larger maps
  (1024 x 1024 and up) will need.
- Painting uplift and rock with the mouse.
- Recording time-lapses; saving and loading runs.

## Known limitations

- Rock resistances in the scenarios are plausible relative values, tuned so
  erosion rates fall in a realistic range. They are not measurements. The
  escarpment's and lava plateau's were halved when landslides were added.
- Hillslopes (A1): a landslide happens within a step and drops its debris
  into the river system at the failed cell; there is no runout, deposit or
  dammed lake. The threshold angle applies between neighbouring cells
  250 to 400 m apart, so it is a mean slope, not a cliff. The channel-head
  area is larger than real channel heads because cells are large. Rock
  texture is the same at every depth. If the escarpment's wall ever
  reaches the inland map edge, the edge cells (which stand for the
  continent beyond) remain as a wall, since landslides do not move fixed
  cells.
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
- Sediment that reaches the open sea beyond the map, or an inland map edge,
  leaves the model. Within the map it fills flooded land up to sea level,
  building deltas, but never settles below sea level.
- Sea level and ice: a step longer than a tenth of a glacial cycle sees the
  cycle's average, not the cycle (the viewer says so). The escarpment's
  sea-level history is stylised, not a reconstruction. In the glaciated
  range the forelands start at sea level, so with the sea swinging between
  0 and -120 m they become a shelf: land at lowstands, flooded at every
  interglacial.
- The glaciated range rises twice as fast as the mountain belt yet its
  peaks reach only about 2 km, because higher ground wrings more rain from
  the wind and erodes faster. Its snowlines are therefore those of a
  high-latitude range (1500 m, falling to 700 m), not of the Alps.
- Sediment only accumulates where the land is not rising. The escarpment
  scenario erodes everywhere, so its rivers pass their load to the sea and
  store almost none; alluvial plains appear in the mountain-belt forelands.
- Eroded rock and deposited sediment are counted at the same density.
- When a river meets sediment and rock in one step, incoming sediment is
  re-eroded at the erodibility of whatever is at the top of the column, as in
  the published scheme.
- The parallel grain of valleys on the escarpment's coastal side, which
  survived the change to shared flow, is largely gone since A1: rivers now
  begin only where enough water gathers, and the rock varies. Some
  alignment with the slope remains, as it does on real tilted surfaces.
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
