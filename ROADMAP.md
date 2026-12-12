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

- **Accuracy pass A2: sediment offshore and loads.** Sediment reaching the
  sea spreads over the sea floor by marine diffusion (300 m²/yr), stepped
  implicitly and solved by conjugate gradients; the open ocean's floor now
  moves with the plate instead of following sea level. Every material has
  a bulk density, and isostasy answers the change in each column's mass:
  rock, beds (lava included), sea and lake water, and ice. Tested against
  the exact decay of a cosine sea floor, exact conservation between sea
  floor and open ocean, rock conserved with sediment spreading offshore, a
  rising sea loading the plate by exactly the water added, and sediment
  counted at its own density. The escarpment is unchanged to within a few
  metres (wall 27.3 km from the coast at 30 Myr, as in A1), so no
  recalibration; the glaciated range's drowned forelands now refill
  (about 600 km³ laid offshore in 3 Myr).

- **Accuracy pass A4: lava that cools.** A flow front now stops where its
  Graetz number falls to about 300, at a reach of effusion rate x
  thickness / (sheet width x thermal diffusivity x 300) (Pinkerton &
  Wilson 1994), or when its lava runs out, whichever comes first; lava
  still arriving after the front stops inflates the flow behind it, as
  flood-basalt sheets do (Self et al. 1996). Tested against the reach
  formula, and a flow stopping at its cooling length with its volume
  conserved and reaching further when erupted faster. The lava plateau's
  flows (4000 m³/s, 15 m thick, 2 km wide) reach about 140 km, longer than
  the map, so the plateau is built as before.

- **Accuracy pass A3: rifting.** Land stretches and sinks as in McKenzie's
  (1978) model. Each cell has a stretching factor. During rifting it sinks
  at the rate that spreads the initial, air-loaded subsidence over the rift
  period, and afterwards as the lithosphere cools (125 km lithosphere, 35 km
  crust, time constant 62 Myr). Water and sediment then load the plate
  through the existing isostasy, so the deeper water-loaded subsidence
  emerges rather than being imposed. Normal faults are lines with a throw:
  the hanging wall sinks, the footwall rises by a quarter of that, and both
  fade over a few kilometres. An inland edge that sinks below sea level
  becomes open ocean. New scenario, *flood basalt to margin* ("margin" in
  the viewer and renderer):
  - a Karoo-like plain 800 m up is buried by 1.2 km of basalt in 2 Myr;
  - it rifts along its eastern side from 3 to 25 Myr, stretching to a factor
    of 4 at the east edge, with three faults;
  - it breaks up into ocean and erodes for the rest of 183 Myr.

  Tests:
  - the subsidence against hand-computed textbook values;
  - uniform stretching under water reproducing the water-loaded McKenzie
    subsidence with the model's own densities;
  - fault offsets and their ratio;
  - a sinking edge opening to the sea;
  - the whole scenario at small size.

  Building it exposed three faults in earlier work, all fixed:
  - *Sea-floor spreading wore away bare rock* (A2), which at a sinking coast
    ran away into a flood. It now moves only sediment (a cell's cover, its
    supply and what flows into it), by limiting each cell's outflow. Each
    limit is set for the cell resting on its rock, where it will end up, so
    the limits settle in about five passes.
  - *Spreading now weakens with water depth* (Kaufman et al. 1991; Rivenaes
    1992), over a wave depth of 100 m and down to 1% far below it. A delta
    now builds a gentle shelf that rolls over into a steeper slope below
    wave base (tested), and deep fault scarps no longer diffuse away.
  - *Lava left the map at inland edges*, losing 44 to 52% of the margin
    scenario's basalt, and more on smaller maps. Those edges stand for a
    lava field that carries on beyond them, so they now reflect lava, and
    the scenarios keep their full piles.

  The escarpment scenario is unchanged: mean elevation 1885 m at 30 Myr,
  before and after.

  The margin run (256 x 256 to 183 Myr) forms a margin but not a great
  escarpment:
  - the western basalt plateau survives, about 0.9 km of basalt on
    average, with its highest ground at 1446 m;
  - the rifted east sinks more than 4 km and is floored by a sediment
    shelf;
  - erosion averages only 2.5 m/Myr;
  - the coast moves inland over time (43% of the map under the sea at
    30 Myr, 62% at 183 Myr), as the water and sediment on the margin bend
    the plate down.

  Two missing processes would raise the land a great escarpment cuts into:
  rift-flank uplift, which lifts a shoulder along a rift (Weissel & Karner
  1989), and the mantle-driven uplift that lifted southern Africa's plateau
  in the Cretaceous (Braun et al. 2014). Both are proposed as A6.
  Speed: the margin scenario takes 89 ms a step at 256 x 256 against 59 ms
  without offshore spreading, with the sea covering 40% of the map. That is
  over the 30% budget: it is an implicit solve over a large sea, repeated in
  up to five limiter passes (multigrid would help; see backlog). The other
  scenarios have little sea and are not slowed.

- **Accuracy pass A5: glaciers on a smooth ice surface.**
  - *Where the ice goes.* Ice is gathered on its own, coarser grid (cells
    four model cells across), along the ice surface left by the last step,
    with mass balance taken at that surface. Each cell's thickness follows
    from Glen's law, solved from the outlets up against the new surface
    below it, as the rivers are solved; an explicit update set the ice
    wobbling. On the model grid the ice surface is that coarse surface
    plus a level for each ice cell, both interpolated smoothly. The levels
    are set so each ice cell's model cells carry its flux (the mean of h⁵
    is H⁵, to within 1%), so ice is thickest over valley floors and thin or
    absent on spurs.
  - *Erosion.* Sliding grows with the cube of the basal shear stress
    (Weertman), scaled so that over uniform ice it is f times the mean
    speed of deformation. The default f is now 2: sliding is about 60% of
    a temperate glacier's surface speed (Cuffey & Paterson 2010), where
    before it was 0.5. Weaker rock wears faster, relative to the map's
    typical rock. The basal stress is the driving stress averaged over two
    ice thicknesses (Kamb & Echelmeyer 1986), with ice-free ground bearing
    none, so ice narrower than it is thick bears less than its local
    stress. Erosion follows the ice surface's slope, so beds are
    overdeepened below their lips.
  - *Limits to overdeepening.* Erosion tapers to nothing where meltwater
    must climb out of a hollow more steeply than 1.5 times the ice surface
    slope, measured along its path to the lip, because the water then
    supercools (Alley et al. 2003). Ice that would float does not erode,
    so fjords are cut only as deep as their glaciers stay grounded.
  - *Debris and rivers.* Rock the ice removes is carried along the ice to
    where each glacier ends and released there to the rivers, which build
    outwash. Rivers neither cut nor fill beneath ice.

  Changes from the reviewed plan, found while building it:
  - *Erosion in the local thickness to the fourth power cannot make a U.*
    It cuts a V's axis, where the ice is thickest, fastest of all, so the
    V only sharpens. It also let a slot one cell wide deepen without limit.
    Averaging the stress fixed both, and the trough now rounds out.
  - *Supercooling and flotation were added*, because overdeepenings reached
    3 km without them.
  - *The ice surface is continuous across ice cells*, because a separate
    level in each left steps of up to 400 m in the bed.

  Fixed on the way (from A2): a river emptying into a small pocket of sea
  piled kilometres of sediment into it in one step, with spikes up to
  13 km in the glaciated range. A delta now builds to sea level, and what
  the sea within reach cannot hold is carried on offshore.

  Tests:
  - model cells carrying the coarse flux;
  - the averaged stress (smooth across a V, a slot bearing little);
  - supercooling and flotation;
  - the glacier's length against the mass balance gathered at its surface;
  - the sliding law cell by cell;
  - a V-shaped valley rounding out (cross-profile exponent from 1 to over
    1.3 in 200 kyr) and overdeepened;
  - debris released only where glaciers end, with rock conserved;
  - rivers not cutting under ice;
  - the buzzsaw.

  Glaciated range at 256 x 256 after 3 Myr: with ice, land above the
  1500 m snowline falls from 2.6% of the map to 0.4%, and the highest
  ground from 2145 m to 1808 m; lakes cover 0.6%.

  Speed: through a stretch that reaches a glacial maximum (half the map
  under ice), the glacier step takes about 20 ms against a 70 ms step
  without glaciers, within the 30% budget. Three changes got it there from
  47 ms: ice is spread only over iced cells and their neighbours, each ice
  cell's level is found by Newton's method instead of bisection, and the
  stress is solved to a part in a million. The whole step is about 100 ms,
  because a glaciated range also sends far more sediment down its rivers
  and into the sea.

- **Accuracy pass A6: uplift from rifting and the mantle.**
  - *Rift flanks by necking* (Braun & Beaumont 1989; Kooi et al. 1992). A
    rift can now neck about a strong level `z_n` down. It is pulled down by
    `z_n (1 - 1/beta)`, and the column's imbalance against McKenzie's
    subsidence pushes back up through the bending plate. Over a wide rift
    the push cancels the extra pull, but it is spread over the plate's
    flexural length, so the land beside the rift is lifted into flanks and
    the rift's margin sinks deeper. With no necking depth, no isostasy or a
    rigid plate, the rift sinks locally as in A3.
  - *Mantle-driven uplift.* A set amount over a set period, the same
    everywhere on the map, sea floor included; isostasy does not answer it.
    It has sliders in the viewer.

  Tests:
  - the pull and push add up to McKenzie's subsidence;
  - a necking rift on a strengthless plate sinks under water exactly as in
    A3;
  - a necking rift on a 20 km plate lifts its flank 2 km, fading inland,
    while with no necking or no strength the flank stays put;
  - mantle uplift raises the map by exactly its amount over its period.

  The margin scenario now necks about 10 km down, the shallow end of the
  published 10 to 25 km, and rises a kilometre from 100 to 70 Ma (83 to
  113 Myr on its clock; Braun et al. 2014). 15 km of necking gave 2.9 km
  flanks and a margin 7.5 km deep, more than margins show.

  The margin run (256 x 256 to 183 Myr) now grows a great escarpment:
  - the rift's flank lifts the plateau beside the hinge to about 2 km by
    30 Myr;
  - rivers cut back into it from the coast, and its edge, where the basalt
    cap ends, retreats inland: 58 km from the west edge at 30 Myr (at the
    coast), 45 km at 61 Myr, 39 km at 91 Myr and 24 km at 122 Myr, about
    0.4 km/Myr, fastest after the Cretaceous uplift;
  - below it the Karoo strata are laid bare in a dissected lowland, as
    below the Drakensberg;
  - at 122 Myr the plateau averages 3.2 km and the land below the
    escarpment 1.2 km, close to Lesotho's highlands at about 3 km and the
    Drakensberg's 1.5 to 2 km of relief;
  - the coast, which crept inland before A6, holds near the hinge and then
    moves out as the uplift lifts the shelf (the sea covers 39% of the map
    at 30 Myr and 25% at 183 Myr).

  But the map is too narrow for the whole history. By about 150 Myr the
  escarpment reaches the west edge, whose cells stand for the interior
  beyond and do not erode, so they ride up with the plate as a wall more
  than 4 km high. The retreat rate rests on rock resistances that are
  guesses, for the validation pass to calibrate.

- **Validation pass V1: no more sediment spikes.** On the glaciated
  range's flat forelands single cells rose hundreds of metres in a step,
  up to several kilometres above everything around them (reported from
  the viewer). Two causes, both fixed:
  - a glacier's debris was spread over its whole 1 km ice cell at the
    snout, mostly onto cells with only a trickle of water. It now goes into
    the meltwater stream, the cell draining the most;
  - nothing stopped a river from heaping sediment into a cell far above
    the cells feeding it. A deposit can now build a cell no higher than
    the highest cell draining into it, since water cannot carry sediment
    uphill. What would rise higher is carried on, so nothing is lost.

  Over 300 steps at 256 x 256, spikes built by deposits fell from about
  250 to 33, and the worst from 2.5 km above the land around it to under
  230 m, about what a steep summit stands at on 250 m cells. Tested: no
  deposit in the glaciated range stands more than 50 m above its
  surroundings, a test that fails without the fix. The escarpment is
  unchanged (mean 1885 m at 30 Myr).

- **Validation pass V2: reading real terrain.** A new crate,
  `terra-validate`, reads the Copernicus DEM's GeoTIFF tiles (with the
  pure-Rust `tiff` crate) and grids them as the model grids its maps.
  Tested on the data: the tiles' highest point is Thabana Ntlenyana in
  Lesotho, southern Africa's highest, where it should be; and a strip
  along 29.3°S crosses the highlands at over 2 km to the escarpment's
  crest near 3 km about 140 km east of 28°E, then falls through the
  midlands to the sea. In the data the escarpment stands about 180 km from
  the coast at that latitude.

- **Validation pass V3: measuring terrain.** `terra-validate` now measures
  real terrain and model output with one code path (`src/measure.rs`), and
  a `measure` command runs it on a Drakensberg swath or a scenario. The
  measures:
  - the spreads of elevation, slope and local relief (within 5 km);
  - channel concavity and normalised steepness from slope against drainage
    area, routed by the model's own flow code (Wobus et al. 2006);
  - drainage density and hillslope length;
  - the escarpment read row by row (crest, the plateau behind it, the land
    15 to 35 km in front, the face's steepest 10 km fall, the distance to
    the coast), so that one running at an angle to the map is not smeared,
    with the land split into plateau, escarpment and lowland by each row's
    own crest.

  Tested on terrain with known answers: a plane's slope and relief; a
  landscape built to obey Flint's law with a concavity of 0.45, which the
  fit gives back; an escarpment running at an angle; a model's sea counted
  at sea level, as the real data give it.

  The real Drakensberg (south swath, from 29.3°S; the north swath is
  close): crest 3.1 km, plateau behind it 2.4 km, land 15 to 35 km in
  front 1.8 km, the face falling 0.10 over its steepest 10 km, the coast
  195 km away. The plateau's median slope is 0.165 and its median local
  relief 880 m; the lowland's 0.077 and 560 m. Drainage density and
  hillslope length come out nearly the same everywhere, set mostly by the
  channel threshold at this resolution, so they will carry little weight.

  First look at the model (V4 does this properly):

  | | Escarpment, 30 Myr | Margin, 122 Myr | Drakensberg |
  |---|---|---|---|
  | crest | 2.59 km | 3.51 km | 3.08 km |
  | plateau behind | 2.38 km | 3.41 km | 2.43 km |
  | land 15 to 35 km in front | 0.47 km | 1.21 km | 1.83 km |
  | face over 10 km | 0.18 | 0.20 | 0.10 |
  | coast in front | 35 km | 55 km | 195 km |
  | plateau: median slope | 0.020 | 0.134 | 0.165 |
  | plateau: median relief | 196 m | 451 m | 878 m |
  | lowland: median slope | 0.29 | 0.46 | 0.08 |

  The margin's plateau is cut by valleys much as the real one is, while
  the escarpment scenario's is still nearly smooth at 30 Myr. The clearest
  mismatch is the lowland: the model's is steep, dissected land near the
  landslide threshold (median slope 0.29 and 0.46), where the real
  KwaZulu-Natal midlands are broad and gentle (0.08). The model's
  escarpment face is also steeper. At 122 Myr the margin's escarpment
  stands only 16 km from the map's west edge, so its plateau zone is
  small.

- **Validation pass V4: comparing with the Drakensberg.** A `compare`
  command runs a scenario through its history, ages counted on the
  scenario's own clock. It follows the escarpment's position and
  measures the rock removed since 130, 91, 78 and 10 Ma where published
  studies measured it, then reports the present-day landscape zone by
  zone. The published values:
  - Fleming et al. (1999), cosmogenic chlorine-36: the southern Drakensberg
    escarpment retreats 50 to 95 m/Myr and its summits lower about
    6 m/Myr;
  - Brown, Summerfield & Gleadow (2002), apatite fission tracks: about
    3.1 ± 1.2 km removed since about 91 Ma 30 km seaward of the
    escarpment, 1.7 ± 0.5 km since about 78 Ma west of the Lesotho
    Highlands, at least 4.5 km near the coast since breakup, and rates
    near 10 m/Myr through the Tertiary;
  - van der Beek et al. (2002): under 25 km of retreat since breakup.

  The margin scenario on a 205 km map (512 x 512), where its escarpment
  stays on the map to the present, against the real south swath (the
  102 km map's escarpment reaches the west edge by about 25 Ma; the
  escarpment scenario at 256 x 256 agrees on every point but one, below):

  | | Model | Drakensberg | |
  |---|---|---|---|
  | crest | 3.06 km | 3.08 km | matches |
  | plateau behind | 2.39 km | 2.43 km | matches |
  | plateau: median slope, relief | 0.138, 870 m | 0.165, 878 m | matches |
  | removed since 91 Ma, 30 km seaward | 2.6 km | 3.1 ± 1.2 km | matches |
  | lowland erosion now | 9 m/Myr | about 10 m/Myr | matches |
  | summit lowering now | 1.7 m/Myr | about 6 m/Myr | a little slow |
  | land 15 to 35 km in front | 1.04 km | 1.83 km | too low |
  | face over 10 km | 0.17 | 0.10 | too steep |
  | lowland: median slope, relief | 0.25, 1.0 km | 0.08, 0.56 km | too rugged |
  | retreat since 130 Ma | 45 km | under 25 km | too far |
  | retreat now | about 450 m/Myr | 50 to 95 m/Myr | 5 to 9 times too fast |
  | removed since 130 Ma near the coast | 0.4 km | at least 4.5 km | far too little |
  | removed since 78 Ma far inland | 0.1 km | 1.7 ± 0.5 km | far too little |

  The escarpment scenario's one difference: its plateau stands too high
  (3.3 km), lifted by the rebound as the wall wears back.

  What the mismatches point to, for V5:
  - *A wall too tall, steep and fast.* The face falls 2 km where the real
    one falls 1.3 km, and the land in front is too low. The retreat
    depends on the cap rocks (basalt, the massive sandstone) against the
    weak mudstones beneath, whose resistances are guesses.
  - *A lowland too rugged for how fast it wears.* At the same erosion rate
    (about 10 m/Myr) the model's lowland is three times steeper than the
    real one, which is the stream-power law's sign of rock three times too
    resistant, or too little water. The scenarios also put soft mudstone
    all the way down, where the real lowland reaches the hard Natal Group
    sandstone and granite-gneiss basement toward the coast.
  - *Missing early exhumation at the coast and inland.* The real margin
    lost 4.5 km near the coast after breakup and 1.7 km far inland in the
    Late Cretaceous. The model has neither a high coastal flank early on
    nor a falling base level for the interior (its interior edge lowers
    only 3 m/Myr). The interior's drainage to the Atlantic, through the
    Orange River, is beyond the map.

- **Validation pass V5: calibrating to the Drakensberg.** About 25 runs of
  the escarpment scenario (256 x 256, 150 Ma to the present) varied the
  rock resistances, the landslide threshold, hillslope creep and the
  interior's lowering. Each was measured against the real south swath and
  the published rates (V4). What each mismatch turned out to depend on:
  - *Retreat is set by the rocks beneath the cap, not the cap.* Making the
    basalt and the massive sandstone 3.3 times more resistant slowed the
    wall only from 560 to 520 m/Myr. Rivers undercut the mudstones beneath,
    and the cap above fails at the landslide threshold, the same for every
    rock. Three times weaker mudstones sent the escarpment off the map;
    stronger ones slowed it.
  - *The lowland's steepness is set by creep, not rock.* With creep at
    0.01 m²/yr the lowland stayed near the landslide threshold (median
    slope 0.44) whatever its rock. A 400 m cell holds a whole hillslope,
    and the ridges between valleys could come down only by landsliding.
    Creep from 0.05 to 3 m²/yr brought the median from 0.22 to 0.04,
    against 0.08 in the Drakensberg.
  - *Creep depends on the rock.* Creep fast enough for the lowland smoothed
    the basalt plateau and the escarpment's face far beyond the real ones.
    Materials now carry a creep multiplier (`Material::creep`), and creep
    varies from cell to cell with each link taking the mean of its two
    ends, conserving volume (tested). The strong cap rocks creep at a
    fiftieth of the soft ones' rate.
  - *The plateau's dissection is set by its base level.* The real Lesotho
    plateau is cut by the Senqu (Orange) system, whose base level fell as
    the interior was stripped by 1.7 ± 0.5 km since about 78 Ma (Brown et
    al. 2002). The scenarios had guessed 3 m/Myr for an old interior, so
    the plateau's rivers had almost nothing to cut down to. At the
    measured 20 m/Myr the plateau's relief comes out close to the real
    one.

  The fit, applied to the three Karoo scenarios:
  - the mudstones beneath the cap at 0.3 times their old erodibility (red
    mudstone 0.09e-3, the sequence below 0.0525e-3);
  - creep 0.5 m²/yr, the cap rocks at a fiftieth of that (0.01 m²/yr);
  - the interior lowering 20 m/Myr (escarpment and margin; the lava
    plateau, which covers the eruptions 183 Ma, keeps 3 m/Myr).

  | Escarpment scenario at 0 Ma | Before | Fitted | Drakensberg |
  |---|---|---|---|
  | retreat now | 560 m/Myr | 80 m/Myr | 50 to 95 m/Myr |
  | retreat since 130 Ma | 60 km | 16 km | under 25 km |
  | face over 10 km | 0.23 | 0.13 | 0.10 |
  | lowland: median slope | 0.44 | 0.061 | 0.077 |
  | lowland: median relief | 1.32 km | 0.70 km | 0.56 km |
  | lowland erosion now | 16 m/Myr | 7 m/Myr | about 10 m/Myr |
  | plateau: median relief | 0.51 km | 0.85 km | 0.88 km |
  | plateau: median slope | 0.164 | 0.093 | 0.165 |
  | summit lowering now | 2.7 m/Myr | 4.7 m/Myr | about 6 m/Myr |
  | crest | 3.54 km | 2.87 km | 3.08 km |
  | plateau behind the crest | 3.31 km | 2.12 km | 2.43 km |
  | land 15 to 35 km in front | 1.07 km | 0.88 km | 1.83 km |

  (The old plateau's slope matched only because the fast retreat had cut
  gorges deep into it.)

  The fitted mudstones are as resistant as the basalt. They stand for the
  whole sequence down to the basement, which in KwaZulu-Natal includes the
  hard Natal Group sandstone and granite-gneiss. The creep for soft rock is
  an effective value for hillslopes inside a cell, fifty times the soil
  creep measured on single slopes. Three tests that leaned on the old,
  faster erosion were made independent of it: rock conservation now uses a
  gentler landslide threshold so the wall is sure to fail; exhumation uses
  more vigorous rivers; and the rain-shadow test takes the wall as the
  steepest twentieth of the map.

  Still off: the land in front of the escarpment (the Little Berg and
  foothills) is half as high as it should be; the plateau stands low and
  is smoother than the real one; and the coast's early exhumation is
  missing (scenarios pass).

  *Held out:* the margin scenario on a 205 km map (512 x 512, about
  30 minutes) against the north swath, neither used in fitting:

  | Margin, 512 x 512, at 0 Ma | Before (V4) | Fitted | North swath |
  |---|---|---|---|
  | crest | 3.06 km | 3.08 km | 3.13 km |
  | plateau behind the crest | 2.39 km | 2.23 km | 2.41 km |
  | lowland: median slope | 0.25 | 0.082 | 0.075 |
  | retreat since 130 Ma | 45 km | 18 km | under 25 km |
  | retreat now | about 450 m/Myr | 123 m/Myr | 50 to 95 m/Myr |
  | face over 10 km | 0.17 | 0.16 | 0.12 |
  | lowland: median relief | 1.01 km | 0.97 km | 0.53 km |
  | plateau: median slope, relief | 0.138, 870 m | 0.052, 546 m | 0.164, 869 m |
  | land 15 to 35 km in front | 1.04 km | 0.63 km | 1.71 km |
  | summit lowering now | 1.7 m/Myr | 1.3 m/Myr | about 6 m/Myr |
  | removed since 91 Ma, 30 km seaward | 2.6 km | 1.3 km | 3.1 ± 1.2 km |
  | removed since 78 Ma far inland | 0.1 km | 0.1 km | 1.7 ± 0.5 km |

  The fit holds out of sample for the escarpment's height, its retreat
  and the lowland's gradient. The plateau's dissection does not. On the
  wider map the plateau runs 94 km behind the crest, and the interior's
  falling base level has not worked that far into the basalt since the
  Cretaceous. On the 102 km map the same settings dissect it (median
  slope 0.19) and strip 1.5 km inland since 78 Ma. The land in front of
  the escarpment is still too low, and the early exhumation seaward of
  it and at the coast is missing. These point to missing history, not to
  settings left to tune: how the interior's base level fell (fastest in
  the Late Cretaceous), and a high coastal flank early on. They go to the
  scenarios pass.

- **Speed pass S1 to S4: a step 1.25 to 1.6 times faster.** Landslides
  start only from the slopes too steep to stand (S1). The sea-floor solve
  runs on four cores, with a preconditioner made of blocks that can be
  swept apart (S2). The rivers' set-up and recording (S3) and every other
  loop over cells (S4) run on all cores. The results do not depend on
  the number of cores: S1, S3 and S4 leave them exactly as they were, S2
  within the solver's tolerance. On the way, two faults in the sea-floor
  solver were found and fixed: a limiter could rise above 1, and a tie
  between level neighbours broke the matrix's symmetry. The margin at
  512 x 512 takes 369 ms a step, down from 596, short of the 200 aimed
  for. The sea floor is held back by memory rather than cores, and the
  rivers' sweeps and flow routing cannot be shared: with shared flow the
  drainage is one network.

- **Drakensberg refinement pass R1 to R3: as far as the model's own
  processes go.** A Drakensberg margin scenario lays the margin out like
  the real one, as a 400 km strip (R1). The interior's base level falls as
  a borehole west of Lesotho measured it, fast from 78 to 64 Ma and slowly
  since (R2). The rocks beneath the escarpment are KwaZulu-Natal's units
  rather than one fitted stand-in (R3). On the 102 km map the plateau's
  relief now matches the real one and its summits lower close to the
  measured rate. The escarpment retreats about 150 m/Myr, within the
  fission-track range. What is not matched needs events the model does not
  have, and is recorded under Known limitations: at least 4.5 km stripped
  from the coast, a wall at a divide 200 km inland, and the interior's fall
  carried across a wide plateau by a river as large as the Senqu.

## Slices

All numbered slices are done; what remains is in the later passes below.

## Later passes

Agreed to come after the numbered slices.

- **Accuracy pass** (done: A1 to A6). Things the model gets wrong or leaves out
  that change its results, in the order they will be done:
  - **A1. Hillslopes and rock texture** (done). Rivers begin only where enough
    water gathers (a channel-head threshold), with hillslope processes above
    them; slopes steeper than a threshold angle fail as landslides; rock
    varies from place to place within each material. Together these set
    valley spacing, remove the grain of parallel valleys, and should account
    for much of the sharp, spiky look.
  - *Plan review* (done before starting). Changes from the first draft:
    A4 moves ahead of A3, because A3's scenario erupts flood basalt and
    should be built once, with cooling lava; A4's reach uses a physical
    sheet width rather than the drawn one; the shelf may build slightly
    above sea level rather than being clipped, so rock is conserved; after
    A2, check the escarpment's retreat and heights against A1, because
    densities change its isostatic uplift, and recalibrate only if they
    move materially; no part should slow a default step by more than
    about 30% without a reason.
  - **A2. Sediment offshore and loads** (done).
    - *Offshore deposition.* Sediment reaching flooded land no longer
      fills the first sea cell it meets. It spreads over the sea floor by
      marine diffusion, the standard model for shelf and slope building
      (Kaufman et al. 1991; Yuan et al. 2019), with a diffusivity of a few
      hundred m²/yr. The diffusivity is far too large for explicit steps,
      so the step is implicit, solved by conjugate gradients over the sea
      cells. Land cells are no-flux walls; the open-ocean edge takes what
      reaches it. Where supply is heavy a cell can build slightly above sea
      level, as a delta top does, and becomes land, so coasts build out;
      nothing is clipped, so rock stays conserved.
    - *The open ocean's floor.* Ocean edge cells keep a floor that moves
      with the plate, sitting at the lower of that floor and sea level, so
      a rising sea deepens the water over them instead of lifting them.
    - *Densities.* Each material has a bulk density (sediment about 2100,
      sandstone 2450, mudstone 2550, crust 2700, basalt 2900 kg/m³).
      Isostasy responds to the change in mass of each column, not its
      thickness: rock removed, beds added (lava included, replacing today's
      separate lava term), sea and lake water (1030 kg/m³) and ice
      (917 kg/m³). All loads are counted as crust-equivalent thickness, so
      the isostasy setting keeps its meaning (2700/3300, about 0.82, for
      crust over mantle).
    - *Tests.* The implicit marine step against the exact decay of a
      cosine sea floor; a river building a shelf that never rises above
      sea level, with rock conserved; a rising sea loading a rigid plate by
      exactly the water added; sediment counted at its own density.
  - **A3. Rifting** (done). Also fixed on the way: sea-floor spreading
    moves only sediment and weakens with depth, and inland edges reflect
    lava (see Done).
    - *Stretching and cooling* (McKenzie 1978). Each cell has a stretching
      factor beta. During rifting the land sinks at the rate that spreads
      the initial, air-loaded subsidence over the rift period; afterwards
      it sinks as the lithosphere cools, with the textbook constants
      (lithosphere 125 km, crust 35 km, time constant about 63 Myr). Water
      and sediment then load the plate through the existing isostasy, so
      the water-loaded subsidence of the textbook should emerge rather
      than be imposed.
    - *Faults.* Normal faults given as lines on the map with a total throw
      and an active period. The hanging wall sinks and the footwall rises
      by a fraction of that, both fading with distance from the fault
      (a kinematic stand-in for flexural fault-block models).
    - *A coast that opens.* An inland map edge that sinks below sea level
      becomes open ocean, and the sea floods in from it.
    - *Scenario: flood basalt to escarpment.* A Karoo-like plain is buried
      by flood basalt, rifts along its eastern side, breaks up into ocean,
      and is left to erode for the rest of 183 Myr. The escarpment's start
      then emerges instead of being drawn.
    - *Tests.* Subsidence factors against hand-computed textbook values;
      uniform stretching on a strengthless plate under water reproducing
      the water-loaded McKenzie subsidence (computed with the model's own
      densities); fault offsets and their ratio; an edge opening to the
      sea.
    - *Approximations to state.* Cooling during rifting is ignored (thermal
      subsidence starts when rifting ends); the driving subsidence is
      local, while the loads on top bend the plate.
  - **A4. Lava that cools** (done). A flow front stops when it has cooled, where
    its Graetz number falls to about 300 (Pinkerton & Wilson 1994), which
    gives a reach of effusion rate x thickness / (width x thermal
    diffusivity x 300). Lava still erupting once the front has stopped
    thickens the flow behind it, as flood-basalt sheets inflate (Self et
    al. 1996). Flows stop at whichever comes first, cooling or running out
    of lava. The width in the formula is a physical sheet width, a
    setting, not the three cells the model draws a flow across, so reach
    does not depend on the grid. *Tests:* the reach formula; a long flow
    stopping at its cooling length and conserving its volume; faster
    eruptions reaching further.
  - **A5. Glaciers on a smooth ice surface** (done; the erosion law changed
    from this plan, and supercooling and flotation were added; see Done).
    - *Ice surface.* The ice flux is worked out on a coarser grid (a
      quarter of the resolution), along the ice surface rather than the
      bed, with mass balance taken at the ice surface of the last step.
      The coarse thickness comes from Glen's law as now.
    - *Ice in valleys.* On the model grid the ice surface is that smooth
      coarse surface, and thickness is surface minus bed, so ice is
      thickest over valley floors. Within each coarse cell the surface's
      level is set so the fine cells together carry the coarse flux,
      which also stops a gorge from running away by deepening itself.
    - *Erosion.* Sliding speed follows the shallow-ice scaling, so erosion
      grows with thickness to the fourth power, concentrating on valley
      floors (U-shaped troughs, Harbor 1992). It is driven by the ice
      surface's slope, not the bed's, so beds can be overdeepened below
      their outlet. Glacial erodibility scales with each rock's relative
      erodibility.
    - *Debris and rivers.* Rock the ice removes travels to the glacier's
      snout and is released there to the rivers, building outwash. Rivers
      do not cut beneath ice.
    - *Tests.* Fine cells carrying the coarse flux; a V-shaped valley
      becoming U-shaped under ice, measured by the exponent of its
      cross-profile (about 1 for V, toward 2 for glacial troughs); an
      overdeepened basin forming; debris leaving at the snout, with rock
      conserved; no river cutting under ice; the buzzsaw still holding.
  - **A6. Uplift from rifting and the mantle** (done).
    - *Rift-flank uplift by necking* (Braun & Beaumont 1989; Kooi et al.
      1992). A stretching lithosphere thins about a strong level 10 to
      25 km down, the necking depth, so the rift is first pulled down by
      the crust thinned above that level, `z_n (1 - 1/beta)`, far more than
      local isostasy would leave it. The difference from McKenzie's
      subsidence pushes back up as a load on the bending plate. Over a wide
      rift that cancels, leaving the rift floor near McKenzie's subsidence,
      but it is spread over the plate's flexural width, so the rift's
      flanks rise. This uses the existing plate solver: the rift adds that
      load to what the plate already answers.
    - *Mantle-driven uplift.* A set amount over a set period, applied to
      the plate everywhere on the map, land and sea floor alike, as
      dynamic topography is broader than any map. It is held up by mantle
      flow, not by loads, so isostasy does not answer it.
    - *Then* retune the margin scenario: a necking depth within the
      published range, and about a kilometre of uplift in the Late
      Cretaceous (Braun et al. 2014). Check whether an escarpment emerges,
      and compare its height with the Drakensberg's.
    - *Review.*
      - On a strengthless plate the necking load cancels locally, so the
        rift must sink exactly as in A3. The A3 tests stay, and a new one
        checks this.
      - Uniform stretching over the whole map raises no flank.
      - With isostasy off, or a rigid plate, nothing can push the rift back
        up, so the rift falls back to A3's local subsidence.
      - Flank uplift should come out at a few hundred metres to about 2 km,
        as observed at rifted margins; much more would mean the load is
        overstated.
      - Thermal subsidence stays local (an approximation to state).
- **Validation pass** (done: V1 to V5; V6 later). Compare the model with real terrain,
  the Drakensberg first, and calibrate the settings that are guesses.
  - **V1. No more sediment spikes** (done), which would have spoiled the
    statistics.
  - **V2. Reading real terrain** (done). The Copernicus DEM at 90 m
    (GLO-90, free with attribution), eight 1° tiles from 28 to 32°E and 30
    to 28°S: the Lesotho highlands, the escarpment and the KwaZulu-Natal
    coast, about 37 MB. Kept out of git in `data/`; its source,
    attribution and how to fetch it are in `crates/terra-validate`. A
    reader there turns the GeoTIFF tiles into a grid at the model's cell
    size (400 m for the escarpment scenarios), laying each row out at its
    own latitude so distances are true along rows and columns.
  - **V3. Measuring terrain** (done). One code path for real terrain and
    model output, so they are measured alike:
    - the spread of elevations (hypsometry);
    - the spread of slopes;
    - local relief, highest less lowest within 5 km;
    - channel steepness and concavity, fitting slope = k_s A^-theta over
      channel cells, routed by the model's own flow code;
    - valley spacing;
    - a swath profile across the escarpment (mean, highest and lowest
      elevation against distance from the coast), giving the escarpment's
      height, steepness and distance inland.
  - **V4. Comparing** (done; see Done for what fits and what does not).
    The escarpment and margin scenarios against the
    Drakensberg swath, zone by zone (plateau, escarpment, lowland), and
    against published denudation and retreat rates from cosmogenic
    nuclides and thermochronology, to be looked up and cited then.
  - **V5. Calibrating** (done; see Done). Fit the rock resistances to what
    V4 found, with as few settings as will do.
    - *Settings:* two multipliers on erodibility, one for the escarpment's
      cap rocks (the flood basalt and the massive sandstone) and one for
      the weaker mudstones beneath. By the stream-power law a knickpoint
      such as an escarpment's lip wears back at a rate set by the rock it
      cuts at the lip, so retreat should follow the cap; at a given
      erosion rate a channel's slope goes as the inverse of its rock's
      erodibility, so the lowland's steepness should follow the mudstones.
    - *Targets:* retreat now (50 to 95 m/Myr) and since 130 Ma (under
      25 km); the lowland's median slope (0.08) and relief (0.56 km); the
      face (0.10); the land in front (1.8 km); the crest (3.1 km) and
      plateau (2.4 km); lowland erosion (about 10 m/Myr) and summit
      lowering (about 6 m/Myr).
    - *Method:* sweep the two on the escarpment scenario at 256 x 256
      (about five minutes to the present), which shares the rocks with
      the margin; then check the chosen pair once on the margin at
      512 x 512, against the north swath, which was not used to fit.
    - *Not here:* the missing early exhumation of the coast and interior
      needs new scenario elements (a higher early flank, a falling
      interior base level), not tuning; it goes to the scenarios pass.
  - **V6 (later).** The same for the glaciated range, against a glaciated
    landscape (Norway or Patagonia), which needs another download.
  - *Review.*
    - The real escarpment is about 200 km from the coast; the scenario
      maps are 102 km. Compare zone by zone and shape against shape, not
      the whole map.
    - The real landscape had 180 Myr of history the scenarios simplify
      (later uplift pulses, climate changes), so calibrated settings are
      effective values for this model, not measurements. Say so.
    - The Copernicus DEM is a surface model (it includes trees and
      buildings), a few metres at most here, far below the cell size.
    - Steepness and concavity depend on how flow is routed and on the cell
      size, which is why both sides are measured with the same code at the
      same resolution.
- **Speed pass** (done: S1 to S4). Measured first, per phase of a step, in
  ms (16 cores available, one used):

  | | Step | Largest parts |
  |---|---|---|
  | escarpment, 256 | 50 | rivers 25, flow routing 11, landslides 7 |
  | margin, 256 | 106 | sea floor 48, rivers 21, routing 9, landslides 7 |
  | glaciated range, 256 | 124 | rivers 42, sea floor 35, glaciers 19, routing 11 |
  | margin, 512 | 596 | sea floor 334, rivers 109, landslides 46, routing 37 |

  Done so far:
  - **S1. Landslides from the steep links only** (done). The priority
    queue starts only from cells at the foot of a link steeper than the
    threshold, and reaches only the cells it lowers. The result is exactly
    that of settling every cell (a test compares the two at three
    thresholds). Landslides went from 7 ms a step to under 1 at
    256 x 256, and the escarpment's step from 50 ms to 43.
  - **Two faults in the sea-floor solver, found and fixed.** The warm
    start below exposed both. Whether either struck the scenarios before
    is not known, but either could:
    - A limiter could be raised within a pass, even far above 1. The
      limit fitted to a cell sitting on its rock could exceed the one it
      was tightening, and the smaller of two values both above 1 is still
      above 1. Such a cell sends more down its slope than the slope
      allows, and one far above 1 ruins the solve: heights turned to NaN
      within a few steps when the limiters were started from the last
      step's. Limiters now only ever tighten within a step.
    - Where two neighbouring sea cells' estimates were exactly level, each
      took itself for the higher, so their link had one conductance one
      way and another the other. The matrix lost its symmetry, and
      conjugate gradients stalled at its cap of 20,000 iterations. Ties
      now go to the lower index.
    - A test for each.
  - *Tried and dropped: starting the limiters from the last step's.* The
    same few bare slopes are limited step after step, so this looked like
    it would save passes. Made correct, it did not:
    - With limiters free to loosen within a step, the passes oscillate:
      each cell's estimate of what it receives assumes neighbours that are
      about to move.
    - With limits carried over only for cells still bare, loosening only
      between steps, the margin still took all eight passes, and wore away
      0.15 to 0.6 m of rock a step instead of 0.001 to 0.01.
  - Each pass sorts the sea cells by height starting from the last pass's
    order, which a stable sort runs through quickly. It saved little: the
    rest of a limiter pass is memory access scattered by going down the
    slopes in height order.

  What the measurements changed:
  - *The sea floor (S2).* At 512 x 512 it takes 340 ms:
    - 273 in conjugate gradients: 255 iterations in 8 passes, about 1 ms
      each over 103,000 sea cells;
    - 53 in the limiter passes, and 16 setting up.

    Iterations grow only about twice when the map grows four times (117
    at 256, 211 to 255 at 512), so multigrid alone would save perhaps a
    quarter at 512. The cost is the work in each iteration, which is what
    cores can share.
  - *Rivers basin by basin (S3) cannot work with shared flow.* Every
    ridge cell sends water down both sides of its divide, so the drainage
    is one connected network: one basin holds 88 to 100% of the land in
    every scenario.
    - Going wavefront by wavefront would also be exact: each cell once all
      the cells below it are done. But at 256 x 256 there are 160 to 480
      wavefronts, about 140 to 280 cells wide on average, and 1083 at 512:
      far too narrow to share across cores.
    - So the sweeps stay on one core: 94 ms of the rivers' 145 at 512 (on
      the escarpment). Setting the cells up (42 ms) and recording the
      result (10) can be shared.
    - With flow routing's priority queue (37 ms), about 130 ms of a step
      at 512 stays on one core.

  The revised plan, agreed and done:
  - **S2. The sea floor on several cores** (done).
    - Conjugate gradients with a block-Jacobi incomplete-Cholesky
      preconditioner: runs of about 4,096 unknowns, each factored as if
      the rest of the sea were not there, so blocks can be swept on
      separate cores. The products, updates and sums are shared out too.
    - Sums are taken over fixed chunks and the chunks' sums added in order,
      so results depend on the map, not the machine: they are the same to
      the bit on 1 thread and on 16. They differ from before within the
      solver's tolerance: by at most 2 µm in height after 900 steps of the
      margin at 128 x 128.
    - The blocks precondition a little worse: iterations rose by about a
      fifth.
    - *The solve is held back by memory, not by cores.* On this laptop
      (Ryzen 7 5800H, 8 cores, two channels of DDR4-3200), one thread
      already reads about 22 GB/s in it. It ran fastest on 4 to 6 threads,
      2.4 times faster than on one at 256 and 1.6 times at 512, and slower
      again on more. So it runs on a pool of 4 threads of its own.
    - *Tried and dropped:* starting the first pass from the last step's
      change. The first pass, every cell free to send, solves a different
      problem from the limited one the last step ended on: it took 63
      iterations either way.
    - A step in which nothing can move (no supply, every link limited
      shut) skips the solve; it used to iterate to rounding.
  - **S3. River set-up and recording on all cores** (done). Exactly the
    same results. Stream power, each cell's links and its column are laid
    out in pieces of the drainage order, each on its own core; the result
    is recorded cell by cell. The sediment leaving the map is still summed
    in drainage order.
  - **S4. Per-cell loops on all cores** (done). Exactly the same results:
    the column snapshot, rock uplift, the rift's rates, creep (a row at a
    time), isostasy's loads and the surface material. The one sum, the
    mean load, is still taken in cell order. Each cell's beds can now be
    changed on its own core (`Cover::columns`).
  - *Review.* All six scenarios were checked against bit-for-bit records,
    on 1 and 16 threads, and the 113 tests pass. Per step, in ms:

    | | Step before | Step after | Largest parts after |
    |---|---|---|---|
    | escarpment, 256 | 50 | 40 | rivers 22, routing 12 |
    | lava plateau, 256 | | 49 | rivers 22, routing 10, lava 7 |
    | margin, 256 | 106 | 68 | sea floor 31, rivers 16, routing 10 |
    | mountain belt, 256 | | 55 | rivers 37, routing 13 |
    | glaciated range, 256 | 124 | 95 | rivers 36, sea floor 24, glaciers 18, routing 12 |
    | margin, 512 | 596 | 369 | sea floor 200, rivers 92, routing 40 |

    The target, the margin at 512 x 512 under 200 ms a step, is missed: it
    is 1.6 times faster, not 3. What is left is what cores cannot share
    here:
    - the sea floor's eight passes, each a solve held back by memory, and
      its limiter passes (about 50 ms at 512), which go down the slopes
      in height order on one core;
    - the rivers' sweeps (most of their 92 ms at 512) and flow routing's
      priority queue (40 ms), on one core.
  - *Left for later* (backlog): a multigrid preconditioner, which might
    cut the sea floor's iterations several times over at the price of
    more work in each; leaner sea-floor data (each link stored once, from
    one end), which might cut what each iteration reads by about a third;
    and a faster flow routing.

- **Drakensberg refinement pass** (done: R1 to R3). What validation
  (V5) left off: the plateau too smooth on a wide map, the coast's early
  exhumation missing, and the land below the escarpment too low.

  What it draws on:
  - Brown, Summerfield & Gleadow (2002), apatite fission tracks (from the
    abstract):
    - near the coast, at least 4.5 km removed since the margin formed about
      130 Ma, in an Early Cretaceous burst that coincided with breakup;
    - 30 km seaward of the escarpment (the Swartberg borehole),
      3.1 ± 1.2 km since about 91 Ma, 2.1 ± 0.9 km of it at 95 ± 43 m/Myr
      from about 91 to 69 Ma;
    - west of the Lesotho Highlands (the Ladybrand borehole),
      1.7 ± 0.5 km since about 78 Ma, at 82 ± 43 m/Myr from about 78 to
      64 Ma;
    - about 10 m/Myr through much of the Tertiary;
    - the escarpment formed by rivers cutting rapidly seaward of a
      drainage divide that already stood just east of where the escarpment
      is now, and has retreated only 100 to 200 m/Myr since: it did not
      start at the coast and wear back from it.
  - Off KwaZulu-Natal the sea floor began spreading about 125 Ma (the
    continent-ocean boundary in the Natal Valley lies between magnetic
    anomalies M10 and M11; Goodlad et al. 1982), and the margin is rich in
    magma, with thick seaward-dipping basalts (Roche et al. 2022). The
    margin scenario rifts from 180 to 158 Ma, merging the Karoo eruptions
    (183 Ma) with a breakup that came some 50 Myr later.
  - The elevation data (V2): the coast stands 195 km in front of the crest
    on the south swath and 263 km on the north. The margin scenario's
    stands 36 km in front on its 205 km map (512 x 512, rerun after the
    speed pass: crest 3.20 km, land in front 0.62 km).
  - The Clarens sandstone, beneath the basalt, stands at about 1.5 to
    2.1 km where the Little Berg is, and the Little Berg's undulating top
    at about 2 km.

  What it suggests: the land in front is low because the scenario's coast
  is far too close. The stretched crust sinks and lets the sea in almost to
  the foot of the escarpment, so the land 15 to 35 km in front is in
  effect its coastal plain. The coast removes too little because it sits
  on that sinking crust, stretched at the wrong time. All three misses are
  history and geometry, not settings, so nothing is fitted by sweeping.

  The plan:
  - **R1. A margin laid out like the real one** (done; it did not get
    there, and showed why).
    - *What was built.*
      - A Drakensberg margin scenario laid out in kilometres from its east
        edge: the rift and its faults as on the 205 km map, then 200 km of
        land bending down toward the rift from a divide, and the plateau
        behind it. A strip of 1000 x 150 cells (400 x 60 km), like a
        swath. Six runs at a time take about 40 minutes.
      - The bend is the Natal monocline: north of about 31.5°S the Karoo
        basin is folded down toward the east by an east-dipping flexure of
        Early Jurassic age (USGS), taking Beaufort and even Stormberg beds
        below sea level near the coast in Pondoland and Zululand. A later
        review prefers seaward-tilted fault blocks, which at 400 m cells
        come to much the same. It is kinematic, like the faults
        (`rift::Monocline`). How far it drops the land is not published,
        so runs tried 0.5, 1 and 2 km.
      - The plate is 10 km thick here, where the other Karoo scenarios
        use 25. van der Beek et al. (2002), modelling this margin against
        the fission-track data, needed "a relatively low flexural
        rigidity", about 10 km. They also found the margin tectonically
        stable since breakup, and the inland stripping driven by a fall of
        base level, perhaps the Orange River cutting back, 40 to 50 Myr
        after breakup (R2).
      - The rifting keeps its dates, 180 to 158 Ma. When this margin broke
        up is debated: recent work puts the birth of the ocean off
        KwaZulu-Natal at about 165 to 160 Ma (Roche et al.), and older
        readings of the Natal Valley's magnetic anomalies about 133 to
        125 Ma (Goodlad et al. 1982; Tikku et al. 2000).
      - `compare` takes the scenario and a width and height
        (`drakensberg 1000x150`).
    - *What it found, at 0 Ma:*

      | Plate, drop | Coast in front | Crest | Land in front | Face | Off the coast since 130 Ma |
      |---|---|---|---|---|---|
      | 25 km, 0.5 km | 26 km | 2.37 km | 0.29 km | 0.144 | 1.5 km |
      | 25 km, 1 km | 25 km | 1.92 km | 0.19 km | 0.125 | 1.1 km |
      | 25 km, 2 km | 210 km | 2.16 km | 1.57 km | 0.045 | 0.6 km |
      | 10 km, 0.5 km | 25 km | 2.04 km | 0.30 km | 0.127 | 1.2 km |
      | 10 km, 1 km | 40 km | 1.38 km | 0.38 km | 0.071 | 0.8 km |
      | 10 km, 2 km | 139 km | 1.86 km | 1.33 km | 0.043 | 0.3 km |
      | 10 km, 0.5 km, no necking | 54 km | 2.08 km | 0.82 km | 0.088 | 1.0 km |
      | Drakensberg (south swath) | 195 km | 3.08 km | 1.83 km | 0.10 | at least 4.5 km |

      - With the divide far enough inland, the land in front stands as
        high as the real land (1.3 to 1.6 km against 1.8): the
        coast-distance idea holds.
      - But the model makes no wall at an inland divide. With the coastal
        land bent down enough to keep the divide inland, rivers have too
        little height to carve one (a face of 0.04 against 0.10). With it
        bent less, the wall forms beside the coast. It then retreats at
        the slow rate V5 calibrated (60 to 90 m/Myr now), only about
        15 km since 130 Ma. Taking away the rift flank's necking does not
        change that.
      - In every run the coast loses 0.3 to 1.5 km, not 4.5.
    - *Why, as far as it can be told.* Brown et al.'s history needs the
      whole 200 km seaward of the divide cut down fast after breakup (at
      least 4.5 km at the coast; 95 m/Myr 30 km seaward in the Late
      Cretaceous), while the wall stays where it formed. In the model, the
      rocks beneath the red mudstone are one unit. V5 fitted it, as
      resistant as the basalt, to today's slow erosion seaward of the
      escarpment, which is in the hard rocks now exposed there: Natal Group
      sandstone and granite-gneiss. In the Cretaceous the coastal zone was
      cutting through the soft Karoo mudstones above them. One lumped unit
      cannot be soft then and hard now.
    - The scenario keeps a 1 km drop for now.
  - *Trimmed after R1.* The Drakensberg came from events the model does
    not have yet, so the pass aims for as realistic as can be made with what
    it has, not a recreation. It keeps the changes that use the model's own
    mechanisms with published values (R2, R3), and records what needs
    something missing rather than forcing a fit: the coast's 4.5 km, and a
    wall at a divide far inland (Known limitations).
  - **R2. The interior's base level as it was measured** (done).
    - The interior beyond the inland edge now lowers at a steady rate plus
      a dated burst (`Params::inland_burst`, its start and end, like the
      mantle's uplift; `Params::inland_rate` gives the rate for a step, and
      the viewer shows it). A test checks a burst that starts and ends
      part-way through steps.
    - The Karoo scenarios (escarpment, margin, Drakensberg margin) take the
      Ladybrand borehole's history: 82 m/Myr from 78 to 64 Ma, 10 m/Myr
      since, 1.79 km in all since 78 Ma (1.7 ± 0.5 measured). Before 78 Ma
      the borehole does not say; 10 m/Myr there is a guess. It replaces
      V5's steady 20 m/Myr. The burst is van der Beek et al.'s (2002) fall
      of the interior's base level 40 to 50 Myr after breakup.
    - At 0 Ma:

      | | Escarpment, 256 (V5, R2) | Margin, 512 (before, R2) | Drakensberg |
      |---|---|---|---|
      | plateau: median slope | 0.093, 0.099 | 0.054, 0.057 | 0.165 |
      | plateau: median relief | 0.85, 0.88 km | 0.59, 0.59 km | 0.88 km |
      | summit lowering | 4.7, 5.2 m/Myr | 1.4, 1.9 m/Myr | about 6 m/Myr |
      | removed far inland since 78 Ma | (not kept), 0.91 km | 0.13, 0.14 km | 1.7 ± 0.5 km |
      | retreat since 130 Ma | 16, 16.8 km | 18.0, 17.6 km | under 25 km |
      | crest, plateau behind | 2.87, 2.86 km; 2.12, 2.16 km | 3.20, 3.20 km; 2.27, 2.25 km | 3.08, 2.43 km |

    - Where the interior edge is near the plateau (the escarpment's
      102 km map), the plateau's relief now matches, summits lower nearer
      the measured rate, and about half the measured stripping reaches far
      inland. Where it is 94 km away (the margin's 205 km map), nothing
      changes: through the plateau's small rivers, a fall of base level
      that far off does not reach the plateau in 78 Myr. In Lesotho it was
      carried by the Senqu, the Orange River's headwaters, whose catchment
      is far larger than the map (Known limitations).
    - *Retreat.* The escarpment's crest moved 8.8 km in the last 60 Myr,
      about 150 m/Myr, inside the 100 to 200 m/Myr that Brown et al. (2002)
      give for its long-term retreat. Fleming et al.'s 50 to 95 m/Myr is
      for the last 10^4 to 10^6 years. The figure over the last 10 Myr
      alone (80 m/Myr in V5, 160 now) rests on two to four cells of
      movement, so it is noisy.
  - **R3. The rock column as it is in KwaZulu-Natal** (done; replaces the
    old R3 and R4).
    - The rocks beneath the red mudstone, one unit fitted in V5, are now
      KwaZulu-Natal's own, top down (`KWAZULU_NATAL`), in the escarpment,
      margin, lava plateau and Drakensberg margin:

      | Unit | Thickness | Erodibility | Thickness from |
      |---|---|---|---|
      | Molteno sandstone | 100 m | 0.05e-3, as the massive sandstone | 460 to 625 m at most, in the south, thinning north (Catuneanu et al. 2005); an estimate |
      | Beaufort mudstone | 600 m | 0.09e-3, as the red mudstone | no figure for KwaZulu-Natal found; an estimate |
      | Ecca shale | 700 m | 0.09e-3 | Pietermaritzburg 150 to 200 m on average, up to about 400; Vryheid about 250; Volksrust not found |
      | Dwyka tillite | 150 m | 0.04e-3, as dolerite | about 800 m at most, in the south, thinning north; an estimate |
      | Natal Group sandstone | 500 m | 0.03e-3 | at least 1.3 to 2.6 km originally, less now; an estimate |
      | Granite-gneiss | below | 0.025e-3 | |

      The sandstones, tillite and gneiss creep as the strong rocks do. The
      quartzitic sandstone and the gneiss are more resistant than anything
      above them, plausible relative values rather than measurements.
    - At 0 Ma, against R2:

      | | Escarpment, 256 (R2, R3) | Margin, 512 (R2, R3) | Drakensberg |
      |---|---|---|---|
      | crest | 2.86, 2.91 km | 3.20, 3.20 km | 3.08 km |
      | land 15 to 35 km in front | 0.87, 0.73 km | 0.60, 0.56 km | 1.83 km |
      | face over 10 km | 0.127, 0.148 | 0.159, 0.172 | 0.10 |
      | retreat since 130 Ma | 16.8, 17.6 km | 17.6, 20.0 km | under 25 km |
      | lowland: median slope | 0.061, 0.055 | 0.084, 0.081 | 0.077 |
      | lowland: median relief | 0.68, 0.60 km | 0.99, 0.91 km | 0.56 km |
      | lowland erosion now | 7.8, 8.2 m/Myr | 8.7, 7.4 m/Myr | about 10 m/Myr |
      | plateau: median slope, relief | 0.099, 0.103; 0.88, 0.93 km | 0.057, 0.059; 0.59, 0.61 km | 0.165; 0.88 km |
      | summit lowering | 5.2, 5.5 m/Myr | 1.9, 2.0 m/Myr | about 6 m/Myr |
      | removed near the coast since 130 Ma | 0.84, 0.88 km | 1.74, 1.76 km | at least 4.5 km |

    - The real column changes little of what is measured. The lowland's
      relief comes closer, retreat stays within bounds (the escarpment
      still about 150 m/Myr over the last 60 Myr), the face is a little
      steeper and the land in front a little lower. It is kept because the
      rocks are now the real units in their real order, instead of a
      stand-in fitted to the present.
    - The soft rocks do not bring back the coast's 4.5 km. The coastal land
      starts near sea level in every scenario, so there is little to strip:
      that needs a coast that stood high, the history the model lacks.
    - The Drakensberg margin with R3, at 0.5 and 1 km of bending: the wall
      still forms beside the coast (crest 2.12 km, face 0.147, coast 22 km
      in front) or not at all (crest 1.19 km, face 0.063), as in R1. It
      keeps 1 km.
  - *Review.*
    - Every change is a published history or geometry; none is fitted by
      sweeping. A mismatch that is left over is recorded, not tuned away.
    - Fit to the south swath, and hold out the north swath, as in V5.
    - The escarpment scenario shares the Karoo rocks and the interior's
      lowering. Rerun it after R2, so it stays close to its V5 fit, or say
      why it moved.
    - The old 205 km margin's numbers are kept beside the new ones.

- **Scenarios pass** (in progress: C1 done). More starting points, each with
  its settings taken from published values (uplift rates, rock types,
  climate) and cited in the scenario. Each is built with what the model
  has, plus at most one small feature it lacks, and checked against one or
  two published numbers. Whatever a scenario needs that the model does not
  have goes to Known limitations, not into a forced fit.

  The candidates, in a suggested order:
  - **C1. An old range wearing down (the Great Smoky Mountains)** (done).
    - *What was built.*
      - Uplift that stops at a set time (`Params::uplift_end`, with
        `Params::uplift_over` for a step's rate, a test, and a checkbox in
        the viewer).
      - The old-range scenario (`Scenario::OldRange`, in the viewer as
        "old"): a belt of crystalline rock raised from 330 to 260 Ma (the
        Alleghanian orogeny; zircon fission-track ages of 280 to 305 Ma in
        the Blue Ridge), then left to wear down to the present.
        - The plate is 50 km thick (40 to 70 km under the southern
          Appalachians, Stewart & Watts 1997; 51 km on average, Armstrong &
          Watts 2001).
        - Rain is 1.5 m/yr (1.4 in the Smokies' valleys to 2.1 on Clingmans
          Dome).
        - The map's edges are the sea.
      - A `check` command in `terra-validate` that runs the scenario and
        follows its erosion and relief, with erosion averaged over 10 km
        blocks as the cosmogenic samples average it over basins.
    - *Two settings calibrated, not one as planned.* Nothing published ties
      the model's erodibility to these rocks, and how much rock the orogeny
      raised turned out to set how fast the range still wears today. The
      erodibility (0.3e-3) and the uplift (0.18 mm/yr on the axis) were
      fitted, in eleven runs, to the Smokies as they are now:

      | | Model | Great Smoky Mountains |
      |---|---|---|
      | erosion now | 27.1 m/Myr | 25 to 30 m/Myr (Matmon et al. 2003) |
      | the same across the range? | 25.0 to 29.8 m/Myr over 10 km blocks | yes, "spatially homogeneous" |
      | highest point | 2.11 km | 2.03 km (Clingmans Dome) |
      | relief | 1.62 km | about 1.6 km |
      | erosion while the range was built | 100 m/Myr on average, 167 at most | 100 m/Myr or more |
      | erosion in the Jurassic and Cretaceous | 57 m/Myr | about 20 m/Myr (apatite fission tracks) |
      | erosion through the Mesozoic and Cenozoic | 64 m/Myr | about 30 m/Myr (Matmon et al. 2003) |
      | highest point at 260 Ma | 10.2 km | not known; the Himalaya stand 8.8 km |

    - *What it shows.*
      - The range survives: 260 Myr after its uplift stopped it still stands
        2 km high, wearing down evenly, held up as the plate rebounds.
      - But it decays too steeply. The real record is nearly flat, 20 to
        30 m/Myr for 200 Myr; the model's single orogeny wears down at
        110 m/Myr at 230 Ma, 75 at 180 Ma and 56 at 130 Ma.
      - Fitted only to the Mesozoic rate instead (0.15 mm/yr of uplift),
        it wears down at 18 m/Myr today, not 25 to 30.
      - One orogeny decaying cannot give both. Something kept the real range
        wearing at a steady rate: Gallen et al. (2013) found the southern
        Appalachians' relief rejuvenated in the Miocene. Erosion thresholds
        with stochastic floods (in the model, off: slice 6b), which Baldwin
        et al. (2003) proposed for why old ranges last, would also flatten
        the decay, at the cost of a third setting with no published value in
        the model's units (Known limitations).
    - *Also found:* first with inland edges, the plate's rebound lifted
      the edges and so the whole region. The range ended as a plateau
      6.6 km up with no relief. A range draining to the sea needs the sea
      at its edges, as it now has.
  - **C2. Canyons in a layered plateau (the Grand Canyon).** A big river
    from beyond the map crosses flat-lying hard and soft beds as its base
    level falls.
    - *Published:* the river was integrated through the canyon about 5 to
      6 Ma (debated); long-term incision about 160 m/Myr in the east and
      101 m/Myr in the west, steady over millions of years (Crow et al.
      2014); the canyon's beds and their thicknesses are well documented
      (to be cited per bed).
    - *Needs:* a river entering from beyond the map, with the water and
      sediment of its catchment. The Drakensberg pass found the same gap
      (the Senqu); this would let any scenario have one.
    - *Checked:* incision rate; depth about 1.5 km; cliffs in the hard
      beds and slopes in the soft.
  - **C3. A Himalayan front under the monsoon.** A range rising fastest
    over a deep thrust ramp, with moist air from the south and a high, dry
    plateau behind.
    - *Published:* rivers cut up to 10 to 15 mm/yr at the frontal thrust,
      and rock uplift is high over the ramp beneath the High Himalaya, with
      a strong north-south gradient (Lavé & Avouac 2001); rain is strongly
      orographic (Bookhagen & Burbank 2010; the bands to be looked up).
    - *Needs:* nothing new: an uplift pattern, the rain shadow, glaciers.
    - *Checked:* where the rain falls against where the rock rises;
      erosion following uplift rather than rain.
  - **C4. Tilted fault blocks and closed basins (the Basin and Range).**
    Ranges and basins in alternation, an arid climate, basins filling with
    their own sediment and lakes.
    - *Published:* range relief about 1.5 km, ranges about 30 km apart,
      20 to 25 basin-range pairs across 750 km at 40°N; fault slip about
      0.2 to 0.3 mm/yr over the long term, in pulses of 1 to 2 mm/yr
      (Pérouse & Wernicke); rainfall to be looked up.
    - *Needs:* nothing new: the rift's kinematic faults (A3), lakes.
    - *Checked:* relief and spacing; basins filling.
  - **C5. A volcanic island in the trade winds (Kaua'i).** A shield of
    about 4 Myr, built at the start, eroded under rain from 0.5 m/yr on its
    lee shores to 9.5 m/yr near its summit.
    - *Published:* million-year erosion of 8 to 335 t/km²/yr, rising with
      the rain (Ferrier et al. 2013); the island's subsidence to be looked
      up.
    - *Needs:* nothing new to start from a built shield. Missing, and to
      be recorded: lava erupting below sea level, and waves cutting cliffs
      (the Na Pali coast).
    - *Checked:* erosion against rain across the island.
  - *Later:* a glaciated fjord coast, after V6 has calibrated the
    glaciated range and the glacial pits at the map's edge are understood.

  *Review.*
  - Each scenario must run on the viewer's square maps and in the 64-cell
    tests, as all those in `Scenario::ALL` do.
  - The checks use `measure` and, where a published rate is over time, a
    short comparison like `compare`'s. They are checks, not fits: a miss is
    recorded with what would be needed to close it.
  - C1 and C2 each add one model feature; C3, C4 and C5 add none. Any can
    be dropped or reordered.

- **Feature pass: customisable starting conditions.** Choose the starting
  surface, rock layers, map edges, fissures and timings in the viewer rather
  than only picking a built-in scenario. Also choose the map's size and its
  resolution separately, so maps can be bigger: today a scenario fixes the
  cell size, so the grid setting changes how much land is simulated rather
  than how finely. The margin scenario is the first to run out of room
  (its escarpment reaches the map's edge by about 150 Myr; A6). Making
  it change resolution needs a check that results hold up as cells shrink,
  because several things are tied to the cell (rivers begin in every cell,
  lava flows are about three cells wide, a wall narrower than a cell cannot
  be resolved).
- **Climate pass.** Let a global temperature drive the climate instead of
  setting each piece separately, so a warmer world melts its glaciers
  faster:
  - the snowline rising about 150 m per °C, through the atmosphere's
    lapse rate;
  - sea level following the ice on land;
  - rainfall growing about 7% per °C, as warmer air holds more water
    (Clausius-Clapeyron).

  Scenarios could then give a temperature history (a cooling Cenozoic,
  ice-age cycles) and let the rest follow.
- **Display pass.**
  - Dykes that stand out from the basalt they cut.
  - A view of thin surface deposits (currently hidden below 5 m).
  - The snowline drawn on the terrain, and an ice-thickness colour view.
  - The terrain polishing described in the backlog.
  - Lakes drawn as water. The viewer has no notion of lakes: it draws
    cells with large drainage areas as rivers, and the drainage across a
    flat lake surface runs in straight lines to its outlet, so lakes show
    as fans of blue streaks (reported on the lava plateau, where 39% of the
    cells drawn as rivers at 0.95 Myr lie in lakes).
  - A natural-colour view: what the eye would see. Vegetation where rain
    allows, greener where wetter and sparser on steep or high ground; bare
    rock on cliffs; snow and ice above the snowline; water in lakes and the
    sea; sand on beaches and deltas. (The elevation view's green-to-white
    tint reads like this but is only height.)
  - Lava you can see, to discuss when we get here. Some options: flows
    glowing while they erupt and darkening as they cool over a few steps;
    lava coloured by age, so each eruption's sheet stands out; and a cut
    through the ground showing the dykes and sills that fed it.
  - Seeing tectonics on their own. The plate-motion view shows each cell's
    vertical motion now, tectonic and isostatic together. Add views of what
    has built up since the start: rock uplift split into its tectonic part
    (the uplift pattern, rifting, faults, the mantle) and the plate's
    isostatic answer, and the rock worn away. Surface uplift is rock uplift
    less what was worn away (England & Molnar 1990), so the three show what
    tectonics did and what erosion undid. Also a switch that pauses the
    surface processes, so the land moves by tectonics alone.
  - A way to get close: fly freely over the terrain, or walk it in third
    person at human scale, so its size can be felt as well as seen (the
    idea comes from city builders that let you walk your own town). It
    needs the terrain drawn in finer detail close to the camera, and
    something of known size beside you.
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
- Lateral tectonic motion: plates and fault blocks moving sideways (A3's
  faults only move up and down).
- A threshold hillslope angle that depends on the rock, so that glacial
  troughs in strong rock keep steep walls (A5).
- Lakes filling in streaks. Water and sediment cross a lake along the
  routing's straight paths over its flat surface, so a lake's floor fills
  along those lines instead of from its inlets outward as a delta. Seen
  on the lava plateau, where lava dams many valleys (lakes cover 18% of the
  map at 0.95 Myr).
- Glacial pits on the glaciated range's southern shelf. At the glacial
  maximum, around 440 to 455 kyr with the sea 113 to 119 m down, the ice
  spreads onto the shelf near the south edge (5 to 10 cells in). Within
  the 5 kyr step in which it arrives, it cuts pockets 280 to 735 m deep
  into a floor that stood near sea level: one cell went from -82 to
  -817 m under 247 m of ice. They are pockets, not troughs, with
  neighbours hundreds of metres shallower.
  - That is 56 to 147 mm/yr, against 10 to 100 mm/yr under the large, fast
    glaciers of south-east Alaska, the fastest glacial erosion measured
    (Hallet et al. 1996).
  - The rivers fill the pockets again once the ice retreats.
  - To check: the step being long next to how fast the ice advances; a
    fixed edge, where there may be no lip to climb (what limits
    overdeepening, A5); and soft shelf sediment.
  - Seen during the speed pass; there before it.
- Erosion thresholds with stochastic floods on the old range (C1; to try
  later). C1 wears down two to three times too fast through the Mesozoic.
  Thresholds, which Baldwin et al. (2003) proposed for why old ranges last,
  would slow erosion as relief falls and so flatten the decay. The model
  has them (slice 6b, off by default), but the threshold has no published
  value in the model's units, so it would be a third calibrated setting.
- Speed, after the speed pass: a multigrid preconditioner for the sea
  floor, leaner sea-floor data (each link stored once), and faster flow
  routing. See the speed pass for what each might give. The sea floor's
  four threads were chosen on the laptop. On the workstation (Intel
  i7-14700K, DDR5), measure them again.
- Computing on the GPU (asked about after the speed pass; not planned
  yet). The laptop has an NVIDIA RTX 3060 Laptop GPU beside its integrated
  Radeon, with up to 336 GB/s of memory bandwidth, six to seven times its
  main memory's. The workstation has an RTX 4070 Ti Super: 16 GB and
  about 672 GB/s.
  - *Where it would help:* the sea floor's solve, which memory holds back
    (200 ms of the margin's 369 at 512 x 512), perhaps several times over.
    Flexure and the rain, solved by FFT, would gain less. The margin at
    512 might come down to about 200 ms a step.
  - *Where it would not:* the rivers' sweeps and flow routing, which go
    cell after cell in drainage order, and the rock lookups, which follow
    each column's own list of beds.
  - *What it needs:*
    - double precision, since the solve works to a part in 10^10.
      WGSL, the shader language of the viewer's `wgpu`, has 64-bit floats
      only as a native extension, and consumer NVIDIA cards run them at
      1/64 speed, enough for a solve that memory holds back;
    - a preconditioner that runs in parallel, since incomplete Cholesky
      sweeps cell after cell (multigrid or a polynomial one);
    - sums in a fixed order, so runs stay reproducible;
    - the CPU solve kept for machines without a suitable GPU.
- Painting uplift and rock with the mouse.
- Recording time-lapses; saving and loading runs.

## Known limitations

- The old range (scenarios pass, C1). Two settings are calibrated to the
  Smokies as they are now, the rock's erodibility and how much rock the
  orogeny raised, so today's numbers are fitted, not predicted. Its
  history decays too steeply: erosion in the Mesozoic two to three times
  the 20 to 30 m/Myr measured. The real range kept wearing at a steady
  rate, which a single orogeny cannot give. The Miocene rejuvenation of its
  relief (Gallen et al. 2013), or erosion thresholds with stochastic floods
  (Baldwin et al. 2003), might. Nothing but erosion limits how high a range
  grows: the orogeny's peaks reach 10 km.
- The Drakensberg (refinement pass). The model can make it only as far as
  its own processes go. Missing, and so not matched:
  - *At least 4.5 km off the coast, and a wall at a divide 200 km inland.*
    Seven runs of the Drakensberg margin (R1) put the divide inland or the
    wall in place, never both, and stripped the coast of 0.3 to 1.5 km.
    Candidates for what is missing: the Early Cretaceous opening of the
    Natal Valley, a transform-margin history; magma added beneath this
    magma-rich margin (underplating); and the climate's changes since.
  - *The interior's fall reaching across a wide plateau.* The Senqu, the
    Orange River's headwaters, carried it across Lesotho; its catchment
    lies far beyond any map the model runs, so the plateau's rivers are
    small and the fall stays near the inland edge.
- Rock resistances in the scenarios are plausible relative values, not
  measurements. The red mudstone beneath the escarpment's cap and
  hillslope creep were fitted to the Drakensberg (V5): they are effective
  values for this model at 400 m cells, and the soft rocks' creep is fifty
  times what is measured on single slopes. The rocks beneath are
  KwaZulu-Natal's units (refinement pass R3), but several of their
  thicknesses are estimates and the hardest rocks' resistances guesses.
  The interior's lowering is the history measured in a borehole (R2). The
  mountain belt's and glaciated range's rocks are still guesses (V6).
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
- Lava (A4): a flow's cooling reach uses a sheet width and an effusion
  rate that are settings, and the model still draws each flow about three
  cells wide whatever the cell size. Viscosity, and flows breaking out
  sideways once the front stops, are not modelled; the extra lava inflates
  the flow evenly along its path.
- Lava: inland edges reflect lava, on the assumption that the lava field
  carries on beyond them, so as much flows in as out (A3).
- Rifting (A3): uniform McKenzie stretching with textbook constants.
  Cooling during rifting is ignored (thermal subsidence starts when rifting
  ends). Without necking, stretching drives subsidence locally while the
  loads on top bend the plate. With it (A6), the necking depth is a single
  number for the whole rift, chosen within the published range; flank
  uplift is sensitive to it (10 km gives about a kilometre in the margin
  scenario, 15 km nearly three). There is no magmatic underplating or flow
  of the lower crust. Faults are kinematic: vertical motion only, a set
  throw, and a set share for the footwall. The mantle-driven uplift is a
  set amount over a set period, the same everywhere, not a model of the
  mantle. The margin scenario's map, 102 km across at 256 x 256, is far
  narrower than a real margin and the plate beneath it: its escarpment
  reaches the west edge by about 150 Myr, after which the edge stands as a
  wall over 4 km high. Use 256 or larger, and read the last 30 Myr with
  that in mind; choosing the map's size apart from its resolution
  (feature pass) is the fix.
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
  - Lava plateau at 4 Myr: the plate sinks 1083 m in the north, 1035 m
    mid-map and 982 m at the southern margin, against 1034 m everywhere for
    a rigid plate. The margin ends 582 m up (586 m rigid). Since A3 the
    inland edge reflects lava, so the pile is fairly even: about 1.3 km in
    the north and middle, 0.9 km at the margin.
- The map is extended by mirror images of itself when solving for bending.
  That stands in for unknown surroundings, and is least true at a coast,
  where the real neighbour is an ocean basin collecting sediment.
- One density ratio is used for every load. Mantle density, Young's modulus
  and Poisson's ratio are fixed constants.
- Dykes are real but hard to see in the lava plateau: they are the same
  colour family as the basalt they cut and are buried by later flows.
- Offshore (A2, A3): marine diffusion moves sediment only; bare rock is not
  worn away, so there are no wave-cut platforms. The depth over which it
  weakens (100 m) and what is left far below that (1%) are plausible
  choices, not calibrations. There is one diffusivity for all grain sizes,
  no slope failure or turbidity currents underwater, and no compaction
  (sediment keeps its deposited density). Water loads use one density for
  sea and lake water. Isostasy answers loads one step late.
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
- Glaciers (A5):
  - The ice is vertically averaged (shallow-ice), so it cannot resolve the
    cross-section of a valley, where real basal stress is least in a V's
    apex and greatest on its lower walls (Harbor 1992). Averaging the
    stress over two ice thicknesses gives erosion that varies smoothly
    across the floor, so troughs round out. Landslides then hold their
    walls at the 33° threshold angle, gentler than real trough walls in
    strong rock (often 40 to 60°), so in the scenarios troughs are broad,
    round-floored V's rather than steep-walled U's. A threshold angle that
    depends on the rock would help (backlog).
  - The coupling length (two ice thicknesses), the supercooling ratio
    (1.5) and the sliding factor (2) are within published ranges but not
    calibrated.
  - Debris is released over the ice cell where a glacier ends, about a
    kilometre across; there are no moraines.
  - Floating ice is not modelled beyond ceasing to erode.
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
- Speed: with river sediment and shared flow on, a step takes 40 to 95 ms
  at 256 x 256 depending on the scenario, and 369 ms for the margin at
  512 x 512 (an 8-core laptop on mains power; about twice that on
  battery). More while lava is erupting. An erosion threshold makes a
  step about 2.5 times slower, because the river law has to be solved by
  Newton's method instead of in closed form. The per-cell work is shared
  between cores (speed pass); the rivers' sweeps and flow routing run on
  one, and the sea floor on four, held back by memory.
- The GNU toolchain on Windows links a C maths library whose `ln`, `exp`
  and `pow` are about ten times slower than usual; the hot paths use the
  pure-Rust `libm` crate instead.
