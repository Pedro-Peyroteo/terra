# terra-validate

Comparing the model with real terrain (the validation pass in
`ROADMAP.md`): reading elevation data, gridding it as the model grids its
maps, and measuring landscapes, real and modelled, with the same code.

## Elevation data

The Drakensberg comparison uses the Copernicus DEM at 90 m (GLO-90), from
the AWS Open Data registry (`copernicus-dem-90m` bucket). It is not kept in
git: put the tiles in `data/copernicus-glo90/` at the workspace root. Tests
that need them skip themselves when the folder is missing.

The eight tiles, one degree on a side and named for their south-west
corner, cover 28 to 32°E and 30 to 28°S: the northern Lesotho highlands,
the Drakensberg escarpment, the KwaZulu-Natal midlands and the coast
(about 37 MB in all).

```text
https://copernicus-dem-90m.s3.amazonaws.com/<name>/<name>.tif
<name> = Copernicus_DSM_COG_30_<S30|S29>_00_<E028|E029|E030|E031>_00_DEM
```

Each is a GeoTIFF of 1200 x 1200 32-bit elevations (3 arc-seconds),
compressed with deflate and the floating-point predictor; its georeference
is the model tie point and pixel scale tags.

Attribution, as the licence requires: produced using Copernicus WorldDEM-90
© DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018,
provided under COPERNICUS by the European Union and ESA; all rights
reserved.

The Copernicus DEM is a surface model: it includes trees and buildings,
which in this region add at most a few metres, far below the model's
400 m cells.

## Measuring

`measure` runs the same measures on real terrain or a model run, zone by
zone across the escarpment (plateau, escarpment, lowland):

```text
cargo run --release -p terra-validate --bin measure -- drakensberg [north|south]
cargo run --release -p terra-validate --bin measure -- model <escarpment|margin> <size> <Myr> [seed]
```

The Drakensberg swaths run 360 km east from 28°E, 60 km from north to
south (from 28.7°S or 29.3°S), at the model's 400 m cells. What is measured
and how is described in `src/measure.rs`.

## Comparing

`compare` runs a scenario through its history and sets it against the
Drakensberg: the escarpment's position over time, the rock removed since
130, 91, 78 and 10 Ma where published studies measured it, and the
present-day landscape zone by zone:

```text
cargo run --release -p terra-validate --bin compare -- <escarpment|margin> <size> [seed] [cap] [lowland]
    [threshold] [creep] [cap-creep] [interior]
```

The optional settings after the seed override the scenario's, for
calibration: multipliers on the cap rocks' and the mudstones' erodibility,
the landslide threshold slope, hillslope creep (m²/yr), the cap rocks'
creep multiplier and the interior's lowering (m/Myr). The last line of
the output sums the run up on one line, for sweeps.

The published values and their sources are listed in `src/bin/compare.rs`.
The margin scenario needs 512 x 512 to keep its escarpment on the map to
the present (about 30 minutes).
