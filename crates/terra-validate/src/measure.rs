//! Measuring terrain, real or modelled, with the same code, so that the two
//! can be compared.
//!
//! A [`Terrain`] is a grid of elevations with a mask of the land: the sea is
//! left out (and its floor should be given at sea level, as the real data
//! give it). Measures:
//!
//! * **Spreads** of elevation, slope and local relief over the land, or over
//!   a zone of it: their mean and percentiles.
//! * **Slope** is the gradient's magnitude by central differences.
//! * **Local relief** is the highest less the lowest elevation within a
//!   square window, a set distance either side (rounded to whole cells).
//! * **Channels.** Flow is routed down the steepest descent by the model's
//!   own code, leaving through the map's edges and the sea. Channel cells
//!   are those draining more than a set area; their slope against drainage
//!   area is fitted as `S = k_s A^-theta` (Flint's law), giving the
//!   concavity `theta` and, at a reference concavity of 0.45, the
//!   normalised steepness `k_sn`, the median of `S A^0.45` (Wobus et al.
//!   2006). Drainage density is the channels' length per unit area, and
//!   hillslope length the mean distance water runs from a land cell to the
//!   nearest channel.
//! * **Swath profile and escarpment.** The mean, highest and lowest land
//!   elevation in each column (the maps run west to east across an
//!   escarpment that trends north-south), and from it the escarpment's
//!   crest, the heights above and below it, the steepness of its face and
//!   its distance from the coast.

use std::fmt;
use terra_core::flow::Routing;
use terra_core::{Flow, Grid};

/// Elevations on a grid, rows running south, with the land marked.
pub struct Terrain {
    pub nx: usize,
    pub ny: usize,
    /// Cell size, m.
    pub dx: f64,
    pub z: Vec<f64>,
    pub land: Vec<bool>,
}

impl Terrain {
    /// Real terrain: elevations with the sea at or below zero, as the
    /// Copernicus DEM gives it.
    pub fn from_heights(nx: usize, ny: usize, dx: f64, z: Vec<f64>) -> Self {
        let land = z.iter().map(|&h| h > 0.0).collect();
        Self { nx, ny, dx, z, land }
    }

    /// A model's map, its sea floor raised to the sea surface so that it
    /// is measured as the real data would show it.
    pub fn from_model(model: &terra_core::Model) -> Self {
        let level = model.sea_level;
        let z = (0..model.grid.len()).map(|i| if model.sea[i] { level } else { model.z[i] }).collect();
        let land = model.sea.iter().map(|&s| !s).collect();
        Self { nx: model.grid.nx, ny: model.grid.ny, dx: model.grid.dx, z, land }
    }

    pub fn len(&self) -> usize {
        self.nx * self.ny
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Land cells in the columns from `from` to `to` (exclusive).
    pub fn zone(&self, from: usize, to: usize) -> Vec<bool> {
        (0..self.len()).map(|i| self.land[i] && (from..to).contains(&(i % self.nx))).collect()
    }

    /// Slope at each cell, m/m: the gradient by central differences (one
    /// sided at the edges).
    pub fn slopes(&self) -> Vec<f64> {
        let (nx, ny) = (self.nx, self.ny);
        let at = |x: usize, y: usize| self.z[y * nx + x];
        let mut out = Vec::with_capacity(self.len());
        for y in 0..ny {
            for x in 0..nx {
                let (xl, xr) = (x.saturating_sub(1), (x + 1).min(nx - 1));
                let (yu, yd) = (y.saturating_sub(1), (y + 1).min(ny - 1));
                let gx = (at(xr, y) - at(xl, y)) / ((xr - xl) as f64 * self.dx);
                let gy = (at(x, yd) - at(x, yu)) / ((yd - yu) as f64 * self.dx);
                out.push((gx * gx + gy * gy).sqrt());
            }
        }
        out
    }

    /// Local relief at each cell, m: highest less lowest elevation within
    /// `radius` metres either side, in a square window clipped at the map's
    /// edges.
    pub fn relief(&self, radius: f64) -> Vec<f64> {
        let r = (radius / self.dx).round() as usize;
        let (high, low) = (window(&self.z, self.nx, self.ny, r, f64::max), window(&self.z, self.nx, self.ny, r, f64::min));
        high.iter().zip(&low).map(|(h, l)| h - l).collect()
    }

    /// Flow routed down the steepest descent, leaving through the map's
    /// edges and the sea.
    pub fn route(&self) -> Flow {
        let grid = Grid::new(self.nx, self.ny, self.dx);
        let base: Vec<bool> = (0..self.len())
            .map(|i| {
                let (x, y) = (i % self.nx, i / self.nx);
                !self.land[i] || x == 0 || y == 0 || x == self.nx - 1 || y == self.ny - 1
            })
            .collect();
        let mut flow = Flow::new(self.len());
        flow.route(&grid, &self.z, &base, 1.0, Routing::Steepest);
        flow
    }

    /// Channel measures over the land in `zone`, channels being cells that
    /// drain more than `channel_area` m².
    pub fn channels(&self, zone: &[bool], channel_area: f64) -> Channels {
        let flow = self.route();
        let channel: Vec<bool> = (0..self.len()).map(|i| self.land[i] && flow.area[i] >= channel_area).collect();
        // Slope against area along the channels, leaving out lakes and
        // flats.
        let mut points = Vec::new();
        let mut length = 0.0;
        for i in 0..self.len() {
            let r = flow.receiver[i] as usize;
            if !zone[i] || !channel[i] || r == i {
                continue;
            }
            length += flow.dist[i];
            let slope = (self.z[i] - self.z[r]) / flow.dist[i];
            if !flow.lake[i] && slope > MIN_SLOPE {
                points.push((flow.area[i], slope));
            }
        }
        let (concavity, steepness) = fit_flint(&points);
        let mut normalised: Vec<f64> = points.iter().map(|&(a, s)| s * a.powf(REFERENCE_CONCAVITY)).collect();
        normalised.sort_by(f64::total_cmp);
        let ksn = if normalised.is_empty() { f64::NAN } else { normalised[normalised.len() / 2] };
        // Distance along the flow to the nearest channel, from the outlets
        // up; cells whose water leaves the map before meeting a channel are
        // left out.
        let mut to_channel = vec![f64::INFINITY; self.len()];
        for &i in &flow.stack {
            let i = i as usize;
            let r = flow.receiver[i] as usize;
            to_channel[i] = if channel[i] {
                0.0
            } else if r == i {
                f64::INFINITY
            } else {
                to_channel[r] + flow.dist[i]
            };
        }
        let hillslopes: Vec<f64> = (0..self.len())
            .filter(|&i| zone[i] && !channel[i] && to_channel[i].is_finite())
            .map(|i| to_channel[i])
            .collect();
        let area = zone.iter().filter(|&&z| z).count() as f64 * self.dx * self.dx;
        Channels {
            cells: points.len(),
            concavity,
            steepness,
            ksn,
            drainage_density: length / area.max(1.0) * 1000.0,
            hillslope_length: hillslopes.iter().sum::<f64>() / hillslopes.len().max(1) as f64,
        }
    }

    /// The escarpment, row by row. Each row's profile is smoothed over
    /// 5 km; the face is where it falls most over 10 km, the crest the
    /// highest point within 15 km behind the start of that fall, and the
    /// coast the first sea cell in front of the crest, or the map's east
    /// edge (the model's coasts are often an edge held at sea level). Read
    /// row by row, an escarpment that runs at an angle to the columns is
    /// not smeared out as a swath's mean would smear it.
    pub fn escarpment(&self) -> Escarpment {
        let km = |m: f64| ((m / self.dx).round() as usize).max(1);
        let (nx, w) = (self.nx, km(10_000.0));
        let mut e = Escarpment::default();
        let (mut heights, mut plateaus, mut belows) = (Vec::new(), Vec::new(), Vec::new());
        let (mut faces, mut coasts, mut inland) = (Vec::new(), Vec::new(), Vec::new());
        if nx <= w {
            return e;
        }
        for y in 0..self.ny {
            let row: Vec<f64> = (0..nx).map(|x| self.z[y * nx + x]).collect();
            let r = km(2500.0);
            let smooth: Vec<f64> = (0..nx)
                .map(|x| {
                    let (a, b) = (x.saturating_sub(r), (x + r).min(nx - 1));
                    row[a..=b].iter().sum::<f64>() / (b - a + 1) as f64
                })
                .collect();
            let fall = |x: usize| smooth[x] - smooth[x + w];
            let start = (0..nx - w).max_by(|&a, &b| fall(a).total_cmp(&fall(b))).unwrap();
            let behind = start.saturating_sub(km(15_000.0));
            let crest = (behind..=start).max_by(|&a, &b| smooth[a].total_cmp(&smooth[b])).unwrap();
            let coast = (crest..nx).find(|&x| !self.land[y * nx + x]).unwrap_or(nx - 1);
            let mean = |a: usize, b: usize| {
                let a = a.min(nx);
                let b = b.min(coast.max(a)).min(nx);
                if b > a { row[a..b].iter().sum::<f64>() / (b - a) as f64 } else { f64::NAN }
            };
            e.crests.push(crest);
            e.coasts.push(coast);
            heights.push(smooth[crest]);
            plateaus.push(mean(0, crest.saturating_sub(km(5000.0))));
            belows.push(mean(crest + km(15_000.0), crest + km(35_000.0)));
            faces.push(fall(start) / (w as f64 * self.dx));
            coasts.push((coast - crest) as f64 * self.dx);
            inland.push(crest as f64 * self.dx);
        }
        e.crest_height = median(heights);
        e.plateau = median(plateaus);
        e.below = median(belows);
        e.face = median(faces);
        e.to_coast = median(coasts);
        e.inland = median(inland);
        e
    }

    /// Land cells of each row between `from` and `to` metres in front of
    /// that row's crest (negative is behind it), stopping at the row's
    /// coast.
    pub fn zone_by_crest(&self, e: &Escarpment, from: f64, to: f64) -> Vec<bool> {
        let mut mask = vec![false; self.len()];
        for (y, (&crest, &coast)) in e.crests.iter().zip(&e.coasts).enumerate() {
            let at = |m: f64| (crest as f64 + m / self.dx).round().clamp(0.0, self.nx as f64) as usize;
            for x in at(from)..at(to).min(coast + 1) {
                let i = y * self.nx + x;
                mask[i] = self.land[i];
            }
        }
        mask
    }

    /// Mean, highest and lowest land elevation in each column, and the
    /// share of each column that is land.
    pub fn swath(&self) -> Swath {
        let mut swath = Swath { dx: self.dx, ..Default::default() };
        for x in 0..self.nx {
            let column: Vec<f64> = (0..self.ny).map(|y| y * self.nx + x).filter(|&i| self.land[i]).map(|i| self.z[i]).collect();
            swath.land.push(column.len() as f64 / self.ny as f64);
            if column.is_empty() {
                swath.mean.push(0.0);
                swath.high.push(0.0);
                swath.low.push(0.0);
            } else {
                swath.mean.push(column.iter().sum::<f64>() / column.len() as f64);
                swath.high.push(column.iter().cloned().fold(f64::MIN, f64::max));
                swath.low.push(column.iter().cloned().fold(f64::MAX, f64::min));
            }
        }
        swath
    }
}

/// Least channel slope fitted: gentler reaches are flats left by filling.
const MIN_SLOPE: f64 = 1.0e-4;
/// Reference concavity for the normalised steepness (Wobus et al. 2006).
pub const REFERENCE_CONCAVITY: f64 = 0.45;

/// Running maximum or minimum over a square window of `r` cells either
/// side, clipped at the edges: one pass along rows, then one along columns.
fn window(z: &[f64], nx: usize, ny: usize, r: usize, pick: fn(f64, f64) -> f64) -> Vec<f64> {
    let mut rows = vec![0.0; z.len()];
    for y in 0..ny {
        for x in 0..nx {
            let (a, b) = (x.saturating_sub(r), (x + r).min(nx - 1));
            rows[y * nx + x] = (a..=b).map(|u| z[y * nx + u]).reduce(pick).unwrap();
        }
    }
    let mut out = vec![0.0; z.len()];
    for y in 0..ny {
        for x in 0..nx {
            let (a, b) = (y.saturating_sub(r), (y + r).min(ny - 1));
            out[y * nx + x] = (a..=b).map(|v| rows[v * nx + x]).reduce(pick).unwrap();
        }
    }
    out
}

/// Fit `S = k_s A^-theta` to channel points: the median log slope in bins a
/// tenth of a decade of area wide (bins of fewer than five points are left
/// out), then a straight line through them. Returns `(theta, k_s)`.
fn fit_flint(points: &[(f64, f64)]) -> (f64, f64) {
    let mut bins: std::collections::BTreeMap<i64, Vec<f64>> = std::collections::BTreeMap::new();
    for &(a, s) in points {
        bins.entry((a.log10() * 10.0).floor() as i64).or_default().push(s.log10());
    }
    let mut line = Vec::new();
    for (bin, mut slopes) in bins {
        if slopes.len() < 5 {
            continue;
        }
        slopes.sort_by(f64::total_cmp);
        line.push(((bin as f64 + 0.5) / 10.0, slopes[slopes.len() / 2]));
    }
    if line.len() < 3 {
        return (f64::NAN, f64::NAN);
    }
    let k = line.len() as f64;
    let (sx, sy) = line.iter().fold((0.0, 0.0), |(a, b), &(x, y)| (a + x, b + y));
    let (sxx, sxy) = line.iter().fold((0.0, 0.0), |(a, b), &(x, y)| (a + x * x, b + x * y));
    let gradient = (k * sxy - sx * sy) / (k * sxx - sx * sx);
    let intercept = (sy - gradient * sx) / k;
    (-gradient, 10f64.powf(intercept))
}

/// Mean and percentiles of a set of values.
#[derive(Clone, Copy, Debug, Default)]
pub struct Spread {
    pub mean: f64,
    pub p05: f64,
    pub p25: f64,
    pub p50: f64,
    pub p75: f64,
    pub p95: f64,
}

impl Spread {
    /// The spread of `values` over the cells marked in `mask`.
    pub fn of(values: &[f64], mask: &[bool]) -> Self {
        let mut v: Vec<f64> = values.iter().zip(mask).filter(|(_, &m)| m).map(|(&x, _)| x).collect();
        if v.is_empty() {
            return Self::default();
        }
        v.sort_by(f64::total_cmp);
        let at = |p: f64| v[((v.len() - 1) as f64 * p).round() as usize];
        Self {
            mean: v.iter().sum::<f64>() / v.len() as f64,
            p05: at(0.05),
            p25: at(0.25),
            p50: at(0.5),
            p75: at(0.75),
            p95: at(0.95),
        }
    }
}

impl fmt::Display for Spread {
    /// Values to one decimal place, or to the formatter's precision.
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let p = f.precision().unwrap_or(1);
        write!(
            f,
            "mean {:7.p$} | 5% {:7.p$}  25% {:7.p$}  50% {:7.p$}  75% {:7.p$}  95% {:7.p$}",
            self.mean, self.p05, self.p25, self.p50, self.p75, self.p95
        )
    }
}

/// Channel measures (see the module notes).
#[derive(Clone, Copy, Debug)]
pub struct Channels {
    /// Channel cells used in the fit.
    pub cells: usize,
    pub concavity: f64,
    /// `k_s` of the fit, with area in m².
    pub steepness: f64,
    /// Normalised steepness at the reference concavity, m^0.9.
    pub ksn: f64,
    /// Channel length per area, km per km².
    pub drainage_density: f64,
    /// Mean distance from a land cell to the nearest channel, m.
    pub hillslope_length: f64,
}

impl fmt::Display for Channels {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(
            f,
            "concavity {:.2}, k_sn {:.0} m^0.9 ({} channel cells), drainage density {:.2} km/km², hillslope length {:.0} m",
            self.concavity, self.ksn, self.cells, self.drainage_density, self.hillslope_length
        )
    }
}

/// Column profiles across the map.
#[derive(Clone, Debug, Default)]
pub struct Swath {
    pub dx: f64,
    pub mean: Vec<f64>,
    pub high: Vec<f64>,
    pub low: Vec<f64>,
    /// Share of each column that is land.
    pub land: Vec<f64>,
}

/// An escarpment facing east, read row by row (see
/// [`Terrain::escarpment`]) and summarised by the median over the rows.
#[derive(Clone, Debug, Default)]
pub struct Escarpment {
    /// For each row: the column of the crest, and of the coast.
    pub crests: Vec<usize>,
    pub coasts: Vec<usize>,
    /// Medians over the rows: the crest's height; the mean height of the
    /// row more than 5 km behind the crest, and from 15 to 35 km in front
    /// of it, m.
    pub crest_height: f64,
    pub plateau: f64,
    pub below: f64,
    /// The face's fall over the 10 km where the row falls most, m/m.
    pub face: f64,
    /// Distance from the crest to the coast, m.
    pub to_coast: f64,
    /// Distance from the map's west edge to the crest, m.
    pub inland: f64,
}

impl Swath {
    /// The mean profile averaged over `width` metres.
    pub fn smoothed(&self, width: f64) -> Vec<f64> {
        let r = ((width / self.dx) / 2.0).round() as usize;
        let n = self.mean.len();
        (0..n)
            .map(|x| {
                let (a, b) = (x.saturating_sub(r), (x + r).min(n - 1));
                self.mean[a..=b].iter().sum::<f64>() / (b - a + 1) as f64
            })
            .collect()
    }
}

impl fmt::Display for Escarpment {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(
            f,
            "crest {:.0} m, {:.0} km from the west edge; plateau behind {:.0} m, land 15-35 km in front {:.0} m; \
             face {:.3} over 10 km; coast {:.0} km in front",
            self.crest_height,
            self.inland / 1000.0,
            self.plateau,
            self.below,
            self.face,
            self.to_coast / 1000.0
        )
    }
}

/// The middle value of a set, leaving out what is not finite (NaN if
/// nothing is left).
fn median(mut v: Vec<f64>) -> f64 {
    v.retain(|x| x.is_finite());
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}

/// Everything measured on one terrain, zone by zone across its escarpment.
pub struct Report {
    pub escarpment: Escarpment,
    pub zones: Vec<Zone>,
}

/// Measures over one zone of the land.
pub struct Zone {
    pub name: &'static str,
    /// Land cells in the zone.
    pub cells: usize,
    pub elevation: Spread,
    pub slope: Spread,
    pub relief: Spread,
    pub channels: Channels,
}

/// Channel cells drain at least this area, m², in reports.
pub const CHANNEL_AREA: f64 = 1.0e6;
/// Local relief in reports: within this distance either side, m.
pub const RELIEF_RADIUS: f64 = 5000.0;

impl Report {
    /// Measure a terrain whose escarpment faces east, zone by zone, each
    /// row by its own crest: the plateau more than 5 km behind the crest,
    /// the escarpment within 10 km of it, and the lowland from 15 km in
    /// front of it to the coast.
    pub fn of(t: &Terrain) -> Self {
        let escarpment = t.escarpment();
        let slopes = t.slopes();
        let relief = t.relief(RELIEF_RADIUS);
        let far = 1.0e9;
        let zones = [("plateau", -far, -5000.0), ("escarpment", -10_000.0, 10_000.0), ("lowland", 15_000.0, far)]
            .into_iter()
            .map(|(name, from, to)| {
                let mask = t.zone_by_crest(&escarpment, from, to);
                Zone {
                    name,
                    cells: mask.iter().filter(|&&m| m).count(),
                    elevation: Spread::of(&t.z, &mask),
                    slope: Spread::of(&slopes, &mask),
                    relief: Spread::of(&relief, &mask),
                    channels: t.channels(&mask, CHANNEL_AREA),
                }
            })
            .collect();
        Self { escarpment, zones }
    }
}

impl fmt::Display for Report {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        writeln!(f, "escarpment: {}", self.escarpment)?;
        for zone in &self.zones {
            writeln!(f, "{} ({} land cells):", zone.name, zone.cells)?;
            writeln!(f, "  elevation, m   {}", zone.elevation)?;
            writeln!(f, "  slope, m/m     {:.3}", zone.slope)?;
            writeln!(f, "  relief, m      {}", zone.relief)?;
            writeln!(f, "  channels       {}", zone.channels)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn terrain(nx: usize, ny: usize, dx: f64, f: impl Fn(f64, f64) -> f64) -> Terrain {
        let z = (0..nx * ny).map(|i| f((i % nx) as f64 * dx, (i / nx) as f64 * dx)).collect();
        Terrain::from_heights(nx, ny, dx, z)
    }

    /// On a plane rising 0.1 to the east the slope is 0.1 everywhere, and
    /// the relief within 4 km (ten cells) either side is 0.1 x 8 km away
    /// from the edges.
    #[test]
    fn a_plane_has_its_slope_and_relief() {
        let t = terrain(100, 60, 400.0, |x, _| 10.0 + 0.1 * x);
        assert!(t.slopes().iter().all(|&s| (s - 0.1).abs() < 1.0e-9));
        let relief = t.relief(4000.0);
        assert!((relief[30 * 100 + 50] - 0.1 * 8000.0).abs() < 1.0e-6, "{}", relief[30 * 100 + 50]);
        let all = vec![true; t.len()];
        assert!((Spread::of(&t.slopes(), &all).p50 - 0.1).abs() < 1.0e-9);
    }

    /// A landscape built to obey Flint's law, `S = 20 A^-0.45` on every
    /// cell along its own flow, gives back that concavity and steepness.
    #[test]
    fn a_landscape_built_on_flints_law_gives_it_back() {
        let (nx, ny, dx) = (120, 120, 400.0);
        // Any rough surface gives a drainage network to build on.
        let rough = terrain(nx, ny, dx, |x, y| 1000.0 + 0.002 * (x + y) + 30.0 * ((x * 0.0013).sin() * (y * 0.0017).cos()));
        let flow = rough.route();
        let mut z = vec![0.0; nx * ny];
        for &i in &flow.stack {
            let i = i as usize;
            let r = flow.receiver[i] as usize;
            z[i] = if r == i { 1.0 } else { z[r] + 20.0 * flow.area[i].powf(-0.45) * flow.dist[i] };
        }
        let t = Terrain::from_heights(nx, ny, dx, z);
        let all = t.land.clone();
        let channels = t.channels(&all, 1.0e6);
        assert!((channels.concavity - 0.45).abs() < 0.05, "{channels}");
        assert!((channels.ksn / 20.0 - 1.0).abs() < 0.1, "{channels}");
        assert!(channels.cells > 100);
    }

    /// A plateau 2 km high, a face falling 1.5 km over 10 km, a lowland at
    /// 500 m and then the sea, with the escarpment running at an angle to
    /// the columns: read row by row, each part comes back.
    #[test]
    fn rows_read_an_escarpment_at_an_angle() {
        let profile = |x: f64| {
            if x < 40_000.0 {
                2000.0
            } else if x < 50_000.0 {
                2000.0 - 0.15 * (x - 40_000.0)
            } else if x < 90_000.0 {
                500.0
            } else {
                0.0
            }
        };
        // The escarpment shifts 0.5 km east every row: 30 km over the map.
        let t = terrain(300, 60, 400.0, |x, y| profile(x - 1.25 * y));
        let e = t.escarpment();
        assert!((e.plateau - 2000.0).abs() < 1.0 && (e.crest_height - 2000.0).abs() < 1.0, "{e}");
        assert!((e.below - 500.0).abs() < 1.0, "{e}");
        // Smoothing over 5 km softens a face 10 km wide a little.
        assert!(e.face > 0.12 && e.face <= 0.15, "{e}");
        // The crest of the smoothed profile sits up to 2.5 km behind the
        // break of slope, which is 50 km from the coast.
        assert!((e.to_coast - 50_000.0).abs() < 3_000.0, "{e}");
        // Each row's crest follows the escarpment.
        assert!(e.crests[59] > e.crests[0] + 60, "{} to {}", e.crests[0], e.crests[59]);
    }

    /// A model's map is measured as real data would show it: its sea floor
    /// at the sea surface and out of the land.
    #[test]
    fn a_model_map_is_measured_with_its_sea_at_sea_level() {
        let mut model = terra_core::Scenario::BasaltToEscarpment.build(64, 64, 2);
        while model.time < 26.0e6 {
            model.step();
        }
        let t = Terrain::from_model(&model);
        let sea = (0..t.len()).filter(|&i| model.sea[i]).count();
        assert!(sea > 0, "the margin should have a sea by now");
        for i in 0..t.len() {
            assert_eq!(t.land[i], !model.sea[i]);
            if model.sea[i] {
                assert_eq!(t.z[i], model.sea_level);
            }
        }
    }
}
