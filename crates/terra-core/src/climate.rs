//! Rain and the rain shadow.
//!
//! When moist air is driven up a mountain it cools, its vapour condenses, and
//! the windward slope gets rain; coming down the far side it warms and dries.
//! The linear theory of Smith & Barstad (2004) turns that into a filter on
//! the terrain: split the terrain `h` into waves, and each wave of
//! wavenumber `(k, l)` contributes precipitation
//!
//! ```text
//!                 Cw * i*sigma * h(k, l)
//! P(k, l) = ------------------------------------------------,  sigma = U k + V l
//!           (1 - i m Hw) (1 + i sigma tau_c) (1 + i sigma tau_f)
//! ```
//!
//! The numerator is the condensation forced by the terrain lifting the air.
//! The three factors below it are the thinning of that lifting with height
//! through the moist layer (depth `Hw`), the time cloud water takes to turn
//! into rain or snow (`tau_c`), and the time that takes to fall (`tau_f`),
//! during which the wind carries it downstream.
//!
//! That is the rain rate while such weather lasts. The long-term mean used
//! by the rivers is a background rate plus the storm pattern weighted by the
//! fraction of the time it prevails, with a small floor.

use crate::coarse;
use crate::Grid;

pub const SECONDS_PER_YEAR: f64 = 3.156e7;
/// Rainfall the scenarios' rock erodibilities are calibrated for, m/yr.
pub const REFERENCE_PRECIPITATION: f64 = 1.0;

const GRAVITY: f64 = 9.81;
const LATENT_HEAT: f64 = 2.5e6; // J/kg
const GAS_VAPOUR: f64 = 461.0; // J/(kg K)
const GAS_DRY_AIR: f64 = 287.0; // J/(kg K)
const HEAT_CAPACITY: f64 = 1004.0; // J/(kg K)
const SURFACE_PRESSURE: f64 = 1.0e5; // Pa
const WATER_DENSITY: f64 = 1000.0; // kg/m³

/// Least mean precipitation anywhere, m/yr. The linear theory can take more
/// rain out of descending air than it holds; real deserts still get a little.
pub const DRIEST: f64 = 0.02;

/// Most coarse cells along either side of the map.
const MAX_COARSE: usize = 64;

/// The air during rain-bearing weather.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Atmosphere {
    /// Temperature at sea level, K.
    pub temperature: f64,
    /// Rate at which the air cools with height, K/m.
    pub lapse_rate: f64,
    /// Moist buoyancy frequency, 1/s: how strongly the air resists being
    /// lifted.
    pub moist_stability: f64,
    /// Time for cloud water to turn into rain or snow, s.
    pub conversion_time: f64,
    /// Time for rain or snow to reach the ground, s.
    pub fallout_time: f64,
}

impl Default for Atmosphere {
    /// Mid-latitude storm values in the range Smith & Barstad use.
    fn default() -> Self {
        Self {
            temperature: 285.0,
            lapse_rate: 5.8e-3,
            moist_stability: 0.005,
            conversion_time: 1000.0,
            fallout_time: 1000.0,
        }
    }
}

impl Atmosphere {
    /// Saturation vapour pressure at sea level, Pa (Bolton 1980).
    fn saturation_pressure(&self) -> f64 {
        let celsius = self.temperature - 273.15;
        611.2 * (17.67 * celsius / (celsius + 243.5)).exp()
    }

    /// Rate at which rising saturated air cools, K/m.
    fn moist_adiabatic_lapse_rate(&self) -> f64 {
        let t = self.temperature;
        let e = self.saturation_pressure();
        let mixing = 0.622 * e / (SURFACE_PRESSURE - e);
        GRAVITY * (1.0 + LATENT_HEAT * mixing / (GAS_DRY_AIR * t))
            / (HEAT_CAPACITY + LATENT_HEAT * LATENT_HEAT * mixing / (GAS_VAPOUR * t * t))
    }

    /// `Cw`: water condensed per unit of lifting, kg/m³.
    pub fn uplift_sensitivity(&self) -> f64 {
        let vapour_density = self.saturation_pressure() / (GAS_VAPOUR * self.temperature);
        vapour_density * self.moist_adiabatic_lapse_rate() / self.lapse_rate
    }

    /// `Hw`: depth of the moist layer, m.
    pub fn vapour_scale_height(&self) -> f64 {
        GAS_VAPOUR * self.temperature * self.temperature / (LATENT_HEAT * self.lapse_rate)
    }
}

/// The long-term rain climate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rain {
    /// Rain that falls regardless of terrain, m/yr.
    pub background: f64,
    /// Speed of the rain-bearing wind, m/s.
    pub wind_speed: f64,
    /// Compass bearing the wind blows from, degrees (90 = from the east).
    pub wind_from: f64,
    /// Fraction of the time that weather prevails.
    pub storm_fraction: f64,
}

impl Rain {
    /// The wind as grid velocities: `x` runs east, `y` runs south.
    pub fn wind(&self) -> (f64, f64) {
        let bearing = self.wind_from.to_radians();
        (-self.wind_speed * bearing.sin(), self.wind_speed * bearing.cos())
    }
}

#[derive(Clone, Copy)]
struct Complex {
    re: f64,
    im: f64,
}

impl Complex {
    fn mul(self, o: Complex) -> Complex {
        Complex { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re }
    }

    fn div(self, o: Complex) -> Complex {
        let d = o.re * o.re + o.im * o.im;
        Complex { re: (self.re * o.re + self.im * o.im) / d, im: (self.im * o.re - self.re * o.im) / d }
    }
}

/// The filter of the module header for one wave: precipitation rate in
/// kg/(m² s) per metre of terrain, as (real, imaginary) parts.
pub fn transfer(k: f64, l: f64, wind: (f64, f64), air: &Atmosphere) -> (f64, f64) {
    let sigma = wind.0 * k + wind.1 * l;
    if sigma == 0.0 {
        // Air moving along the wave's crests is not lifted.
        return (0.0, 0.0);
    }
    let hw = air.vapour_scale_height();
    let ratio = (air.moist_stability * air.moist_stability - sigma * sigma) / (sigma * sigma);
    let horizontal = k * k + l * l;
    // 1 - i m Hw, with the vertical wavenumber m chosen so that waves carry
    // energy upward (m takes the sign of sigma) or, when the air is forced
    // faster than it can oscillate, decay with height.
    let lifting = if ratio > 0.0 {
        let m = sigma.signum() * (ratio * horizontal).sqrt();
        Complex { re: 1.0, im: -m * hw }
    } else {
        Complex { re: 1.0 + (-ratio * horizontal).sqrt() * hw, im: 0.0 }
    };
    let conversion = Complex { re: 1.0, im: sigma * air.conversion_time };
    let fallout = Complex { re: 1.0, im: sigma * air.fallout_time };
    let source = Complex { re: 0.0, im: air.uplift_sensitivity() * sigma };
    let out = source.div(lifting.mul(conversion).mul(fallout));
    (out.re, out.im)
}

/// In-place fast Fourier transform of a complex sequence whose length is a
/// power of two. Forward uses `exp(-i ...)`; inverse includes the `1/n`.
pub fn fft(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    assert!(n.is_power_of_two() && im.len() == n);
    let mut j = 0;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2;
    while len <= n {
        let angle = sign * 2.0 * std::f64::consts::PI / len as f64;
        let (step_re, step_im) = (angle.cos(), angle.sin());
        for start in (0..n).step_by(len) {
            let (mut w_re, mut w_im) = (1.0, 0.0);
            for k in 0..len / 2 {
                let (a, b) = (start + k, start + k + len / 2);
                let (t_re, t_im) = (re[b] * w_re - im[b] * w_im, re[b] * w_im + im[b] * w_re);
                re[b] = re[a] - t_re;
                im[b] = im[a] - t_im;
                re[a] += t_re;
                im[a] += t_im;
                (w_re, w_im) = (w_re * step_re - w_im * step_im, w_re * step_im + w_im * step_re);
            }
        }
        len <<= 1;
    }
    if inverse {
        for value in re.iter_mut().chain(im.iter_mut()) {
            *value /= n as f64;
        }
    }
}

/// Transform every row, then every column, of a `px` by `py` field.
fn fft2(re: &mut [f64], im: &mut [f64], px: usize, py: usize, inverse: bool) {
    for row in 0..py {
        fft(&mut re[row * px..(row + 1) * px], &mut im[row * px..(row + 1) * px], inverse);
    }
    let (mut col_re, mut col_im) = (vec![0.0; py], vec![0.0; py]);
    for col in 0..px {
        for row in 0..py {
            col_re[row] = re[row * px + col];
            col_im[row] = im[row * px + col];
        }
        fft(&mut col_re, &mut col_im, inverse);
        for row in 0..py {
            re[row * px + col] = col_re[row];
            im[row * px + col] = col_im[row];
        }
    }
}

/// Storm precipitation rate, kg/(m² s), over terrain `h` (metres) that
/// repeats with period `px` by `py` cells of `spacing` metres. It is the
/// departure from the background: positive where air is lifted, negative
/// where it descends.
pub fn storm_response(
    h: &[f64],
    px: usize,
    py: usize,
    spacing: f64,
    wind: (f64, f64),
    air: &Atmosphere,
) -> Vec<f64> {
    assert_eq!(h.len(), px * py);
    let mut re = h.to_vec();
    let mut im = vec![0.0; px * py];
    fft2(&mut re, &mut im, px, py, false);
    let wavenumber = |index: usize, n: usize| {
        let signed = if index <= n / 2 { index as f64 } else { index as f64 - n as f64 };
        2.0 * std::f64::consts::PI * signed / (n as f64 * spacing)
    };
    for row in 0..py {
        for col in 0..px {
            let i = row * px + col;
            let (t_re, t_im) = transfer(wavenumber(col, px), wavenumber(row, py), wind, air);
            (re[i], im[i]) = (re[i] * t_re - im[i] * t_im, re[i] * t_im + im[i] * t_re);
        }
    }
    fft2(&mut re, &mut im, px, py, true);
    re
}

/// Computes long-term mean precipitation over a model grid.
pub struct Orography {
    cx: usize,
    cy: usize,
    px: usize,
    py: usize,
    coarse: Vec<f64>,
    padded: Vec<f64>,
}

impl Orography {
    pub fn new(grid: &Grid) -> Self {
        let (cx, cy) = (grid.nx.min(MAX_COARSE), grid.ny.min(MAX_COARSE));
        // Room around the map at least as wide as the map, so that rain
        // carried downwind off one edge does not come back in at the other.
        let (px, py) = ((2 * cx).next_power_of_two(), (2 * cy).next_power_of_two());
        Self { cx, cy, px, py, coarse: vec![0.0; cx * cy], padded: vec![0.0; px * py] }
    }

    /// Fill `out` with mean precipitation in m/yr over surface `z`.
    pub fn precipitation(
        &mut self,
        grid: &Grid,
        z: &[f64],
        rain: &Rain,
        air: &Atmosphere,
        out: &mut [f64],
    ) {
        let (cx, cy, px, py) = (self.cx, self.cy, self.px, self.py);
        coarse::average(grid.nx, grid.ny, z, cx, cy, &mut self.coarse);
        let mean = self.coarse.iter().sum::<f64>() / self.coarse.len() as f64;

        // Set the map in the middle of a larger field. Beyond its edges the
        // terrain carries on at the edge's height and eases to the mean, so
        // nothing abrupt is added and the field can repeat without a seam.
        let (ox, oy) = ((px - cx) / 2, (py - cy) / 2);
        let ease = |cell: usize, offset: usize, size: usize| {
            let beyond = if cell < offset {
                offset - cell
            } else if cell >= offset + size {
                cell + 1 - (offset + size)
            } else {
                return (cell - offset, 1.0);
            };
            let fade = 0.5 * (1.0 + (std::f64::consts::PI * beyond as f64 / offset as f64).cos());
            (if cell < offset { 0 } else { size - 1 }, fade)
        };
        for row in 0..py {
            let (j, fade_y) = ease(row, oy, cy);
            for col in 0..px {
                let (i, fade_x) = ease(col, ox, cx);
                let edge = self.coarse[j * cx + i].max(0.0);
                self.padded[row * px + col] = mean + (edge - mean) * fade_x * fade_y;
            }
        }

        let spacing = grid.nx as f64 * grid.dx / cx as f64;
        let storm = storm_response(&self.padded, px, py, spacing, rain.wind(), air);
        let to_metres_per_year = SECONDS_PER_YEAR / WATER_DENSITY * rain.storm_fraction;
        for j in 0..cy {
            for i in 0..cx {
                let rate = storm[(j + oy) * px + i + ox] * to_metres_per_year;
                self.coarse[j * cx + i] = (rain.background + rate).max(DRIEST);
            }
        }
        coarse::interpolate(cx, cy, &self.coarse, grid.nx, grid.ny, out);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_transform_round_trips_and_finds_a_single_wave() {
        let n = 64;
        let signal: Vec<f64> = (0..n)
            .map(|i| 3.0 + 2.0 * (2.0 * std::f64::consts::PI * 5.0 * i as f64 / n as f64).cos())
            .collect();
        let (mut re, mut im) = (signal.clone(), vec![0.0; n]);
        fft(&mut re, &mut im, false);
        // A constant of 3 and a cosine of amplitude 2 with five cycles.
        assert!((re[0] - 3.0 * n as f64).abs() < 1.0e-9);
        assert!((re[5] - n as f64).abs() < 1.0e-9 && (re[n - 5] - n as f64).abs() < 1.0e-9);
        for (k, value) in re.iter().enumerate() {
            if ![0, 5, n - 5].contains(&k) {
                assert!(value.abs() < 1.0e-9 && im[k].abs() < 1.0e-9);
            }
        }
        fft(&mut re, &mut im, true);
        for i in 0..n {
            assert!((re[i] - signal[i]).abs() < 1.0e-12 && im[i].abs() < 1.0e-12);
        }
    }

    #[test]
    fn the_atmosphere_constants_are_in_the_published_range() {
        let air = Atmosphere::default();
        // Smith & Barstad quote a moist layer 2 to 3 km deep and an uplift
        // sensitivity of a few thousandths to a hundredth of a kg/m³.
        let hw = air.vapour_scale_height();
        assert!((2000.0..3000.0).contains(&hw), "Hw = {hw}");
        let cw = air.uplift_sensitivity();
        assert!((0.004..0.012).contains(&cw), "Cw = {cw}");
    }

    /// Over terrain that is a single wave, the rain is the same wave scaled
    /// and shifted exactly as the transfer function says.
    #[test]
    fn a_wave_of_terrain_gets_the_analytic_rain_pattern() {
        let (px, py, spacing) = (128, 32, 1500.0);
        let air = Atmosphere::default();
        for (cycles, wind) in [(2.0, (12.0, 0.0)), (5.0, (12.0, 0.0)), (3.0, (-8.0, 3.0))] {
            let k = 2.0 * std::f64::consts::PI * cycles / (px as f64 * spacing);
            let h: Vec<f64> =
                (0..px * py).map(|i| 400.0 * (k * (i % px) as f64 * spacing).cos()).collect();
            let rain = storm_response(&h, px, py, spacing, wind, &air);
            let (t_re, t_im) = transfer(k, 0.0, wind, &air);
            for i in 0..px * py {
                let x = (i % px) as f64 * spacing;
                let expected = 400.0 * (t_re * (k * x).cos() - t_im * (k * x).sin());
                assert!(
                    (rain[i] - expected).abs() < 1.0e-12,
                    "{cycles} cycles, cell {i}: {} vs {expected}",
                    rain[i]
                );
            }
        }
    }

    #[test]
    fn a_ridge_is_wet_to_windward_and_dry_in_its_lee() {
        let (px, py, spacing) = (256, 16, 1000.0);
        let crest = 128.0;
        let h: Vec<f64> = (0..px * py)
            .map(|i| {
                let d = ((i % px) as f64 - crest) * spacing / 15_000.0;
                1500.0 * (-0.5 * d * d).exp()
            })
            .collect();
        // Wind from the west: air climbs the western slope.
        let rain = storm_response(&h, px, py, spacing, (10.0, 0.0), &Atmosphere::default());
        let row = &rain[..px];
        let wettest = (0..px).max_by(|&a, &b| row[a].total_cmp(&row[b])).unwrap();
        let driest = (0..px).min_by(|&a, &b| row[a].total_cmp(&row[b])).unwrap();
        assert!(row[wettest] > 0.0 && row[driest] < 0.0);
        assert!((wettest as f64) < crest, "wettest at cell {wettest}, crest at {crest}");
        assert!((driest as f64) > crest, "driest at cell {driest}, crest at {crest}");
        // Rain takes time to form and fall, so the wettest place is downwind
        // of the steepest climb (15 km west of the crest), toward the crest.
        assert!(wettest as f64 > crest - 15.0, "wettest at cell {wettest}");
        // Lifting and sinking cancel over the whole ridge.
        let total: f64 = row.iter().sum();
        assert!(total.abs() < 1.0e-9 * row[wettest] * px as f64);
        // A plausible storm rate: a few millimetres an hour at most.
        let peak_mm_per_hour = row[wettest] * 3600.0;
        assert!((0.5..20.0).contains(&peak_mm_per_hour), "{peak_mm_per_hour} mm/h");
    }

    #[test]
    fn flat_land_gets_the_background_rain_and_no_more() {
        let grid = Grid::new(100, 80, 500.0);
        let z = vec![350.0; grid.len()];
        let rain = Rain { background: 0.8, wind_speed: 10.0, wind_from: 90.0, storm_fraction: 0.05 };
        let mut out = vec![0.0; grid.len()];
        Orography::new(&grid).precipitation(&grid, &z, &rain, &Atmosphere::default(), &mut out);
        for value in out {
            assert!((value - 0.8).abs() < 1.0e-9);
        }
    }

    #[test]
    fn the_wind_bearing_follows_the_compass() {
        let rain = |from: f64| Rain { background: 1.0, wind_speed: 10.0, wind_from: from, storm_fraction: 0.05 };
        // From the east: blowing west, toward lower x.
        let (u, v) = rain(90.0).wind();
        assert!((u + 10.0).abs() < 1.0e-9 && v.abs() < 1.0e-9);
        // From the north: blowing south, toward higher y.
        let (u, v) = rain(0.0).wind();
        assert!(u.abs() < 1.0e-9 && (v - 10.0).abs() < 1.0e-9);
    }

    #[test]
    fn a_range_casts_a_rain_shadow_on_the_map() {
        // A north-south range in the middle of the map, wind from the east.
        let grid = Grid::new(128, 96, 800.0);
        let z: Vec<f64> = (0..grid.len())
            .map(|i| {
                let d = ((i % 128) as f64 - 64.0) * 800.0 / 12_000.0;
                200.0 + 1800.0 * (-0.5 * d * d).exp()
            })
            .collect();
        let rain = Rain { background: 0.7, wind_speed: 10.0, wind_from: 90.0, storm_fraction: 0.05 };
        let mut out = vec![0.0; grid.len()];
        Orography::new(&grid).precipitation(&grid, &z, &rain, &Atmosphere::default(), &mut out);
        let band = |from: usize, to: usize| {
            let cells: Vec<f64> =
                (0..grid.len()).filter(|i| (from..to).contains(&(i % 128))).map(|i| out[i]).collect();
            cells.iter().sum::<f64>() / cells.len() as f64
        };
        let (lee, windward) = (band(40, 60), band(68, 88));
        assert!(windward > 1.3 * 0.7, "the windward slope should be wetter: {windward} m/yr");
        assert!(lee < 0.8 * 0.7, "the lee should be drier: {lee} m/yr");
        assert!(out.iter().all(|&p| p >= 0.0));
    }
}
