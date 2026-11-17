//! Floods and the threshold for moving a river's bed.
//!
//! A river does not cut its bed all the time. Most days the flow is too weak
//! to shift the cobbles lying on it, and nothing happens; the cutting is done
//! by the floods that are strong enough. So what matters over geological time
//! is not only the mean flow but how often, and by how much, it is exceeded.
//!
//! This is the stochastic-threshold model of Tucker & Bras (2000) and Lague
//! et al. (2005). On a day when the flow is `Q` times its mean, the river
//! cuts at
//!
//! ```text
//! I = K' Q^gamma - Psi      (or not at all, if that is negative)
//! ```
//!
//! and `Q` varies from day to day following an inverse gamma distribution
//! with shape `k`: small `k` means flashy rivers with rare great floods,
//! large `k` means steady ones. Averaging `I` over that distribution gives the
//! long-term rate in closed form,
//!
//! ```text
//! E = x P(k + 1 - gamma, s) - Psi P(k + 1, s),   s = k (x / (Psi F))^(1/gamma)
//! ```
//!
//! where `x = K (A/A0)^m S^n` is the rate there would be with no threshold
//! (what the model used before), `P` is the regularised incomplete gamma
//! function, and `F = k^gamma Gamma(k + 1 - gamma) / Gamma(k + 1)`. With no
//! threshold `E = x` exactly. Well above the threshold `E` tends to
//! `x - Psi`; well below it only the rarest floods count and `E` falls away
//! as `x^((k + 1) / gamma)`.

use crate::maths;

/// Natural log of the gamma function (Lanczos approximation).
pub fn ln_gamma(x: f64) -> f64 {
    const COEFFICIENTS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        // Reflection, for arguments the series does not cover.
        let pi = std::f64::consts::PI;
        return (pi / (pi * x).sin()).ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let mut sum = COEFFICIENTS[0];
    for (i, c) in COEFFICIENTS.iter().enumerate().skip(1) {
        sum += c / (x + i as f64);
    }
    let t = x + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + sum.ln()
}

/// Regularised lower incomplete gamma function `P(a, x)`: the probability
/// that a gamma-distributed number of shape `a` is below `x`.
pub fn gamma_p(a: f64, x: f64) -> f64 {
    assert!(a > 0.0, "shape must be positive");
    if x <= 0.0 {
        return 0.0;
    }
    let front = (-x + a * x.ln() - ln_gamma(a)).exp();
    if x < a + 1.0 {
        // Power series.
        let mut term = 1.0 / a;
        let mut sum = term;
        for n in 1..500 {
            term *= x / (a + n as f64);
            sum += term;
            if term < sum * 1.0e-16 {
                break;
            }
        }
        (sum * front).min(1.0)
    } else {
        // Continued fraction for the upper tail (modified Lentz).
        const TINY: f64 = 1.0e-300;
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / TINY;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..500 {
            let an = -(i as f64) * (i as f64 - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < TINY {
                d = TINY;
            }
            c = b + an / c;
            if c.abs() < TINY {
                c = TINY;
            }
            d = 1.0 / d;
            let step = d * c;
            h *= step;
            if (step - 1.0).abs() < 1.0e-16 {
                break;
            }
        }
        (1.0 - front * h).clamp(0.0, 1.0)
    }
}

/// Range and resolution of the lookup table, in `ln(x / Psi)`.
const TABLE_MIN: f64 = -14.0;
const TABLE_MAX: f64 = 14.0;
const TABLE_SIZE: usize = 2048;

/// The long-term river erosion law for a given flood climate and threshold.
#[derive(Clone, Debug)]
pub struct FloodLaw {
    /// `Psi`, m/yr. Zero means no threshold.
    threshold: f64,
    variability: f64,
    discharge_exponent: f64,
    /// `ln(E / Psi)` and `ln(dE/dx)` at evenly spaced `ln(x / Psi)`.
    ln_rate: Vec<f64>,
    ln_slope: Vec<f64>,
}

impl FloodLaw {
    /// No threshold: every flow cuts, and the law is the plain stream-power
    /// law.
    pub fn none() -> Self {
        Self {
            threshold: 0.0,
            variability: 1.0,
            discharge_exponent: 1.0,
            ln_rate: Vec::new(),
            ln_slope: Vec::new(),
        }
    }

    /// `threshold` is `Psi` in m/yr; `variability` is the shape `k` of the
    /// flood distribution; `discharge_exponent` is `gamma`, which must be
    /// below `k + 1` for the mean to exist and is reduced if it is not.
    pub fn new(threshold: f64, variability: f64, discharge_exponent: f64) -> Self {
        if threshold <= 0.0 {
            return Self::none();
        }
        let k = variability.max(0.01);
        let gamma = discharge_exponent.clamp(0.1, k + 0.99);
        let ln_f = gamma * k.ln() + ln_gamma(k + 1.0 - gamma) - ln_gamma(k + 1.0);
        let mut law = Self {
            threshold,
            variability: k,
            discharge_exponent: gamma,
            ln_rate: Vec::with_capacity(TABLE_SIZE),
            ln_slope: Vec::with_capacity(TABLE_SIZE),
        };
        for i in 0..TABLE_SIZE {
            let ln_xi = TABLE_MIN + (TABLE_MAX - TABLE_MIN) * i as f64 / (TABLE_SIZE - 1) as f64;
            let (rate, slope) = exact(ln_xi.exp(), k, gamma, ln_f);
            law.ln_rate.push(rate.max(f64::MIN_POSITIVE).ln());
            law.ln_slope.push(slope.max(f64::MIN_POSITIVE).ln());
        }
        law
    }

    /// Whether this law matches the given settings (so it need not be rebuilt).
    pub fn matches(&self, threshold: f64, variability: f64, discharge_exponent: f64) -> bool {
        if threshold <= 0.0 {
            return self.threshold == 0.0;
        }
        let k = variability.max(0.01);
        self.threshold == threshold
            && self.variability == k
            && self.discharge_exponent == discharge_exponent.clamp(0.1, k + 0.99)
    }

    #[inline]
    pub fn is_none(&self) -> bool {
        self.threshold == 0.0
    }

    /// Long-term erosion rate, and its derivative, where the rate without a
    /// threshold would be `x` (m/yr).
    #[inline]
    pub fn rate(&self, x: f64) -> (f64, f64) {
        if self.threshold == 0.0 {
            return (x, 1.0);
        }
        if x <= 0.0 {
            return (0.0, 0.0);
        }
        let ln_xi = maths::ln(x / self.threshold);
        if ln_xi >= TABLE_MAX {
            // Far above the threshold every flow cuts.
            return (x - self.threshold, 1.0);
        }
        let step = (TABLE_MAX - TABLE_MIN) / (TABLE_SIZE - 1) as f64;
        if ln_xi <= TABLE_MIN {
            // Far below it, the tail of the flood distribution: a power law.
            let power = (self.variability + 1.0) / self.discharge_exponent;
            let below = ln_xi - TABLE_MIN;
            return (
                self.threshold * maths::exp(self.ln_rate[0] + power * below),
                maths::exp(self.ln_slope[0] + (power - 1.0) * below),
            );
        }
        let position = (ln_xi - TABLE_MIN) / step;
        let i = (position as usize).min(TABLE_SIZE - 2);
        let t = position - i as f64;
        let rate = self.ln_rate[i] + (self.ln_rate[i + 1] - self.ln_rate[i]) * t;
        let slope = self.ln_slope[i] + (self.ln_slope[i + 1] - self.ln_slope[i]) * t;
        (self.threshold * maths::exp(rate), maths::exp(slope))
    }
}

/// The closed form of the module header, in units of the threshold: the rate
/// `E / Psi` and its slope `dE/dx` at `xi = x / Psi`.
fn exact(xi: f64, k: f64, gamma: f64, ln_f: f64) -> (f64, f64) {
    let s = k * ((xi.ln() - ln_f) / gamma).exp();
    let above = gamma_p(k + 1.0 - gamma, s);
    let rate = xi * above - gamma_p(k + 1.0, s);
    (rate.max(0.0), above)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_gamma_functions_match_known_values() {
        // Gamma(5) = 24, Gamma(1/2) = sqrt(pi), Gamma(0.2) = 4.5908437...
        assert!((ln_gamma(5.0) - 24f64.ln()).abs() < 1.0e-12);
        assert!((ln_gamma(0.5) - std::f64::consts::PI.sqrt().ln()).abs() < 1.0e-12);
        assert!((ln_gamma(0.2).exp() - 4.590_843_711_998_803).abs() < 1.0e-10);
        // P(1, x) = 1 - exp(-x); P(2, x) = 1 - (1 + x) exp(-x).
        for x in [0.01, 0.5, 1.0, 1.9, 2.1, 7.0, 40.0] {
            assert!((gamma_p(1.0, x) - (1.0 - (-x as f64).exp())).abs() < 1.0e-13, "P(1, {x})");
            let exact = 1.0 - (1.0 + x) * (-x as f64).exp();
            assert!((gamma_p(2.0, x) - exact).abs() < 1.0e-13, "P(2, {x})");
        }
        // P(1/2, x) = erf(sqrt(x)); erf(1) = 0.8427007929497149.
        assert!((gamma_p(0.5, 1.0) - 0.842_700_792_949_714_9).abs() < 1.0e-13);
        assert_eq!(gamma_p(3.0, 0.0), 0.0);
        assert!((gamma_p(3.0, 200.0) - 1.0).abs() < 1.0e-15);
    }

    #[test]
    fn without_a_threshold_the_law_changes_nothing() {
        let law = FloodLaw::new(0.0, 0.5, 0.7);
        assert!(law.is_none());
        for x in [0.0, 1.0e-9, 3.0e-5, 2.0] {
            assert_eq!(law.rate(x), (x, 1.0));
        }
    }

    /// The closed form against what it claims to be: the average, over the
    /// distribution of daily flows, of the cutting done on each day.
    #[test]
    fn the_law_equals_the_average_over_daily_floods() {
        let threshold = 2.0e-5;
        for (k, gamma) in [(0.5, 1.0), (1.0, 1.0), (3.0, 1.0), (1.0, 0.6), (0.4, 0.8), (2.5, 1.5)] {
            let law = FloodLaw::new(threshold, k, gamma);
            let ln_f = gamma * (k as f64).ln() + ln_gamma(k + 1.0 - gamma) - ln_gamma(k + 1.0);
            for xi in [0.05, 0.3, 1.0, 4.0, 60.0] {
                let x = xi * threshold;
                // Daily flow Q = k / u, with u gamma-distributed (shape k + 1).
                // Integrate over ln u, finely, from negligible to negligible.
                let daily = x / ln_f.exp();
                let (lo, hi, steps) = (-60.0f64, 5.0f64, 400_000);
                let h = (hi - lo) / steps as f64;
                let mut mean = 0.0;
                for j in 0..=steps {
                    let ln_u = lo + h * j as f64;
                    let u = ln_u.exp();
                    let flow = k / u;
                    let cut = (daily * flow.powf(gamma) - threshold).max(0.0);
                    let density = ((k + 1.0) * ln_u - u - ln_gamma(k + 1.0)).exp();
                    let weight = if j == 0 || j == steps { 0.5 } else { 1.0 };
                    mean += weight * cut * density * h;
                }
                let (rate, _) = law.rate(x);
                assert!(
                    (rate / mean - 1.0).abs() < 2.0e-3,
                    "k {k}, gamma {gamma}, x/Psi {xi}: law {rate:e} vs average {mean:e}"
                );
            }
        }
    }

    #[test]
    fn the_law_has_the_right_limits_and_slope() {
        let threshold = 1.0e-5;
        let (k, gamma) = (1.2, 0.8);
        let law = FloodLaw::new(threshold, k, gamma);
        // Far above the threshold it only subtracts the threshold.
        let (rate, slope) = law.rate(500.0 * threshold);
        assert!((rate / (499.0 * threshold) - 1.0).abs() < 1.0e-3);
        assert!((slope - 1.0).abs() < 1.0e-3);
        // Far below, a power law with exponent (k + 1) / gamma.
        let (a, _) = law.rate(1.0e-4 * threshold);
        let (b, _) = law.rate(2.0e-4 * threshold);
        assert!(((b / a).ln() / 2f64.ln() - (k + 1.0) / gamma).abs() < 0.02);
        // Always below the no-threshold rate, rising, and the reported slope
        // is the slope.
        let mut last = 0.0;
        for i in 0..400 {
            let x = threshold * (-12.0 + 0.06 * i as f64).exp();
            let (rate, slope) = law.rate(x);
            assert!(rate > last && rate < x, "x/Psi = {}", x / threshold);
            let (ahead, _) = law.rate(x * 1.0001);
            let (behind, _) = law.rate(x / 1.0001);
            let numeric = (ahead - behind) / (x * 1.0001 - x / 1.0001);
            assert!((slope / numeric - 1.0).abs() < 1.0e-2, "x/Psi = {}: {slope} vs {numeric}", x / threshold);
            last = rate;
        }
        // The table carries on smoothly beyond both of its ends.
        for edge in [TABLE_MIN, TABLE_MAX] {
            let (inside, _) = law.rate(threshold * (edge - 1.0e-6 * edge.signum()).exp());
            let (outside, _) = law.rate(threshold * (edge + 1.0e-6 * edge.signum()).exp());
            assert!((outside / inside - 1.0).abs() < 1.0e-3);
        }
    }

    #[test]
    fn flashier_rivers_cut_more_below_the_threshold() {
        // Mean flow too weak to move the bed: only floods count, and a river
        // with greater floods does more.
        let threshold = 1.0e-5;
        let x = 0.2 * threshold;
        let flashy = FloodLaw::new(threshold, 0.3, 1.0).rate(x).0;
        let steady = FloodLaw::new(threshold, 4.0, 1.0).rate(x).0;
        assert!(flashy > 20.0 * steady, "flashy {flashy:e}, steady {steady:e}");
        assert!(steady > 0.0);
    }
}
