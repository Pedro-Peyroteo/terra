//! Glaciers.
//!
//! Above the snowline (the equilibrium-line altitude, ELA) more snow falls
//! each year than melts, and the surplus becomes ice. The ice flows
//! downhill, and below the snowline it melts. A glacier ends where the melt
//! along its path has used up everything gathered above.
//!
//! Over a model step of thousands of years a glacier comes into balance with
//! its climate, so the ice flux through each cell is the net mass balance
//! summed over the cells upstream of it, much as a river's flow is the rain
//! summed over its catchment ("balance flux"). Mass balance rises with
//! height above the snowline, up to a cap set by how much snow can fall.
//!
//! From the flux, the shallow-ice approximation with Glen's flow law gives
//! the ice's thickness and mean speed:
//!
//! ```text
//! q = 2A/(n+2) (rho g S)^n H^(n+2)       (flux per unit width, n = 3)
//! u = q / H = C q^((n+1)/(n+2)) S^(n/(n+2))
//! ```
//!
//! Glaciers erode mostly by sliding over their bed, abrading and plucking
//! it, at a rate proportional to sliding speed (Humphrey & Raymond 1994;
//! with an exponent near 2, Herman et al. 2015):
//!
//! ```text
//! E = Kg * us,   us = f * u
//! ```
//!
//! where `f` is the fraction of the motion that is sliding. Together these
//! give a law of the same form as the river law, `E = K' q^0.8 S^0.6`, which
//! the model solves implicitly in the same way.

use crate::climate::SECONDS_PER_YEAR;

pub const ICE_DENSITY: f64 = 917.0;
const GRAVITY: f64 = 9.81;
/// Glen's flow-law exponent.
pub const GLEN_N: f64 = 3.0;
/// Glen's rate factor for temperate ice, 2.4e-24 Pa^-3 s^-1 (Cuffey &
/// Paterson 2010), in Pa^-3 per year.
pub const GLEN_A: f64 = 2.4e-24 * SECONDS_PER_YEAR;
/// Exponents of flux and slope in the ice speed.
pub const FLUX_EXPONENT: f64 = (GLEN_N + 1.0) / (GLEN_N + 2.0);
pub const SLOPE_EXPONENT: f64 = GLEN_N / (GLEN_N + 2.0);
/// Least slope used when reporting ice thickness, so that ice resting on a
/// flat or reversed bed is not reported as unboundedly thick.
pub const MIN_SLOPE: f64 = 0.01;

/// `2A (rho g)^n / (n + 2)`: flux per unit width over `S^n H^(n+2)`.
fn deformation_factor() -> f64 {
    2.0 * GLEN_A * (ICE_DENSITY * GRAVITY).powi(3) / (GLEN_N + 2.0)
}

/// Thickness of ice, m, that carries `flux` m²/yr per unit width down a
/// surface slope `slope` by internal deformation.
pub fn thickness(flux: f64, slope: f64) -> f64 {
    if flux <= 0.0 {
        return 0.0;
    }
    let s = slope.max(MIN_SLOPE);
    (flux / (deformation_factor() * s.powi(3))).powf(1.0 / (GLEN_N + 2.0))
}

/// `C` in `u = C q^0.8 S^0.6`: mean ice speed, m/yr, for flux `q` m²/yr and
/// slope `S`.
pub fn speed_coefficient() -> f64 {
    deformation_factor().powf(1.0 / (GLEN_N + 2.0))
}

/// Net mass balance, metres of ice per year, at elevation `z`: rising by
/// `gradient` per metre above the snowline `ela`, capped at `cap`.
#[inline]
pub fn mass_balance(z: f64, ela: f64, gradient: f64, cap: f64) -> f64 {
    (gradient * (z - ela)).min(cap)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ice_thickness_and_speed_match_a_hand_calculation() {
        // A valley glacier carrying 1e4 m²/yr per metre of width down a 10%
        // slope. 2A/5 (rho g S)^3 = 0.4 * 7.574e-17 * 899.6^3 = 2.206e-8, so
        // H = (1e4 / 2.206e-8)^(1/5) = 214 m and u = q / H = 47 m/yr: the
        // size and speed of a real valley glacier.
        let (q, s) = (1.0e4, 0.1);
        let h = thickness(q, s);
        assert!((h / 214.0 - 1.0).abs() < 0.01, "H = {h}");
        let u = speed_coefficient() * q.powf(FLUX_EXPONENT) * s.powf(SLOPE_EXPONENT);
        assert!((u - q / h).abs() < 1.0e-9 * u, "u = {u} vs q/H = {}", q / h);
        assert!((u / 46.7 - 1.0).abs() < 0.01, "u = {u}");
    }

    #[test]
    fn mass_balance_rises_with_height_up_to_a_cap() {
        assert_eq!(mass_balance(2000.0, 2000.0, 0.005, 2.0), 0.0);
        assert!((mass_balance(2200.0, 2000.0, 0.005, 2.0) - 1.0).abs() < 1.0e-12);
        assert_eq!(mass_balance(3000.0, 2000.0, 0.005, 2.0), 2.0);
        assert!((mass_balance(1800.0, 2000.0, 0.005, 2.0) + 1.0).abs() < 1.0e-12);
    }
}
