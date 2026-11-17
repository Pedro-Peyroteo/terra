//! Fast versions of the maths functions the simulation calls per cell.
//!
//! On the GNU toolchain for Windows, `f64::ln`, `exp` and `powf` go to a C
//! library where each costs about 100 to 200 ns, ten times the usual. These
//! use the pure-Rust `libm` instead, which agrees to within a few units in
//! the last place.

#[inline]
pub fn ln(x: f64) -> f64 {
    libm::log(x)
}

#[inline]
pub fn exp(x: f64) -> f64 {
    libm::exp(x)
}

/// `x^y` for `x >= 0`, with the common exponents done exactly and the rest
/// as `exp(y ln x)` (relative error about `|y ln x|` units in the last place).
#[inline]
pub fn pow(x: f64, y: f64) -> f64 {
    if y == 1.0 {
        x
    } else if y == 0.5 {
        x.sqrt()
    } else if y == 2.0 {
        x * x
    } else if y == 1.5 {
        x * x.sqrt()
    } else if y == 0.0 {
        1.0
    } else if x == 0.0 {
        if y > 0.0 { 0.0 } else { f64::INFINITY }
    } else {
        exp(y * ln(x))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn agrees_with_the_standard_library() {
        for i in 1..2000 {
            let x = 1.0e-9 * 1.02f64.powi(i);
            assert!((ln(x) - x.ln()).abs() <= 4.0 * f64::EPSILON * x.ln().abs().max(1.0));
            let e = -30.0 + 0.03 * i as f64;
            assert!((exp(e) / e.exp() - 1.0).abs() <= 4.0 * f64::EPSILON);
            for y in [0.0, 0.3, 0.5, 1.0, 1.3, 1.5, 2.0, 2.7, -0.6] {
                let (fast, slow) = (pow(x, y), x.powf(y));
                assert!((fast / slow - 1.0).abs() < 1.0e-13, "{x}^{y}: {fast} vs {slow}");
            }
        }
        assert_eq!(pow(0.0, 0.7), 0.0);
        assert_eq!(pow(0.0, 1.0), 0.0);
    }
}