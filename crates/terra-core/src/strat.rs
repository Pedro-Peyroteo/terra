//! Layered rock.
//!
//! Layers are planar slabs defined in a rock-fixed frame: the frame rises with
//! rock uplift, so a layer boundary keeps its place in the rock while the
//! surface erodes down through it.

/// One rock unit.
#[derive(Clone, Debug)]
pub struct Layer {
    pub name: String,
    /// Elevation of the layer's base in the rock frame at the grid origin
    /// (metres). The lowest layer extends downward without limit.
    pub base: f64,
    /// Erodibility in m/yr (see [`crate::A0`] for the normalisation).
    pub erodibility: f64,
    /// Display colour, linear RGB.
    pub color: [f32; 3],
}

impl Layer {
    pub fn new(name: &str, base: f64, erodibility: f64, color: [f32; 3]) -> Self {
        Self { name: name.to_string(), base, erodibility, color }
    }
}

/// A stack of layers, listed from the top down, optionally tilted.
#[derive(Clone, Debug)]
pub struct Stratigraphy {
    pub layers: Vec<Layer>,
    /// Rise of every layer boundary per metre travelled in +x and +y.
    pub dip: (f64, f64),
}

impl Stratigraphy {
    pub fn new(layers: Vec<Layer>) -> Self {
        assert!(!layers.is_empty(), "need at least one layer");
        assert!(layers.len() <= 255);
        assert!(
            layers.windows(2).all(|w| w[0].base > w[1].base),
            "layers must be listed from the top down"
        );
        Self { layers, dip: (0.0, 0.0) }
    }

    pub fn uniform(erodibility: f64) -> Self {
        Self::new(vec![Layer::new("Bedrock", 0.0, erodibility, [0.55, 0.5, 0.45])])
    }

    pub fn with_dip(mut self, dip_x: f64, dip_y: f64) -> Self {
        self.dip = (dip_x, dip_y);
        self
    }

    /// Index of the layer found at rock-frame elevation `h` and map position
    /// `(x, y)` in metres.
    #[inline]
    pub fn layer_at(&self, h: f64, x: f64, y: f64) -> u8 {
        let h = h - self.dip.0 * x - self.dip.1 * y;
        let last = self.layers.len() - 1;
        for (i, layer) in self.layers[..last].iter().enumerate() {
            if h >= layer.base {
                return i as u8;
            }
        }
        last as u8
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stack() -> Stratigraphy {
        Stratigraphy::new(vec![
            Layer::new("cap", 1000.0, 1.0, [0.0; 3]),
            Layer::new("mid", 800.0, 2.0, [0.0; 3]),
            Layer::new("basement", 0.0, 3.0, [0.0; 3]),
        ])
    }

    #[test]
    fn picks_layer_by_rock_elevation() {
        let s = stack();
        assert_eq!(s.layer_at(5000.0, 0.0, 0.0), 0);
        assert_eq!(s.layer_at(1000.0, 0.0, 0.0), 0);
        assert_eq!(s.layer_at(999.9, 0.0, 0.0), 1);
        assert_eq!(s.layer_at(800.0, 0.0, 0.0), 1);
        assert_eq!(s.layer_at(799.9, 0.0, 0.0), 2);
        assert_eq!(s.layer_at(-9000.0, 0.0, 0.0), 2);
    }

    #[test]
    fn dip_shifts_boundaries_across_the_map() {
        let s = stack().with_dip(0.1, 0.0);
        // 1 km east the boundaries are 100 m higher.
        assert_eq!(s.layer_at(1050.0, 0.0, 0.0), 0);
        assert_eq!(s.layer_at(1050.0, 1000.0, 0.0), 1);
    }
}
