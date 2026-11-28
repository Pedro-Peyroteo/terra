//! Rock: materials, bedrock layers, and beds deposited on top.
//!
//! Each grid cell is a column. At the bottom is bedrock, described by planar
//! layers in a rock-fixed frame: the frame rises with rock uplift, so a layer
//! boundary keeps its place in the rock while the surface erodes down through
//! it. On top of the bedrock sits the cover: a stack of beds laid down during
//! the run (sediment now, lava later), stored per cell.

use rayon::prelude::*;

/// Bulk density of average continental crust, kg/m³. Loads on the plate are
/// counted as thicknesses of crust of this density.
pub const CRUST_DENSITY: f64 = 2700.0;
/// Bulk density of deposited sediment, kg/m³: partly compacted, with water
/// in its pores.
pub const SEDIMENT_DENSITY: f64 = 2100.0;

/// A kind of rock or sediment.
#[derive(Clone, Debug)]
pub struct Material {
    pub name: String,
    /// Erodibility in m/yr (see [`crate::A0`] for the normalisation).
    pub erodibility: f64,
    /// Bulk density, kg/m³.
    pub density: f64,
    /// Display colour, linear RGB.
    pub color: [f32; 3],
    /// How readily hillslopes on this material creep, as a multiple of the
    /// model's hillslope diffusivity: 1 for soil-mantled slopes on soft rock
    /// and sediment, less for strong rock whose slopes stand steep.
    pub creep: f64,
}

impl Material {
    /// A material with the density of average crust; see [`Material::with_density`].
    pub fn new(name: &str, erodibility: f64, color: [f32; 3]) -> Self {
        Self { name: name.to_string(), erodibility, density: CRUST_DENSITY, color, creep: 1.0 }
    }

    pub fn with_density(mut self, density: f64) -> Self {
        self.density = density;
        self
    }

    pub fn with_creep(mut self, creep: f64) -> Self {
        self.creep = creep;
        self
    }
}

/// One bedrock layer: a slab of a material.
#[derive(Clone, Copy, Debug)]
pub struct Layer {
    /// Index into [`Stratigraphy::materials`].
    pub material: u8,
    /// Elevation of the layer's base in the rock frame at the grid origin
    /// (metres). The lowest layer extends downward without limit.
    pub base: f64,
}

/// A dyke: a steep sheet of intruded rock, here vertical, cutting through
/// every bedrock layer along a line on the map.
#[derive(Clone, Copy, Debug)]
pub struct Dyke {
    /// End points of its trace on the map, metres.
    pub from: (f64, f64),
    pub to: (f64, f64),
    /// Half its width, metres. Real dykes are far thinner than a grid cell;
    /// a dyke always occupies at least the cells its trace passes through.
    pub half_width: f64,
    /// Index into [`Stratigraphy::materials`].
    pub material: u8,
}

impl Dyke {
    /// Distance from the map point `(x, y)` to the dyke's trace, metres.
    pub fn distance(&self, x: f64, y: f64) -> f64 {
        let (ax, ay) = self.from;
        let (bx, by) = (self.to.0 - ax, self.to.1 - ay);
        let length2 = bx * bx + by * by;
        let along = if length2 > 0.0 {
            (((x - ax) * bx + (y - ay) * by) / length2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let (px, py) = (ax + along * bx - x, ay + along * by - y);
        (px * px + py * py).sqrt()
    }
}

/// The materials in play and the bedrock layers built from them.
#[derive(Clone, Debug)]
pub struct Stratigraphy {
    pub materials: Vec<Material>,
    /// Bedrock layers, listed from the top down.
    pub layers: Vec<Layer>,
    /// Rise of every layer boundary per metre travelled in +x and +y.
    pub dip: (f64, f64),
    /// The material that hillslope debris and river deposits are made of.
    pub sediment: u8,
    /// Dykes cutting the bedrock.
    pub dykes: Vec<Dyke>,
}

/// Pale yellow, the usual map colour for young river deposits.
const SEDIMENT_COLOR: [f32; 3] = [0.88, 0.80, 0.42];

impl Stratigraphy {
    /// Build from materials and layers. A loose "Sediment" material is added,
    /// twice as erodible as the weakest rock; adjust it through
    /// `materials[sediment]` if needed.
    pub fn new(mut materials: Vec<Material>, layers: Vec<Layer>) -> Self {
        assert!(!layers.is_empty(), "need at least one layer");
        assert!(materials.len() < 255, "too many materials");
        assert!(
            layers.iter().all(|l| (l.material as usize) < materials.len()),
            "layer refers to a missing material"
        );
        assert!(
            layers.windows(2).all(|w| w[0].base > w[1].base),
            "layers must be listed from the top down"
        );
        let weakest = materials.iter().map(|m| m.erodibility).fold(0.0, f64::max);
        let sediment = materials.len() as u8;
        materials.push(
            Material::new("Sediment", 2.0 * weakest, SEDIMENT_COLOR).with_density(SEDIMENT_DENSITY),
        );
        Self { materials, layers, dip: (0.0, 0.0), sediment, dykes: Vec::new() }
    }

    /// One material per layer, top down: `(name, base, erodibility, colour)`.
    pub fn stack(layers: &[(&str, f64, f64, [f32; 3])]) -> Self {
        let materials = layers.iter().map(|&(name, _, k, color)| Material::new(name, k, color));
        let slabs = layers
            .iter()
            .enumerate()
            .map(|(i, &(_, base, _, _))| Layer { material: i as u8, base });
        Self::new(materials.collect(), slabs.collect())
    }

    pub fn uniform(erodibility: f64) -> Self {
        Self::stack(&[("Bedrock", 0.0, erodibility, [0.55, 0.5, 0.45])])
    }

    pub fn with_dip(mut self, dip_x: f64, dip_y: f64) -> Self {
        self.dip = (dip_x, dip_y);
        self
    }

    /// Index of the bedrock layer found at rock-frame elevation `h` and map
    /// position `(x, y)` in metres.
    #[inline]
    pub fn layer_at(&self, h: f64, x: f64, y: f64) -> usize {
        let h = h - self.dip.0 * x - self.dip.1 * y;
        let last = self.layers.len() - 1;
        for (i, layer) in self.layers[..last].iter().enumerate() {
            if h >= layer.base {
                return i;
            }
        }
        last
    }

    /// Rock-frame elevation of a layer's base at `(x, y)`; negative infinity
    /// for the lowest layer.
    #[inline]
    pub fn layer_base(&self, layer: usize, x: f64, y: f64) -> f64 {
        if layer + 1 == self.layers.len() {
            f64::NEG_INFINITY
        } else {
            self.layers[layer].base + self.dip.0 * x + self.dip.1 * y
        }
    }

    /// Set the density of the material called `name`.
    pub fn set_density(&mut self, name: &str, density: f64) {
        let material = self.materials.iter_mut().find(|m| m.name == name);
        material.unwrap_or_else(|| panic!("no material called {name:?}")).density = density;
    }

    /// Add a material and return its index.
    pub fn add_material(&mut self, material: Material) -> u8 {
        assert!(self.materials.len() < 255, "too many materials");
        self.materials.push(material);
        (self.materials.len() - 1) as u8
    }

    /// The bedrock unit found just beneath rock-frame elevation `h` at map
    /// position `(x, y)`: its material and the rock-frame elevation of its
    /// base (negative infinity if it goes down without limit). `intrusion` is
    /// the material of a dyke cutting this column, if there is one; a dyke
    /// replaces the whole column.
    #[inline]
    pub fn unit_below(&self, h: f64, x: f64, y: f64, intrusion: Option<u8>) -> (u8, f64) {
        if let Some(material) = intrusion {
            return (material, f64::NEG_INFINITY);
        }
        let shift = self.dip.0 * x + self.dip.1 * y;
        let last = self.layers.len() - 1;
        for layer in &self.layers[..last] {
            if h > layer.base + shift {
                return (layer.material, layer.base + shift);
            }
        }
        (self.layers[last].material, f64::NEG_INFINITY)
    }

    /// Bedrock material at rock-frame elevation `h` and position `(x, y)`.
    #[inline]
    pub fn material_at(&self, h: f64, x: f64, y: f64) -> u8 {
        self.layers[self.layer_at(h, x, y)].material
    }
}

/// A deposited bed: some thickness of one material.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bed {
    pub material: u8,
    /// Thickness in metres.
    pub thickness: f64,
}

/// Beds thinner than this are dropped rather than tracked.
const MIN_BED: f64 = 1.0e-9;

/// Per-cell stacks of deposited beds lying on the bedrock.
#[derive(Clone, Debug)]
pub struct Cover {
    /// For each cell, its beds from the bottom up.
    beds: Vec<Vec<Bed>>,
    /// Total cover thickness per cell, metres.
    total: Vec<f64>,
}

impl Cover {
    pub fn new(cells: usize) -> Self {
        Self { beds: vec![Vec::new(); cells], total: vec![0.0; cells] }
    }

    /// Total thickness of cover on cell `i`, metres.
    #[inline]
    pub fn total(&self, i: usize) -> f64 {
        self.total[i]
    }

    /// The beds on cell `i`, from the bottom up.
    #[inline]
    pub fn beds(&self, i: usize) -> &[Bed] {
        &self.beds[i]
    }

    /// Lay `thickness` metres of `material` on top of cell `i`.
    pub fn deposit(&mut self, i: usize, material: u8, thickness: f64) {
        self.column(i).deposit(material, thickness);
    }

    /// Cell `i`'s cover, to change on its own.
    fn column(&mut self, i: usize) -> Column<'_> {
        Column { beds: &mut self.beds[i], total: &mut self.total[i] }
    }

    /// Every cell's cover, in cell order, to change on separate cores.
    pub fn columns(&mut self) -> impl IndexedParallelIterator<Item = Column<'_>> {
        self.beds.par_iter_mut().zip(self.total.par_iter_mut()).map(|(beds, total)| Column { beds, total })
    }

    /// Mass of the beds on cell `i` per unit area, kg/m².
    pub fn mass(&self, i: usize, materials: &[Material]) -> f64 {
        self.beds[i].iter().map(|b| materials[b.material as usize].density * b.thickness).sum()
    }

    /// Turn everything deposited on cell `i` into `material`, as when a dyke
    /// cuts up through a pile of lava.
    pub fn replace(&mut self, i: usize, material: u8) {
        if self.total[i] > 0.0 {
            self.beds[i].clear();
            self.beds[i].push(Bed { material, thickness: self.total[i] });
        }
    }

    /// Strip up to `depth` metres off the top of cell `i`. Returns the depth
    /// that could not be met from cover and must come out of the bedrock.
    pub fn erode(&mut self, i: usize, depth: f64) -> f64 {
        self.column(i).erode(depth)
    }
}

/// One cell's cover.
pub struct Column<'a> {
    beds: &'a mut Vec<Bed>,
    total: &'a mut f64,
}

impl Column<'_> {
    /// Lay `thickness` metres of `material` on top.
    pub fn deposit(&mut self, material: u8, thickness: f64) {
        if thickness < MIN_BED {
            return;
        }
        *self.total += thickness;
        match self.beds.last_mut() {
            Some(top) if top.material == material => top.thickness += thickness,
            _ => self.beds.push(Bed { material, thickness }),
        }
    }

    /// Strip up to `depth` metres off the top. Returns the depth that could
    /// not be met from cover and must come out of the bedrock.
    pub fn erode(&mut self, depth: f64) -> f64 {
        let mut left = depth;
        while left > 0.0 {
            let Some(top) = self.beds.last_mut() else { break };
            if top.thickness - left > MIN_BED {
                top.thickness -= left;
                left = 0.0;
            } else {
                left = (left - top.thickness).max(0.0);
                self.beds.pop();
            }
        }
        // Recompute rather than subtract, so rounding cannot accumulate.
        *self.total = self.beds.iter().map(|b| b.thickness).sum();
        left
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn layers() -> Stratigraphy {
        Stratigraphy::stack(&[
            ("cap", 1000.0, 1.0, [0.0; 3]),
            ("mid", 800.0, 2.0, [0.0; 3]),
            ("basement", 0.0, 3.0, [0.0; 3]),
        ])
    }

    #[test]
    fn picks_layer_by_rock_elevation() {
        let s = layers();
        assert_eq!(s.layer_at(5000.0, 0.0, 0.0), 0);
        assert_eq!(s.layer_at(1000.0, 0.0, 0.0), 0);
        assert_eq!(s.layer_at(999.9, 0.0, 0.0), 1);
        assert_eq!(s.layer_at(800.0, 0.0, 0.0), 1);
        assert_eq!(s.layer_at(799.9, 0.0, 0.0), 2);
        assert_eq!(s.layer_at(-9000.0, 0.0, 0.0), 2);
    }

    #[test]
    fn dip_shifts_boundaries_across_the_map() {
        let s = layers().with_dip(0.1, 0.0);
        // 1 km east the boundaries are 100 m higher.
        assert_eq!(s.layer_at(1050.0, 0.0, 0.0), 0);
        assert_eq!(s.layer_at(1050.0, 1000.0, 0.0), 1);
        assert_eq!(s.layer_base(0, 1000.0, 0.0), 1100.0);
        assert_eq!(s.layer_base(2, 1000.0, 0.0), f64::NEG_INFINITY);
    }

    #[test]
    fn sediment_is_added_as_the_most_erodible_material() {
        let s = layers();
        assert_eq!(s.sediment, 3);
        assert_eq!(s.materials[3].erodibility, 6.0);
    }

    #[test]
    fn the_unit_below_an_elevation_stops_at_the_next_boundary() {
        let s = layers().with_dip(0.1, 0.0);
        assert_eq!(s.unit_below(1500.0, 0.0, 0.0, None), (0, 1000.0));
        // Exactly on a boundary, the unit below is the next one down.
        assert_eq!(s.unit_below(1000.0, 0.0, 0.0, None), (1, 800.0));
        // 1 km east the boundaries are 100 m higher.
        assert_eq!(s.unit_below(950.0, 1000.0, 0.0, None), (1, 900.0));
        assert_eq!(s.unit_below(-5.0, 0.0, 0.0, None), (2, f64::NEG_INFINITY));
        // A dyke replaces the whole column.
        assert_eq!(s.unit_below(1500.0, 0.0, 0.0, Some(7)), (7, f64::NEG_INFINITY));
    }

    #[test]
    fn distance_to_a_dyke_is_measured_to_its_trace() {
        let dyke = Dyke { from: (0.0, 0.0), to: (1000.0, 0.0), half_width: 10.0, material: 0 };
        assert_eq!(dyke.distance(500.0, 30.0), 30.0);
        assert_eq!(dyke.distance(-40.0, 30.0), 50.0);
        assert_eq!(dyke.distance(1300.0, 400.0), 500.0);
    }

    #[test]
    fn replacing_cover_keeps_its_thickness() {
        let mut cover = Cover::new(1);
        cover.deposit(0, 3, 2.0);
        cover.deposit(0, 4, 5.0);
        cover.replace(0, 9);
        assert_eq!(cover.beds(0), &[Bed { material: 9, thickness: 7.0 }]);
        assert_eq!(cover.total(0), 7.0);
    }

    #[test]
    fn layers_can_share_a_material() {
        let s = Stratigraphy::new(
            vec![Material::new("hard", 1.0, [0.0; 3]), Material::new("soft", 5.0, [0.0; 3])],
            vec![
                Layer { material: 0, base: 300.0 },
                Layer { material: 1, base: 200.0 },
                Layer { material: 0, base: 100.0 },
                Layer { material: 1, base: 0.0 },
            ],
        );
        assert_eq!(s.material_at(350.0, 0.0, 0.0), 0);
        assert_eq!(s.material_at(250.0, 0.0, 0.0), 1);
        assert_eq!(s.material_at(150.0, 0.0, 0.0), 0);
        assert_eq!(s.material_at(-50.0, 0.0, 0.0), 1);
    }

    #[test]
    fn deposits_merge_and_erosion_works_down_through_beds() {
        let mut cover = Cover::new(2);
        cover.deposit(0, 7, 2.0);
        cover.deposit(0, 7, 1.0);
        cover.deposit(0, 9, 4.0);
        assert_eq!(
            cover.beds(0),
            &[Bed { material: 7, thickness: 3.0 }, Bed { material: 9, thickness: 4.0 }]
        );
        assert_eq!(cover.total(0), 7.0);
        assert_eq!(cover.total(1), 0.0);

        // Takes all of the top bed and part of the one below.
        assert_eq!(cover.erode(0, 5.0), 0.0);
        assert_eq!(cover.beds(0), &[Bed { material: 7, thickness: 2.0 }]);
        assert_eq!(cover.total(0), 2.0);

        // Asks for more than is there: the rest is owed by the bedrock.
        assert_eq!(cover.erode(0, 3.5), 1.5);
        assert!(cover.beds(0).is_empty());
        assert_eq!(cover.total(0), 0.0);
        assert_eq!(cover.erode(1, 0.25), 0.25);
    }
}
