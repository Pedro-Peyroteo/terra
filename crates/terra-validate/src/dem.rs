//! Real terrain: reading digital elevation models and gridding them as the
//! model grids its maps.
//!
//! The elevation data are tiles of the Copernicus DEM at 90 m (GLO-90),
//! GeoTIFF files one degree on a side in geographic coordinates. A tile's
//! georeference is read from its GeoTIFF tags: the model point of its
//! top-left corner and the size of a pixel in degrees.
//!
//! To compare with the model, the tiles are put on a flat grid of square
//! cells, rows running south, by averaging samples across each cell. Each
//! row is laid out at its own latitude (distances along a row use that
//! latitude's length of a degree of longitude), so north-south and
//! east-west distances are both true to within a fraction of a percent
//! over the few degrees compared here.

use std::f64::consts::PI;
use std::fs::File;
use std::io::BufReader;
use std::path::Path;
use tiff::decoder::{Decoder, DecodingResult, Limits};
use tiff::tags::Tag;

/// Mean radius of the Earth, m.
pub const EARTH_RADIUS: f64 = 6_371_000.0;
/// GeoTIFF tags: the size of a pixel, and a tie between a pixel and a point
/// on the map.
const MODEL_PIXEL_SCALE: u16 = 33550;
const MODEL_TIEPOINT: u16 = 33922;
/// Elevations below this are the data's mark for "no value".
const NO_DATA: f32 = -1000.0;

/// Metres in a degree of latitude.
pub fn metres_per_degree() -> f64 {
    EARTH_RADIUS * PI / 180.0
}

/// One tile of elevations on a regular grid of longitude and latitude.
pub struct Tile {
    /// Longitude of the tile's west edge and latitude of its north edge,
    /// degrees.
    pub west: f64,
    pub north: f64,
    /// Size of a pixel, degrees east and south.
    pub step_x: f64,
    pub step_y: f64,
    pub width: usize,
    pub height: usize,
    /// Elevations, m, row by row from the north.
    pub elevation: Vec<f32>,
}

impl Tile {
    /// Read a GeoTIFF tile.
    pub fn read(path: &Path) -> Result<Self, String> {
        let name = path.display();
        let file = File::open(path).map_err(|e| format!("{name}: {e}"))?;
        let mut decoder = Decoder::new(BufReader::new(file))
            .map_err(|e| format!("{name}: {e}"))?
            .with_limits(Limits::unlimited());
        let (width, height) = decoder.dimensions().map_err(|e| format!("{name}: {e}"))?;
        let scale = decoder
            .get_tag_f64_vec(Tag::from_u16_exhaustive(MODEL_PIXEL_SCALE))
            .map_err(|e| format!("{name}: no pixel scale: {e}"))?;
        let tie = decoder
            .get_tag_f64_vec(Tag::from_u16_exhaustive(MODEL_TIEPOINT))
            .map_err(|e| format!("{name}: no tie point: {e}"))?;
        if scale.len() < 2 || tie.len() < 6 {
            return Err(format!("{name}: unexpected georeference"));
        }
        let (step_x, step_y) = (scale[0], scale[1]);
        // The tie point pairs raster point (i, j) with map point (x, y).
        let west = tie[3] - tie[0] * step_x;
        let north = tie[4] + tie[1] * step_y;
        let elevation = match decoder.read_image().map_err(|e| format!("{name}: {e}"))? {
            DecodingResult::F32(v) => v,
            DecodingResult::I16(v) => v.into_iter().map(f32::from).collect(),
            DecodingResult::U16(v) => v.into_iter().map(f32::from).collect(),
            _ => return Err(format!("{name}: unexpected sample type")),
        };
        let (width, height) = (width as usize, height as usize);
        if elevation.len() != width * height {
            return Err(format!("{name}: {} samples for {width} x {height}", elevation.len()));
        }
        Ok(Self { west, north, step_x, step_y, width, height, elevation })
    }

    /// Whether the point lies on this tile.
    pub fn contains(&self, lon: f64, lat: f64) -> bool {
        let east = self.west + self.width as f64 * self.step_x;
        let south = self.north - self.height as f64 * self.step_y;
        lon >= self.west && lon < east && lat <= self.north && lat > south
    }

    /// Elevation at a point, bilinearly between pixel centres and held at
    /// the tile's edge; `None` where there is no data.
    pub fn sample(&self, lon: f64, lat: f64) -> Option<f64> {
        let u = ((lon - self.west) / self.step_x - 0.5).clamp(0.0, (self.width - 1) as f64);
        let v = ((self.north - lat) / self.step_y - 0.5).clamp(0.0, (self.height - 1) as f64);
        let (x0, y0) = ((u as usize).min(self.width - 2), (v as usize).min(self.height - 2));
        let (tx, ty) = (u - x0 as f64, v - y0 as f64);
        let at = |x: usize, y: usize| self.elevation[y * self.width + x];
        let corners = [at(x0, y0), at(x0 + 1, y0), at(x0, y0 + 1), at(x0 + 1, y0 + 1)];
        if corners.iter().any(|&z| z < NO_DATA) {
            return None;
        }
        let [a, b, c, d] = corners.map(f64::from);
        let north = a * (1.0 - tx) + b * tx;
        let south = c * (1.0 - tx) + d * tx;
        Some(north * (1.0 - ty) + south * ty)
    }

    /// The highest pixel: its longitude, latitude (pixel centre) and
    /// elevation.
    pub fn highest(&self) -> (f64, f64, f64) {
        let (k, z) = self
            .elevation
            .iter()
            .enumerate()
            .fold((0, f32::MIN), |best, (k, &z)| if z > best.1 { (k, z) } else { best });
        let (x, y) = (k % self.width, k / self.width);
        (
            self.west + (x as f64 + 0.5) * self.step_x,
            self.north - (y as f64 + 0.5) * self.step_y,
            z as f64,
        )
    }
}

/// Tiles side by side.
pub struct Mosaic {
    pub tiles: Vec<Tile>,
}

impl Mosaic {
    /// Read every `.tif` in a folder.
    pub fn read_dir(dir: &Path) -> Result<Self, String> {
        let mut paths: Vec<_> = std::fs::read_dir(dir)
            .map_err(|e| format!("{}: {e}", dir.display()))?
            .filter_map(|entry| entry.ok().map(|e| e.path()))
            .filter(|p| p.extension().is_some_and(|x| x.eq_ignore_ascii_case("tif")))
            .collect();
        paths.sort();
        if paths.is_empty() {
            return Err(format!("{}: no .tif tiles", dir.display()));
        }
        let tiles = paths.iter().map(|p| Tile::read(p)).collect::<Result<_, _>>()?;
        Ok(Self { tiles })
    }

    /// Elevation at a point, from whichever tile holds it.
    pub fn sample(&self, lon: f64, lat: f64) -> Option<f64> {
        self.tiles.iter().find(|t| t.contains(lon, lat)).and_then(|t| t.sample(lon, lat))
    }

    /// The highest pixel of all the tiles.
    pub fn highest(&self) -> (f64, f64, f64) {
        self.tiles.iter().map(Tile::highest).fold((0.0, 0.0, f64::MIN), |a, b| if b.2 > a.2 { b } else { a })
    }

    /// Grid the terrain as a model map: `nx` by `ny` square cells of `dx`
    /// metres, rows running south from `north` and columns east from
    /// `west` (degrees). Each cell is the mean of `samples` x `samples`
    /// points spread evenly across it. Row by row, a degree of longitude
    /// is taken at that row's latitude. `None` if any cell has no data.
    pub fn grid(&self, west: f64, north: f64, nx: usize, ny: usize, dx: f64, samples: usize) -> Option<Vec<f64>> {
        let degree = metres_per_degree();
        let mut out = Vec::with_capacity(nx * ny);
        for y in 0..ny {
            for x in 0..nx {
                let mut sum = 0.0;
                for sy in 0..samples {
                    let lat = north - ((y as f64 + (sy as f64 + 0.5) / samples as f64) * dx) / degree;
                    let across = degree * (lat * PI / 180.0).cos();
                    for sx in 0..samples {
                        let lon = west + ((x as f64 + (sx as f64 + 0.5) / samples as f64) * dx) / across;
                        sum += self.sample(lon, lat)?;
                    }
                }
                out.push(sum / (samples * samples) as f64);
            }
        }
        Some(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    /// The downloaded tiles (see the crate's README), if they are there.
    fn tiles() -> Option<PathBuf> {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/copernicus-glo90");
        if dir.is_dir() {
            Some(dir)
        } else {
            eprintln!("no elevation tiles in {}; skipping", dir.display());
            None
        }
    }

    /// The tiles are one degree on a side at 3 arc-seconds, named for
    /// their south-west corner, and their highest point is the highest in
    /// southern Africa: Thabana Ntlenyana in Lesotho, 3482 m at 29.47°S,
    /// 29.27°E (a 90 m average stands a little lower).
    #[test]
    fn the_tiles_find_thabana_ntlenyana() {
        let Some(dir) = tiles() else { return };
        let mosaic = Mosaic::read_dir(&dir).expect("read tiles");
        assert_eq!(mosaic.tiles.len(), 8);
        for tile in &mosaic.tiles {
            assert_eq!((tile.width, tile.height), (1200, 1200));
            assert!((tile.step_x - 1.0 / 1200.0).abs() < 1.0e-9 && (tile.step_y - 1.0 / 1200.0).abs() < 1.0e-9);
            assert!((tile.west - tile.west.round()).abs() < 1.0e-6, "west edge {}", tile.west);
            assert!((tile.north - tile.north.round()).abs() < 1.0e-6, "north edge {}", tile.north);
        }
        let (lon, lat, z) = mosaic.highest();
        assert!((3400.0..3500.0).contains(&z), "highest point {z} m");
        assert!((lon - 29.27).abs() < 0.03 && (lat + 29.47).abs() < 0.03, "highest point at {lat}, {lon}");
    }

    /// Gridded at the model's 400 m cells, a strip along 29.3°S from 28°E
    /// crosses the Lesotho highlands, over 2 km high, to the escarpment's
    /// crest near 3 km about 140 km east, then falls through the
    /// KwaZulu-Natal midlands to the Indian Ocean some 200 km beyond.
    #[test]
    fn a_strip_from_lesotho_to_the_sea() {
        let Some(dir) = tiles() else { return };
        let mosaic = Mosaic::read_dir(&dir).expect("read tiles");
        let (nx, ny) = (900, 8);
        let z = mosaic.grid(28.0, -29.3, nx, ny, 400.0, 4).expect("data everywhere");
        let column = |x: usize| (0..ny).map(|y| z[y * nx + x]).sum::<f64>() / ny as f64;
        let mean = |from: usize, to: usize| (from..to).map(column).sum::<f64>() / (to - from) as f64;
        assert!(mean(0, 250) > 2000.0, "the highlands: {}", mean(0, 250));
        let crest = (0..nx).max_by(|&a, &b| column(a).total_cmp(&column(b))).unwrap();
        assert!(column(crest) > 2800.0 && (250..400).contains(&crest), "crest {} m at cell {crest}", column(crest));
        assert!(mean(500, 650) < 1600.0 && mean(500, 650) > 800.0, "the midlands: {}", mean(500, 650));
        assert!(mean(850, 900) < 100.0, "the sea: {}", mean(850, 900));
        assert!(z.iter().all(|v| v.is_finite()));
    }
}
