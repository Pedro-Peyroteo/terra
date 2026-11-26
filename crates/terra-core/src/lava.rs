//! Lava flows.
//!
//! An eruption is emplaced as a series of flow units. Each unit runs downhill
//! from its vent along the steepest path, leaving a set thickness of lava on
//! every cell it crosses and spilling sideways onto any neighbouring ground
//! lower than its own surface, so it is about three cells wide. Wherever it
//! reaches a hollow it ponds level until the hollow overflows. Later units
//! are turned aside by the lava already there, so a flow field builds up
//! lobe by lobe.
//!
//! This is the residual-thickness family of lava flow models (MOLASSES,
//! Connor et al. 2012; DOWNFLOW, Favalli et al. 2005), with a flow's reach
//! limited by cooling. A flow front stops when heat lost through its surface
//! has stiffened it, which happens where its Graetz number (heat carried
//! along the flow against heat conducted out of it) falls to about 300
//! (Pinkerton & Sparks 1976; Pinkerton & Wilson 1994). For a sheet of width
//! `w` and thickness `d` erupted at `Q` m³/s that is a distance
//!
//! ```text
//! L = Q d / (w kappa Gz),    kappa about 7e-7 m²/s, Gz about 300
//! ```
//!
//! A unit stops at whichever comes first, the end of its lava or its cooling
//! length. Lava still arriving once the front has stopped thickens the flow
//! behind it, as flood-basalt sheet flows inflate under their insulating
//! crust (Self et al. 1996).

use crate::flow::NEIGHBOURS;
use crate::Grid;

/// Thermal diffusivity of basaltic lava, m²/s.
pub const THERMAL_DIFFUSIVITY: f64 = 7.0e-7;
/// Graetz number at which a cooling-limited flow front stops.
pub const CRITICAL_GRAETZ: f64 = 300.0;

/// How far, in metres, a flow of thickness `thickness` m and width `width` m
/// erupted at `effusion_rate` m³/s travels before cooling stops its front.
pub fn cooling_reach(effusion_rate: f64, thickness: f64, width: f64) -> f64 {
    effusion_rate * thickness / (width * THERMAL_DIFFUSIVITY * CRITICAL_GRAETZ)
}
use std::cmp::Ordering;
use std::collections::BinaryHeap;

#[derive(Clone, Copy, PartialEq)]
struct Rim {
    z: f64,
    i: u32,
}

impl Eq for Rim {}

impl Ord for Rim {
    // Reversed so `BinaryHeap` pops the lowest cell first.
    fn cmp(&self, other: &Self) -> Ordering {
        other.z.total_cmp(&self.z).then_with(|| other.i.cmp(&self.i))
    }
}

impl PartialOrd for Rim {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Emplaces flow units on a surface. Holds only scratch state, so one can be
/// reused for any number of pours on the same grid.
pub struct LavaFlows {
    /// Which pour last coated each cell.
    coated: Vec<u32>,
    /// Which pond last took in each cell.
    ponded: Vec<u32>,
    pour: u32,
    pond: u32,
    rim: BinaryHeap<Rim>,
    members: Vec<u32>,
    /// Cells the current pour has covered.
    path: Vec<u32>,
}

impl LavaFlows {
    pub fn new(cells: usize) -> Self {
        Self {
            coated: vec![0; cells],
            ponded: vec![0; cells],
            pour: 0,
            pond: 0,
            rim: BinaryHeap::new(),
            members: Vec::new(),
            path: Vec::new(),
        }
    }

    /// Pour `volume` cubic metres of lava at cell `vent`. Its front travels at
    /// most `reach` metres along its path before cooling stops it (infinite
    /// for no limit).
    ///
    /// `surface` is raised in place and the thickness gained by each cell is
    /// added to `gained`. Lava that reaches an `outlet` cell leaves the map;
    /// the volume lost that way is returned. Lava never enters a `wall` cell,
    /// nor crosses the edge of the map: there it ponds.
    #[allow(clippy::too_many_arguments)]
    pub fn pour(
        &mut self,
        grid: &Grid,
        surface: &mut [f64],
        gained: &mut [f64],
        outlet: &[bool],
        wall: &[bool],
        vent: usize,
        volume: f64,
        thickness: f64,
        reach: f64,
    ) -> f64 {
        let cell_area = grid.dx * grid.dx;
        let (nx, ny) = (grid.nx as i32, grid.ny as i32);
        self.pour = self.pour.wrapping_add(1).max(1);
        self.path.clear();
        let mut left = volume;
        let mut here = vent;
        let mut travelled = 0.0;
        loop {
            if left <= 0.0 {
                return 0.0;
            }
            if outlet[here] {
                return left;
            }
            if travelled > reach {
                // The front has cooled to a stop: the rest of the lava
                // thickens the flow behind it.
                self.inflate(surface, gained, cell_area, left);
                return 0.0;
            }
            let (cx, cy) = ((here as i32) % nx, (here as i32) / nx);
            if self.coated[here] != self.pour {
                self.coated[here] = self.pour;
                self.path.push(here as u32);
                let layer = thickness.min(left / cell_area);
                surface[here] += layer;
                gained[here] += layer;
                left -= layer * cell_area;
                // Spill sideways: neighbours standing below the flow's
                // surface are coated too, up to that surface at most.
                for &(dx, dy, _, _) in &NEIGHBOURS {
                    let (x, y) = (cx + dx, cy + dy);
                    if left <= 0.0 || x < 0 || y < 0 || x >= nx || y >= ny {
                        continue;
                    }
                    let j = (y * nx + x) as usize;
                    if outlet[j] || wall[j] || self.coated[j] == self.pour {
                        continue;
                    }
                    let room = (surface[here] - surface[j]).min(thickness);
                    if room > 0.0 {
                        self.coated[j] = self.pour;
                        self.path.push(j as u32);
                        let layer = room.min(left / cell_area);
                        surface[j] += layer;
                        gained[j] += layer;
                        left -= layer * cell_area;
                    }
                }
                if left <= 0.0 {
                    return 0.0;
                }
            }
            // Move to the lowest neighbour, if it is lower than here.
            let mut lowest = here;
            let mut step = 0.0;
            for &(dx, dy, len, _) in &NEIGHBOURS {
                let (x, y) = (cx + dx, cy + dy);
                if x < 0 || y < 0 || x >= nx || y >= ny {
                    continue;
                }
                let j = (y * nx + x) as usize;
                if !wall[j] && surface[j] < surface[lowest] {
                    lowest = j;
                    step = len * grid.dx;
                }
            }
            if lowest != here {
                here = lowest;
                travelled += step;
                continue;
            }
            // Nowhere lower to go: pond until the hollow overflows. The front
            // has travelled across the pond to where it spills.
            match self.fill_pond(grid, surface, gained, outlet, wall, here, &mut left) {
                Some(spill) => {
                    let (sx, sy) = ((spill as i32) % nx, (spill as i32) / nx);
                    travelled += grid.dx * (((sx - cx).pow(2) + (sy - cy).pow(2)) as f64).sqrt();
                    here = spill;
                }
                None => return 0.0,
            }
        }
    }

    /// Spread `volume` evenly over the cells the current pour has covered.
    fn inflate(&mut self, surface: &mut [f64], gained: &mut [f64], cell_area: f64, volume: f64) {
        if self.path.is_empty() {
            return;
        }
        let rise = volume / (self.path.len() as f64 * cell_area);
        for &c in &self.path {
            surface[c as usize] += rise;
            gained[c as usize] += rise;
        }
    }

    /// Raise a level pond from the hollow at `start` until it finds a way out
    /// or the lava runs out. Returns the cell the lava spills to, if any.
    #[allow(clippy::too_many_arguments)]
    fn fill_pond(
        &mut self,
        grid: &Grid,
        surface: &mut [f64],
        gained: &mut [f64],
        outlet: &[bool],
        wall: &[bool],
        start: usize,
        left: &mut f64,
    ) -> Option<usize> {
        let cell_area = grid.dx * grid.dx;
        let (nx, ny) = (grid.nx as i32, grid.ny as i32);
        self.pond = self.pond.wrapping_add(1).max(1);
        self.rim.clear();
        self.members.clear();

        let mut level = surface[start];
        let mut spill = None;
        let mut next = Some(start);
        loop {
            // Take the next cell into the pond and put its neighbours on the rim.
            if let Some(c) = next.take() {
                self.ponded[c] = self.pond;
                self.members.push(c as u32);
                let (cx, cy) = ((c as i32) % nx, (c as i32) / nx);
                for &(dx, dy, _, _) in &NEIGHBOURS {
                    let (x, y) = (cx + dx, cy + dy);
                    if x < 0 || y < 0 || x >= nx || y >= ny {
                        continue;
                    }
                    let j = (y * nx + x) as usize;
                    if self.ponded[j] != self.pond {
                        self.ponded[j] = self.pond;
                        if !wall[j] {
                            self.rim.push(Rim { z: surface[j], i: j as u32 });
                        }
                    }
                }
            }
            let Some(Rim { z: rim, i }) = self.rim.pop() else { break };
            let c = i as usize;
            if rim < level {
                // A way down and out of the pond.
                spill = Some(c);
                break;
            }
            let needed = (rim - level) * self.members.len() as f64 * cell_area;
            if needed > *left {
                level += *left / (self.members.len() as f64 * cell_area);
                *left = 0.0;
                break;
            }
            *left -= needed;
            level = rim;
            if outlet[c] {
                spill = Some(c);
                break;
            }
            next = Some(c);
        }

        for &m in &self.members {
            let m = m as usize;
            gained[m] += level - surface[m];
            surface[m] = level;
            if self.coated[m] != self.pour {
                self.coated[m] = self.pour;
                self.path.push(m as u32);
            }
        }
        spill
    }
}

/// A line on the map along which lava erupts, end points in metres.
#[derive(Clone, Copy, Debug)]
pub struct Fissure {
    pub from: (f64, f64),
    pub to: (f64, f64),
}

/// A volcanic episode: where, when and how fast lava erupts, and what the
/// flows are like.
pub struct Volcanism {
    pub fissures: Vec<Fissure>,
    /// Material the flows freeze into (index into the material table).
    pub lava: u8,
    /// Material of the feeder dyke each fissure leaves behind, if any.
    pub dyke: Option<u8>,
    /// The episode runs from `start` to `end`, in years of model time.
    pub start: f64,
    pub end: f64,
    /// Mean eruption rate during the episode, cubic metres per year.
    pub rate: f64,
    /// Thickness a flow leaves on the ground it crosses, metres.
    pub flow_thickness: f64,
    /// Lava carried by one flow unit, cubic metres.
    pub flow_volume: f64,
    /// Effusion rate of a flow unit, m³/s, and the width of the sheet it
    /// spreads as, m: together with the thickness these set how far it
    /// travels before cooling stops it.
    pub effusion_rate: f64,
    pub sheet_width: f64,
    /// Lava erupted so far, and the part of it that flowed off the map.
    pub erupted: f64,
    pub lost: f64,

    pub(crate) flows: LavaFlows,
    /// Lava due but not yet enough for a whole flow unit.
    pub(crate) pending: f64,
    /// Which fissures have already left their dyke.
    pub(crate) fed: Vec<bool>,
    rng: u64,
}

impl Volcanism {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        cells: usize,
        fissures: Vec<Fissure>,
        lava: u8,
        dyke: Option<u8>,
        (start, end): (f64, f64),
        rate: f64,
        flow_thickness: f64,
        flow_volume: f64,
        (effusion_rate, sheet_width): (f64, f64),
        seed: u64,
    ) -> Self {
        assert!(flow_thickness > 0.0 && flow_volume > 0.0);
        assert!(effusion_rate > 0.0 && sheet_width > 0.0);
        Self {
            fed: vec![false; fissures.len()],
            fissures,
            lava,
            dyke,
            start,
            end,
            rate,
            flow_thickness,
            flow_volume,
            effusion_rate,
            sheet_width,
            erupted: 0.0,
            lost: 0.0,
            flows: LavaFlows::new(cells),
            pending: 0.0,
            rng: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    /// How far a flow unit's front travels before cooling stops it, m.
    pub fn reach(&self) -> f64 {
        cooling_reach(self.effusion_rate, self.flow_thickness, self.sheet_width)
    }

    /// Years of the interval `[from, from + dt]` that fall within the episode.
    pub fn overlap(&self, from: f64, dt: f64) -> f64 {
        ((from + dt).min(self.end) - from.max(self.start)).max(0.0)
    }

    /// A number in `[0, 1)` from the episode's own random sequence.
    pub(crate) fn random(&mut self) -> f64 {
        self.rng = self.rng.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut x = self.rng;
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((x ^ (x >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::noise;

    #[test]
    fn a_flow_unit_runs_downhill_as_a_narrow_sheet() {
        let grid = Grid::new(40, 9, 100.0);
        let mut surface: Vec<f64> =
            (0..grid.len()).map(|i| 500.0 - 5.0 * (i % grid.nx) as f64).collect();
        let before = surface.clone();
        let mut gained = vec![0.0; grid.len()];
        let outlet = vec![false; grid.len()];
        let (thickness, cells) = (4.0, 36.0);
        let volume = thickness * cells * grid.dx * grid.dx;
        let lost = LavaFlows::new(grid.len()).pour(
            &grid,
            &mut surface,
            &mut gained,
            &outlet,
            &outlet,
            grid.idx(3, 4),
            volume,
            thickness,
            f64::INFINITY,
        );

        assert_eq!(lost, 0.0);
        let covered: Vec<usize> = (0..grid.len()).filter(|&i| gained[i] > 0.0).collect();
        let total: f64 = gained.iter().sum::<f64>() * grid.dx * grid.dx;
        assert!((total / volume - 1.0).abs() < 1.0e-12);
        for &i in &covered {
            assert!(gained[i] <= thickness + 1.0e-9, "no cell gets more than one flow thickness");
            assert!((surface[i] - before[i] - gained[i]).abs() < 1.0e-9);
            // Three cells wide: the path and the cell either side of it.
            assert!((3..=5).contains(&(i / grid.nx)), "the flow strayed to row {}", i / grid.nx);
        }
        // It ran downhill from the vent, about a third as far as it would
        // have in single file.
        let reach = covered.iter().map(|&i| i % grid.nx).max().unwrap();
        assert!((3 + 10..=3 + 13).contains(&reach), "reached column {reach}");
        let behind = covered.iter().map(|&i| i % grid.nx).min().unwrap();
        assert!(behind >= 2, "lava should not run uphill, found some at column {behind}");
    }

    #[test]
    fn lava_ponds_level_in_a_hollow() {
        let grid = Grid::new(41, 41, 50.0);
        let bowl = |i: usize| {
            let (x, y) = ((i % 41) as f64 - 20.0, (i / 41) as f64 - 20.0);
            2.0 * (x * x + y * y)
        };
        let mut surface: Vec<f64> = (0..grid.len()).map(bowl).collect();
        let mut gained = vec![0.0; grid.len()];
        let outlet = vec![false; grid.len()];
        let cell_area = grid.dx * grid.dx;
        // Enough to flood the middle of the bowl, far from enough to fill it.
        let volume = 2.0e4 * cell_area;
        let lost = LavaFlows::new(grid.len()).pour(
            &grid,
            &mut surface,
            &mut gained,
            &outlet,
            &outlet,
            grid.idx(20, 20),
            volume,
            1.0,
            f64::INFINITY,
        );

        assert_eq!(lost, 0.0);
        let lake: Vec<usize> = (0..grid.len()).filter(|&i| gained[i] > 0.0).collect();
        assert!(lake.len() > 100);
        let level = surface[grid.idx(20, 20)];
        for &i in &lake {
            assert!((surface[i] - level).abs() < 1.0e-9, "the lava lake should be level");
        }
        for i in 0..grid.len() {
            if gained[i] == 0.0 {
                assert!(surface[i] >= level - 1.0e-9, "dry ground should stand above the lake");
            }
        }
        let total: f64 = gained.iter().sum::<f64>() * cell_area;
        assert!((total / volume - 1.0).abs() < 1.0e-12);
    }

    #[test]
    fn lava_is_conserved_and_only_leaves_through_outlets() {
        let grid = Grid::new(64, 64, 200.0);
        let mut surface: Vec<f64> = (0..grid.len())
            .map(|i| {
                let (x, y) = (i % 64, i / 64);
                300.0 + 2.0 * x as f64 + 60.0 * noise::fbm(x as f64 / 12.0, y as f64 / 12.0, 4, 5)
            })
            .collect();
        let before = surface.clone();
        let mut gained = vec![0.0; grid.len()];
        let outlet: Vec<bool> = (0..grid.len()).map(|i| i % 64 == 0).collect();
        let none = vec![false; grid.len()];
        let cell_area = grid.dx * grid.dx;
        let mut flows = LavaFlows::new(grid.len());

        // Each unit carries 200 cells' worth of lava and is about three cells
        // wide, so it can run about 65 cells; the edge is about 40 away.
        let unit = 200.0 * 8.0 * cell_area;
        let (mut poured, mut lost) = (0.0, 0.0);
        for k in 0..400 {
            let vent = grid.idx(40 + k % 5, 10 + (k * 7) % 44);
            lost += flows.pour(&grid, &mut surface, &mut gained, &outlet, &none, vent, unit, 8.0, f64::INFINITY);
            poured += unit;
        }

        let kept: f64 = gained.iter().sum::<f64>() * cell_area;
        assert!(lost > 0.0, "some lava should reach the edge");
        assert!(kept > 0.5 * poured);
        assert!(((kept + lost) / poured - 1.0).abs() < 1.0e-9);
        for i in 0..grid.len() {
            assert!(gained[i] >= 0.0);
            assert!((surface[i] - before[i] - gained[i]).abs() < 1.0e-9);
            if outlet[i] {
                assert_eq!(gained[i], 0.0, "lava that reaches an outlet leaves the map");
            }
        }
        // Repeated units pile up into a field far wider than one cell.
        let covered = gained.iter().filter(|&&g| g > 0.0).count();
        assert!(covered > 1500, "covered {covered} cells");

        // Make the same edge a wall instead: the lava ponds against it and
        // none is lost.
        let mut surface = before.clone();
        let mut gained = vec![0.0; grid.len()];
        let mut lost = 0.0;
        for k in 0..400 {
            let vent = grid.idx(40 + k % 5, 10 + (k * 7) % 44);
            lost += flows.pour(&grid, &mut surface, &mut gained, &none, &outlet, vent, unit, 8.0, f64::INFINITY);
        }
        let kept: f64 = gained.iter().sum::<f64>() * cell_area;
        assert_eq!(lost, 0.0, "nothing leaves through a wall");
        assert!((kept / poured - 1.0).abs() < 1.0e-9);
        for i in 0..grid.len() {
            if outlet[i] {
                assert_eq!(gained[i], 0.0, "lava never enters a wall");
            }
        }
        let against: f64 = (0..64).map(|y| gained[grid.idx(1, y)]).sum();
        assert!(against > 0.0, "lava should pond against the wall");
    }

    #[test]
    fn the_cooling_reach_matches_a_hand_calculation() {
        // A flood-basalt sheet 15 m thick and 2 km wide erupted at
        // 4000 m³/s: 4000 * 15 / (2000 * 7e-7 * 300) = 142.9 km.
        let reach = cooling_reach(4000.0, 15.0, 2000.0);
        assert!((reach / 142_857.0 - 1.0).abs() < 1.0e-4, "{reach}");
        // Proportional to effusion rate and thickness, inverse to width.
        assert!((cooling_reach(8000.0, 15.0, 2000.0) / reach - 2.0).abs() < 1.0e-12);
        assert!((cooling_reach(4000.0, 15.0, 4000.0) / reach - 0.5).abs() < 1.0e-12);
    }

    /// With lava to spare, a flow stops where cooling stops its front, and
    /// the rest of its lava thickens the flow behind it: none is lost.
    #[test]
    fn a_cooling_flow_stops_at_its_reach_and_inflates() {
        let grid = Grid::new(120, 9, 100.0);
        let mut volumes = Vec::new();
        for reach_cells in [20.0, 45.0] {
            let mut surface: Vec<f64> =
                (0..grid.len()).map(|i| 1000.0 - 5.0 * (i % grid.nx) as f64).collect();
            let mut gained = vec![0.0; grid.len()];
            let outlet = vec![false; grid.len()];
            let thickness = 4.0;
            // Enough lava for 100 cells, three wide.
            let volume = thickness * 300.0 * grid.dx * grid.dx;
            let lost = LavaFlows::new(grid.len()).pour(
                &grid,
                &mut surface,
                &mut gained,
                &outlet,
                &outlet,
                grid.idx(3, 4),
                volume,
                thickness,
                reach_cells * grid.dx,
            );
            assert_eq!(lost, 0.0);
            let total: f64 = gained.iter().sum::<f64>() * grid.dx * grid.dx;
            assert!((total / volume - 1.0).abs() < 1.0e-12, "volume conserved");
            let front = (0..grid.len()).filter(|&i| gained[i] > 0.0).map(|i| i % grid.nx).max().unwrap();
            let travelled = front - 3;
            assert!(
                (travelled as f64 - reach_cells).abs() <= 1.0,
                "reach {reach_cells} cells, front stopped after {travelled}"
            );
            // Inflated: thicker than one flow everywhere it went.
            let thickest = gained.iter().copied().fold(0.0, f64::max);
            assert!(thickest > 2.0 * thickness);
            volumes.push(travelled);
        }
        assert!(volumes[1] > volumes[0], "a faster eruption reaches further");
    }
}
