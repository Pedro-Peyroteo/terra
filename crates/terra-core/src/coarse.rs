//! Moving fields between the model grid and a coarser one. Smooth, regional
//! responses (plate bending, rainfall) are solved coarsely and interpolated.

/// Average a field on an `nx` by `ny` grid onto `cx` by `cy` coarse cells.
pub(crate) fn average(nx: usize, ny: usize, fine: &[f64], cx: usize, cy: usize, coarse: &mut [f64]) {
    let mut count = vec![0u32; cx * cy];
    coarse.fill(0.0);
    for j in 0..ny {
        let row = (j * cy / ny) * cx;
        for i in 0..nx {
            let c = row + i * cx / nx;
            coarse[c] += fine[j * nx + i];
            count[c] += 1;
        }
    }
    for (value, &cells) in coarse.iter_mut().zip(&count) {
        *value /= cells as f64;
    }
}

/// Interpolate a coarse field back onto the fine grid, bilinearly between
/// coarse cell centres and held constant beyond the outermost ones.
pub(crate) fn interpolate(cx: usize, cy: usize, coarse: &[f64], nx: usize, ny: usize, fine: &mut [f64]) {
    let locate = |cell: usize, n: usize, c: usize| {
        let u = ((cell as f64 + 0.5) * c as f64 / n as f64 - 0.5).clamp(0.0, c as f64 - 1.0);
        let low = (u.floor() as usize).min(c.saturating_sub(2));
        (low, (low + 1).min(c - 1), u - low as f64)
    };
    for j in 0..ny {
        let (j0, j1, ty) = locate(j, ny, cy);
        for i in 0..nx {
            let (i0, i1, tx) = locate(i, nx, cx);
            let north = coarse[j0 * cx + i0] * (1.0 - tx) + coarse[j0 * cx + i1] * tx;
            let south = coarse[j1 * cx + i0] * (1.0 - tx) + coarse[j1 * cx + i1] * tx;
            fine[j * nx + i] = north * (1.0 - ty) + south * ty;
        }
    }
}
