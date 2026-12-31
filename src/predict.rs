//! SZ3 3.1 interpolation traversal and Lorenzo stencils. See LICENSE-SZ3.
use super::{bad, Error, Layout, Result};

// Visit a rectangular lattice, last axis varying fastest.
fn grid(
    mut pos: [usize; 4],
    end: [usize; 4],
    step: [usize; 4],
    mut visit: impl FnMut([usize; 4]) -> Result<()>,
) -> Result<()> {
    let start = pos;
    if (0..4).any(|i| pos[i] >= end[i]) {
        return Ok(());
    }
    loop {
        visit(pos)?;
        for i in (0..4).rev() {
            pos[i] = pos[i].saturating_add(step[i]);
            if pos[i] < end[i] {
                break;
            }
            if i == 0 {
                return Ok(());
            }
            pos[i] = start[i];
        }
    }
}

fn permutation(rank: usize, mut index: usize) -> Result<[usize; 4]> {
    let mut order = [0, 1, 2, 3];
    for i in 0..rank {
        let group = (1..rank - i).product::<usize>();
        let offset = index / group;
        if offset >= rank - i {
            return Err(bad("axis order"));
        }
        order[i..=i + offset].rotate_right(1);
        index %= group;
    }
    Ok(order)
}

impl Layout {
    pub fn interpolate(
        &self,
        data: &mut [f64],
        block: usize,
        cubic: bool,
        order: usize,
        mut next: impl FnMut(usize, f64, f64) -> Result<f64>,
    ) -> Result<()> {
        if block == 0 || block % 2 != 0 {
            return Err(bad("interpolation block size"));
        }
        let axes = permutation(self.rank, order)?;
        let round = |x| self.round(x);
        data[0] = next(0, 0., 1.)?;
        let max = *self.shape.iter().max().unwrap();
        let mut stride = max
            .checked_next_power_of_two()
            .ok_or_else(|| bad("interpolation stride"))?
            / 2;
        while stride != 0 {
            let span = stride.checked_mul(block).ok_or_else(|| bad("block size"))?;
            let ratio = if stride >= 4 { 0.5 } else { 1. };
            grid([0; 4], self.shape, [span; 4], |base| {
                for axis in 0..self.rank {
                    let dim = axes[axis];
                    let n = (self.shape[dim] - base[dim] - 1).min(span) / stride + 1;
                    if n < 2 {
                        continue;
                    }
                    let mut start = [0; 4];
                    let mut end = [1; 4];
                    let mut step = [1; 4];
                    for j in 0..self.rank {
                        if j == axis {
                            continue;
                        }
                        let k = axes[j];
                        step[j] = if j < axis { stride } else { 2 * stride };
                        start[j] = if base[k] == 0 { 0 } else { step[j] };
                        end[j] = self.shape[k]
                            .saturating_sub(base[k])
                            .min(span.saturating_add(1));
                    }
                    grid(start, end, step, |offset| {
                        let begin = (0..self.rank)
                            .map(|j| (base[axes[j]] + offset[j]) * self.pitch[axes[j]])
                            .sum::<usize>();
                        let delta = stride * self.pitch[dim];
                        // Only the even sites are inputs. Interior cubic points
                        // precede the two quadratic boundaries in the bitstream.
                        let at = |i: usize| begin + i * delta;
                        if !cubic || n < 5 {
                            for i in (1..n - 1).step_by(2) {
                                let pred = round(data[at(i - 1)] + data[at(i + 1)]) / 2.;
                                data[at(i)] = next(at(i), round(pred), ratio)?;
                            }
                            if n % 2 == 0 {
                                let last = data[at(n - 2)];
                                let pred = if n < 4 {
                                    last
                                } else {
                                    round(1.5 * last - 0.5 * data[at(n - 4)])
                                };
                                data[at(n - 1)] = next(at(n - 1), pred, ratio)?;
                            }
                        } else {
                            let mut i = 3;
                            while i + 3 < n {
                                let p = round(-data[at(i - 3)] + round(9. * data[at(i - 1)]));
                                let p = round(p + round(9. * data[at(i + 1)]));
                                data[at(i)] =
                                    next(at(i), round(round(p - data[at(i + 3)]) / 16.), ratio)?;
                                i += 2;
                            }
                            let p = round(round(3. * data[at(0)]) + round(6. * data[at(2)]));
                            data[at(1)] = next(at(1), round(round(p - data[at(4)]) / 8.), ratio)?;
                            let p = round(-data[at(i - 3)] + round(6. * data[at(i - 1)]));
                            data[at(i)] = next(
                                at(i),
                                round(round(p + round(3. * data[at(i + 1)])) / 8.),
                                ratio,
                            )?;
                            if n % 2 == 0 {
                                let p = round(
                                    round(3. * data[at(n - 6)]) - round(10. * data[at(n - 4)]),
                                );
                                data[at(n - 1)] = next(
                                    at(n - 1),
                                    round(round(p + round(15. * data[at(n - 2)])) / 8.),
                                    ratio,
                                )?;
                            }
                        }
                        Ok(())
                    })?;
                }
                Ok(())
            })?;
            stride /= 2;
        }
        Ok(())
    }

    pub fn lorenzo(
        &self,
        data: &mut [f64],
        block: usize,
        pred_dims: usize,
        selectors: &[i32],
        mut next: impl FnMut(f64) -> Result<f64>,
    ) -> Result<()> {
        let mut selector = selectors.iter();
        grid([0; 4], self.shape, [block; 4], |base| {
            let which = *selector
                .next()
                .ok_or_else(|| bad("short block selectors"))?;
            let second = match (self.rank, which) {
                // SZ3 3.1 uses the first-order stencil for both selectors in 4D.
                (_, 0) | (4, 1) => false,
                (3, 2) | (1 | 2, 1) => true,
                _ => return Err(Error::Unsupported("SZ3 regression predictor".into())),
            };
            let end = std::array::from_fn(|i| self.shape[i].min(base[i].saturating_add(block)));
            grid(base, end, [1; 4], |pos| {
                let index = (0..self.rank)
                    .map(|i| pos[i] * self.pitch[i])
                    .sum::<usize>();
                let order = if second { 3usize } else { 2 };
                let mut pred = 0.;
                for code in 1..order.pow(pred_dims as u32) {
                    // The fast 3D frontend's 2D predictor uses X and Z.
                    let mut coeff = -1.;
                    let mut neighbor = index;
                    // The fast 3D predictor sums all three axial neighbors
                    // first. The order matters for floating-point rounding.
                    let mut digits = match (self.rank, pred_dims, second, code) {
                        (3, 3, false, 3) => 4,
                        (3, 3, false, 4) => 3,
                        _ => code,
                    };
                    for k in 0..pred_dims {
                        let axis = if self.rank == 3 && pred_dims == 2 {
                            if (k == 0) == second {
                                0
                            } else {
                                2
                            }
                        } else {
                            self.rank - 1 - k
                        };
                        let dist = digits % order;
                        digits /= order;
                        if dist > pos[axis] {
                            coeff = 0.;
                            break;
                        }
                        neighbor -= dist * self.pitch[axis];
                        if dist == 1 {
                            coeff *= if second { -2. } else { -1. }
                        }
                    }
                    if coeff != 0. {
                        pred = self.round(pred + coeff * data[neighbor]);
                    }
                }
                data[index] = next(pred)?;
                Ok(())
            })
        })
    }
}
