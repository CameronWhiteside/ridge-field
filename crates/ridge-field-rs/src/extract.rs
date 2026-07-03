//! Ridge extraction: turn the settled particle cloud into long, continuous
//! ridge polylines with a few emergent minutiae. Ported from `ridges.ts`.
//!
//! The relaxation (`simulate`) is what decides WHERE ridges are: it packs the
//! particles into equidistant lines. This extractor reads those lines out as
//! continuous ridges by walking the local ridge direction `s` through the
//! settled cloud: at each small step it advances along `s` and snaps
//! laterally onto the nearest supporting particle, so the ridge rides the
//! density the relaxation produced rather than a bare field streamline. A
//! ridge stops when it runs off the supporting particles (an interior
//! ENDING) or reaches the boundary. Where a ridge terminus abuts the body of
//! another ridge, that is a BIFURCATION.

use std::collections::HashMap;

use crate::field::Field;
use crate::shape::Shape;
use crate::simulate::{ParticleState, SimParams};
use crate::vec2::Vec2;

const STEP_FACTOR: f32 = 0.5;
const SNAP_WINDOW_FACTOR: f32 = 1.15;
const SNAP_STRENGTH: f32 = 0.65;
const CAPTURE_FACTOR: f32 = 1.2;
/// Consuming a lane a little under half the ridge-to-ridge gap (~2.35x
/// spacing) leaves the neighbouring ridge's particles free for their own
/// trace, so the print combs out into evenly spaced parallel ridges.
const CONSUME_FACTOR: f32 = 0.95;
const MIN_POINTS: usize = 6;
const EDGE_BAND: f32 = 0.8;

/// The kind of a ridge terminus.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum MinutiaKind {
    /// A ridge ends with no other ridge nearby.
    Ending,
    /// A ridge ends abutting the body of another ridge.
    Bifurcation,
}

/// A minutia: an emergent ridge terminus.
#[derive(Copy, Clone, Debug)]
pub struct Minutia {
    /// Whether this is an ending or a bifurcation.
    pub kind: MinutiaKind,
    /// Its position in the unit domain.
    pub at: Vec2,
}

/// A continuous ridge polyline.
#[derive(Clone, Debug)]
pub struct Ridge {
    /// The ridge's points, in walking order.
    pub points: Vec<Vec2>,
    /// Whether the ridge is a closed loop.
    pub closed: bool,
}

/// Extracted ridges and their emergent minutiae.
#[derive(Clone, Debug)]
pub struct ExtractedPrint {
    /// The traced ridge polylines.
    pub ridges: Vec<Ridge>,
    /// The emergent minutiae.
    pub minutiae: Vec<Minutia>,
}

struct Grid {
    cell: f32,
    buckets: HashMap<(i32, i32), Vec<usize>>,
}

fn cell_key(p: Vec2, cell: f32) -> (i32, i32) {
    ((p.x / cell).floor() as i32, (p.y / cell).floor() as i32)
}

fn build_grid(pts: &[Vec2], cell: f32) -> Grid {
    let mut buckets: HashMap<(i32, i32), Vec<usize>> = HashMap::new();
    for (i, p) in pts.iter().enumerate() {
        buckets.entry(cell_key(*p, cell)).or_default().push(i);
    }
    Grid { cell, buckets }
}

/// Nearest point index to `(px, py)` within `radius`, or `None`. Skips
/// indices marked `true` in `used` when provided.
fn nearest(
    px: f32,
    py: f32,
    pts: &[Vec2],
    grid: &Grid,
    radius: f32,
    used: Option<&[bool]>,
) -> Option<usize> {
    let cx = (px / grid.cell).floor() as i32;
    let cy = (py / grid.cell).floor() as i32;
    let r2 = radius * radius;
    let mut best: Option<usize> = None;
    let mut best_d2 = r2;
    for gy in (cy - 1)..=(cy + 1) {
        for gx in (cx - 1)..=(cx + 1) {
            let Some(arr) = grid.buckets.get(&(gx, gy)) else {
                continue;
            };
            for &k in arr {
                if let Some(u) = used {
                    if u[k] {
                        continue;
                    }
                }
                let dx = pts[k].x - px;
                let dy = pts[k].y - py;
                let d2 = dx * dx + dy * dy;
                if d2 < best_d2 {
                    best_d2 = d2;
                    best = Some(k);
                }
            }
        }
    }
    best
}

/// True if a point of a DIFFERENT ridge sits within `sqrt(r2)` of `p`.
fn nearest_body(
    p: Vec2,
    body_pts: &[Vec2],
    grid: &Grid,
    body_ridge: &[usize],
    self_ridge: usize,
    r2: f32,
) -> bool {
    let cx = (p.x / grid.cell).floor() as i32;
    let cy = (p.y / grid.cell).floor() as i32;
    for gy in (cy - 1)..=(cy + 1) {
        for gx in (cx - 1)..=(cx + 1) {
            let Some(arr) = grid.buckets.get(&(gx, gy)) else {
                continue;
            };
            for &k in arr {
                if body_ridge[k] == self_ridge {
                    continue;
                }
                let dx = body_pts[k].x - p.x;
                let dy = body_pts[k].y - p.y;
                if dx * dx + dy * dy < r2 {
                    return true;
                }
            }
        }
    }
    false
}

/// Laplacian smoothing of a polyline: a couple of passes nudging each
/// interior point toward the average of its neighbours (endpoints pinned).
fn smooth(points: &[Vec2], closed: bool, passes: usize, factor: f32) -> Vec<Vec2> {
    if points.len() < 3 {
        return points.to_vec();
    }
    let mut cur = points.to_vec();
    for _ in 0..passes {
        let mut next = cur.clone();
        let n = cur.len();
        let start = if closed { 0 } else { 1 };
        let end = if closed { n } else { n - 1 };
        for i in start..end {
            let a = cur[(i + n - 1) % n];
            let b = cur[(i + 1) % n];
            let target = a.add(b).scale(0.5);
            next[i] = cur[i].add(target.sub(cur[i]).scale(factor));
        }
        cur = next;
    }
    cur
}

/// Trace continuous ridges from the settled cloud and derive their emergent
/// minutiae. Deterministic given the particle state and field (particles are
/// visited in their stable seed order).
pub fn extract(state: &ParticleState, shape: &Shape, field: &Field, _params: &SimParams) -> ExtractedPrint {
    let spacing = state.ridge_spacing;
    let step = STEP_FACTOR * spacing;
    let snap_window = SNAP_WINDOW_FACTOR * spacing;
    let capture = CAPTURE_FACTOR * spacing;
    let consume = CONSUME_FACTOR * spacing;

    let pts: Vec<Vec2> = state.particles.clone();
    let n = pts.len();
    if n == 0 {
        return ExtractedPrint {
            ridges: Vec::new(),
            minutiae: Vec::new(),
        };
    }

    let grid_cell = snap_window.max(capture).max(consume);
    let grid = build_grid(&pts, grid_cell);
    let mut used = vec![false; n];
    let consume2 = consume * consume;
    let max_steps = (2.4 / step).ceil() as usize;

    let mark_used = |px: f32, py: f32, used: &mut [bool]| {
        let cx = (px / grid.cell).floor() as i32;
        let cy = (py / grid.cell).floor() as i32;
        for gy in (cy - 1)..=(cy + 1) {
            for gx in (cx - 1)..=(cx + 1) {
                let Some(arr) = grid.buckets.get(&(gx, gy)) else {
                    continue;
                };
                for &k in arr {
                    let dx = pts[k].x - px;
                    let dy = pts[k].y - py;
                    if dx * dx + dy * dy < consume2 {
                        used[k] = true;
                    }
                }
            }
        }
    };

    // Walk one direction from a start point; `sign` picks +s or -s. Returns
    // the stepped points (excluding the start) and consumes the particles it
    // rides.
    let trace_dir = |sx: f32, sy: f32, sign: f32, used: &mut [bool]| -> Vec<Vec2> {
        let mut out = Vec::new();
        let mut cx = sx;
        let mut cy = sy;
        let s0 = field.s(sx, sy);
        let mut pdx = s0.x * sign;
        let mut pdy = s0.y * sign;
        for _ in 0..max_steps {
            let s = field.s(cx, cy);
            // s is a director (+/- ambiguous): keep it aligned with the last step.
            let (mut sdx, mut sdy) = (s.x, s.y);
            if sdx * pdx + sdy * pdy < 0.0 {
                sdx = -sdx;
                sdy = -sdy;
            }
            let mut nx = cx + sdx * step;
            let mut ny = cy + sdy * step;
            // Lateral snap onto the nearest supporting particle (perp to s).
            let Some(j) = nearest(nx, ny, &pts, &grid, snap_window, None) else {
                break; // ran off the density -> ridge ends
            };
            let lx = -sdy;
            let ly = sdx;
            let lat = (pts[j].x - nx) * lx + (pts[j].y - ny) * ly;
            nx += lx * lat * SNAP_STRENGTH;
            ny += ly * lat * SNAP_STRENGTH;
            // Must stay supported and inside the shape.
            if nearest(nx, ny, &pts, &grid, capture, None).is_none() {
                break;
            }
            if shape.signed_value(Vec2::new(nx, ny)) > 1.0 {
                break;
            }
            out.push(Vec2::new(nx, ny));
            mark_used(nx, ny, used);
            pdx = nx - cx;
            pdy = ny - cy;
            cx = nx;
            cy = ny;
        }
        out
    };

    let mut ridges: Vec<Ridge> = Vec::new();
    let min_span = 2.5 * spacing;

    for i in 0..n {
        if used[i] {
            continue;
        }
        let start = pts[i];
        used[i] = true;
        let mut fwd = trace_dir(start.x, start.y, 1.0, &mut used);
        let bwd = trace_dir(start.x, start.y, -1.0, &mut used);
        mark_used(start.x, start.y, &mut used);
        let mut line: Vec<Vec2> = bwd.into_iter().rev().collect();
        line.push(start);
        line.append(&mut fwd);
        if line.len() < MIN_POINTS {
            continue;
        }
        let span = line[0].sub(*line.last().unwrap()).len();
        if span < min_span && line.len() < MIN_POINTS * 2 {
            continue;
        }
        ridges.push(Ridge {
            points: smooth(&line, false, 2, 0.5),
            closed: false,
        });
    }

    // Minutiae: an interior ridge terminus is an ENDING, unless it abuts the
    // body of another ridge (a BIFURCATION). With continuous tracing most
    // ridges run to the boundary, so these stay the exception.
    let mut body_pts: Vec<Vec2> = Vec::new();
    let mut body_ridge: Vec<usize> = Vec::new();
    for (ri, ridge) in ridges.iter().enumerate() {
        for p in &ridge.points {
            body_pts.push(*p);
            body_ridge.push(ri);
        }
    }
    let body_grid = build_grid(&body_pts, 1.3 * spacing);
    let abut2 = (1.2 * spacing) * (1.2 * spacing);
    let mut minutiae: Vec<Minutia> = Vec::new();
    for (ri, ridge) in ridges.iter().enumerate() {
        let ends = [ridge.points[0], *ridge.points.last().unwrap()];
        for end in ends {
            if shape.signed_value(end) >= EDGE_BAND {
                continue; // reached the edge
            }
            let near = nearest_body(end, &body_pts, &body_grid, &body_ridge, ri, abut2);
            minutiae.push(Minutia {
                kind: if near {
                    MinutiaKind::Bifurcation
                } else {
                    MinutiaKind::Ending
                },
                at: end,
            });
        }
    }

    ExtractedPrint { ridges, minutiae }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Field, SingKind, Singularity};
    use crate::shape::Shape;
    use crate::simulate::{simulate, SimParams};
    use crate::vec2::Vec2;

    fn print() -> (Shape, ExtractedPrint) {
        let shape = Shape::Square {
            center: Vec2::new(0.5, 0.5),
            half: 0.5,
            corner_radius: 0.0,
        };
        let field = Field {
            singularities: vec![
                Singularity {
                    kind: SingKind::Core,
                    at: Vec2::new(0.5, 0.45),
                },
                Singularity {
                    kind: SingKind::Delta,
                    at: Vec2::new(0.72, 0.72),
                },
            ],
            background: 0.0,
        };
        let params = SimParams {
            spacing: 0.03,
            particle_count: 500,
            iterations: 160,
            convergence: 1e-4,
        };
        let state = simulate(&shape, &field, &params, 1234);
        let extracted = extract(&state, &shape, &field, &params);
        (shape, extracted)
    }

    #[test]
    fn produces_ridges_all_inside_boundary() {
        let (shape, ex) = print();
        assert!(ex.ridges.len() > 4 && ex.ridges.len() < 400);
        for r in &ex.ridges {
            for p in &r.points {
                assert!(shape.signed_value(*p) < 1.15);
            }
        }
    }

    #[test]
    fn is_deterministic() {
        let (_, a) = print();
        let (_, b) = print();
        let pa: Vec<Vec<(f32, f32)>> = a
            .ridges
            .iter()
            .map(|r| r.points.iter().map(|p| (p.x, p.y)).collect())
            .collect();
        let pb: Vec<Vec<(f32, f32)>> = b
            .ridges
            .iter()
            .map(|r| r.points.iter().map(|p| (p.x, p.y)).collect())
            .collect();
        assert_eq!(pa, pb);
    }
}
