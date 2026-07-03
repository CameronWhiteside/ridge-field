//! The anisotropic interaction relaxation. Particles start from a seeded
//! quasi-random cloud and evolve by explicit Euler under the Kücken–Champod
//! force steered by the orientation field, until they self-organize into
//! equidistant ridge lines flowing along `s`. Ported from `simulate.ts`.
//!
//! `dx_j/dt = SUM over neighbors k of F(x_j - x_k, field at x_j)`
//!
//! A uniform spatial-bucket grid (cell size = force cutoff) makes each step
//! `O(N * local_neighbors)` rather than `O(N^2)`.

use crate::field::Field;
use crate::forces::{coeffs_for_spacing, f_l, f_s, ForceCoeffs};
use crate::hash::mulberry32;
use crate::shape::Shape;
use crate::vec2::Vec2;

/// Fixed Euler time step, matching the reference implementation's default.
const DT: f32 = 0.06;
/// Guard multiplier on rejection-sampling attempts (per requested particle).
const SEED_GUARD_MULTIPLIER: usize = 40;

/// Tunable parameters for a single relaxation run.
#[derive(Copy, Clone, Debug)]
pub struct SimParams {
    /// Target equilibrium ridge spacing (domain units).
    pub spacing: f32,
    /// Number of particles to seed.
    pub particle_count: usize,
    /// Maximum number of relaxation steps.
    pub iterations: usize,
    /// Stop early once mean displacement falls below this (domain units).
    pub convergence: f32,
}

/// The result of relaxing a particle cloud to a near-stationary ridge state.
#[derive(Clone, Debug)]
pub struct ParticleState {
    /// The settled particle positions.
    pub particles: Vec<Vec2>,
    /// The ridge spacing used for this run.
    pub ridge_spacing: f32,
    /// The mean displacement of the final step.
    pub final_displacement: f32,
    /// Per-step mean displacement, in order, so convergence is observable.
    pub displacement_history: Vec<f32>,
    /// The number of steps actually run (may be less than `params.iterations`
    /// if convergence was reached early).
    pub iterations: usize,
}

/// Seed `count` particles uniformly inside the shape (rejection sampling).
/// May return fewer than `count` particles if the shape is small/degenerate
/// relative to its bounds and the sampling guard is exhausted.
fn seed_particles(count: usize, seed: u32, shape: &Shape) -> Vec<Vec2> {
    let mut rng = mulberry32(seed);
    let mut particles = Vec::with_capacity(count);
    let mut guard = 0usize;
    let max_guard = count.saturating_mul(SEED_GUARD_MULTIPLIER);
    while particles.len() < count && guard < max_guard {
        guard += 1;
        let p = Vec2::new(rng(), rng());
        if shape.is_inside(p) {
            particles.push(p);
        }
    }
    particles
}

struct Grid {
    cell: f32,
    cols: usize,
    rows: usize,
    buckets: Vec<Vec<usize>>,
}

fn cell_index(v: f32, cell: f32, count: usize) -> usize {
    let idx = (v / cell).floor();
    if idx < 0.0 {
        0
    } else {
        (idx as usize).min(count - 1)
    }
}

fn build_grid(particles: &[Vec2], cell: f32) -> Grid {
    let cols = (1.0f32 / cell).ceil().max(1.0) as usize + 1;
    let rows = cols;
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); cols * rows];
    for (i, p) in particles.iter().enumerate() {
        let cx = cell_index(p.x, cell, cols);
        let cy = cell_index(p.y, cell, rows);
        buckets[cy * cols + cx].push(i);
    }
    Grid {
        cell,
        cols,
        rows,
        buckets,
    }
}

/// Net force on particle `j` from neighbors within the cutoff.
fn force_on(j: usize, particles: &[Vec2], grid: &Grid, field: &Field, c: &ForceCoeffs) -> Vec2 {
    let pj = particles[j];
    let s = field.s(pj.x, pj.y);
    let l = field.l(pj.x, pj.y);
    let cx = cell_index(pj.x, grid.cell, grid.cols) as isize;
    let cy = cell_index(pj.y, grid.cell, grid.rows) as isize;
    let cutoff2 = c.cutoff * c.cutoff;
    let mut fx = 0.0f32;
    let mut fy = 0.0f32;

    for gy in (cy - 1)..=(cy + 1) {
        if gy < 0 || gy as usize >= grid.rows {
            continue;
        }
        for gx in (cx - 1)..=(cx + 1) {
            if gx < 0 || gx as usize >= grid.cols {
                continue;
            }
            let bucket = &grid.buckets[gy as usize * grid.cols + gx as usize];
            for &k in bucket {
                if k == j {
                    continue;
                }
                let dx = pj.x - particles[k].x;
                let dy = pj.y - particles[k].y;
                let r2 = dx * dx + dy * dy;
                if r2 >= cutoff2 || r2 == 0.0 {
                    continue;
                }
                let r = r2.sqrt();
                let sd = s.x * dx + s.y * dy;
                let ld = l.x * dx + l.y * dy;
                // Full attraction (f_l) acts ALONG s so cells chain into tight
                // ridge lines in the s direction; the reduced coefficient
                // (f_s, with chi) acts across l so adjacent ridges stay
                // spaced apart. This is "ridges run along s".
                let c_along = f_l(r, c);
                let c_across = f_s(r, c);
                fx += c_along * sd * s.x + c_across * ld * l.x;
                fy += c_along * sd * s.y + c_across * ld * l.y;
            }
        }
    }
    Vec2::new(fx, fy)
}

/// Relax a particle cloud under the anisotropic interaction force to a
/// near-stationary ridge state. Deterministic in `(shape, field, params, seed)`.
pub fn simulate(shape: &Shape, field: &Field, params: &SimParams, seed: u32) -> ParticleState {
    let spacing = params.spacing;
    let coeffs = coeffs_for_spacing(spacing);
    let max_step = 0.4 * spacing;

    let mut particles = seed_particles(params.particle_count, seed, shape);
    let mut displacement_history = Vec::with_capacity(params.iterations);
    let mut final_displacement = 0.0f32;
    let mut ran_iterations = 0usize;

    for _step in 0..params.iterations {
        ran_iterations += 1;
        let grid = build_grid(&particles, coeffs.cutoff);
        let mut disp: Vec<Vec2> = Vec::with_capacity(particles.len());
        for j in 0..particles.len() {
            let f = force_on(j, &particles, &grid, field, &coeffs);
            let mut sx = DT * f.x;
            let mut sy = DT * f.y;
            let mag = sx.hypot(sy);
            if mag > max_step {
                sx = (sx / mag) * max_step;
                sy = (sy / mag) * max_step;
            }
            disp.push(Vec2::new(sx, sy));
        }
        let mut sum_mag = 0.0f32;
        for j in 0..particles.len() {
            let moved = shape.clamp_inside(particles[j].add(disp[j]));
            particles[j] = moved;
            sum_mag += disp[j].x.hypot(disp[j].y);
        }
        let mean = if particles.is_empty() {
            0.0
        } else {
            sum_mag / particles.len() as f32
        };
        displacement_history.push(mean);
        final_displacement = mean;
        if params.convergence > 0.0 && mean < params.convergence {
            break;
        }
    }

    ParticleState {
        particles,
        ridge_spacing: spacing,
        final_displacement,
        displacement_history,
        iterations: ran_iterations,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Field, SingKind, Singularity};
    use crate::shape::Shape;
    use crate::vec2::Vec2;

    fn setup() -> (Shape, Field, SimParams) {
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
            particle_count: 400,
            iterations: 160,
            convergence: 1e-4,
        };
        (shape, field, params)
    }

    #[test]
    fn relaxation_converges() {
        let (shape, field, params) = setup();
        let state = simulate(&shape, &field, &params, 1234);
        let h = &state.displacement_history;
        assert!(h.len() > 20);
        let early: f32 = h[2..12].iter().sum::<f32>() / 10.0;
        let late: f32 = h[h.len() - 10..].iter().sum::<f32>() / 10.0;
        assert!(late < early * 0.6);
        assert!(state.final_displacement < 0.1 * params.spacing);
    }

    #[test]
    fn is_deterministic() {
        let (shape, field, params) = setup();
        let a = simulate(&shape, &field, &params, 1234);
        let b = simulate(&shape, &field, &params, 1234);
        assert_eq!(a.particles, b.particles);
    }

    #[test]
    fn all_particles_inside() {
        let (shape, field, params) = setup();
        let state = simulate(&shape, &field, &params, 1234);
        for p in &state.particles {
            assert!(shape.signed_value(*p) <= 1.0 + 1e-4);
        }
    }
}
