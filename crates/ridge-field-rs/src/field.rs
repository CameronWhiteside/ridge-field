//! The orientation field: a small set of singularities (cores, deltas) via the
//! Sherlock–Monro zero-pole model.
//!
//! ```text
//! theta(z) = background + 1/2 * [ SUM_deltas arg(z - delta_k)
//!                                  - SUM_cores  arg(z - core_k) ]
//! ```
//!
//! with `z = x + i y` complex. Ridges run along `s = (cos theta, sin theta)`;
//! `l = (-sin theta, cos theta)` is perpendicular. A core rotates the field by
//! `-pi` as you circle it (a loop centre); a delta by `+pi` (a triangular
//! junction). Ported from the `theta`/`s`/`l` closures inside `deriveField` in
//! `field.ts` (the profile-to-field mapping and pattern-class selection are
//! product logic and are not part of this crate).

use crate::vec2::Vec2;

/// The kind of orientation-field singularity.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum SingKind {
    /// A loop centre; rotates the field by -pi as you circle it.
    Core,
    /// A triangular junction; rotates the field by +pi as you circle it.
    Delta,
}

/// A single orientation-field singularity.
#[derive(Copy, Clone, Debug)]
pub struct Singularity {
    /// Whether this is a core or a delta.
    pub kind: SingKind,
    /// Its position in the unit domain.
    pub at: Vec2,
}

/// An orientation field built from a small set of singularities plus a
/// constant background rotation.
#[derive(Clone, Debug)]
pub struct Field {
    /// The field's cores and deltas.
    pub singularities: Vec<Singularity>,
    /// A constant background rotation added to every point.
    pub background: f32,
}

impl Field {
    /// The local ridge-flow angle at `(x, y)`, in radians.
    pub fn theta(&self, x: f32, y: f32) -> f32 {
        let mut t = self.background;
        for sing in &self.singularities {
            let d = (y - sing.at.y).atan2(x - sing.at.x);
            match sing.kind {
                SingKind::Delta => t += 0.5 * d,
                SingKind::Core => t -= 0.5 * d,
            }
        }
        t
    }

    /// The along-ridge unit direction at `(x, y)`.
    pub fn s(&self, x: f32, y: f32) -> Vec2 {
        let t = self.theta(x, y);
        Vec2::new(t.cos(), t.sin())
    }

    /// The across-ridge unit direction at `(x, y)` (perpendicular to `s`).
    pub fn l(&self, x: f32, y: f32) -> Vec2 {
        let t = self.theta(x, y);
        Vec2::new(-t.sin(), t.cos())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec2::Vec2;

    fn loop_field() -> Field {
        Field {
            singularities: vec![
                Singularity {
                    kind: SingKind::Core,
                    at: Vec2::new(0.5, 0.45),
                },
                Singularity {
                    kind: SingKind::Delta,
                    at: Vec2::new(0.7, 0.7),
                },
            ],
            background: 0.0,
        }
    }

    #[test]
    fn s_and_l_are_orthonormal() {
        let f = loop_field();
        for (x, y) in [(0.3_f32, 0.3_f32), (0.6, 0.4), (0.5, 0.8)] {
            let s = f.s(x, y);
            let l = f.l(x, y);
            assert!((s.len() - 1.0).abs() < 1e-5);
            assert!((l.len() - 1.0).abs() < 1e-5);
            assert!(s.dot(l).abs() < 1e-5);
        }
    }

    #[test]
    fn theta_is_deterministic() {
        let f = loop_field();
        assert_eq!(f.theta(0.4, 0.4), f.theta(0.4, 0.4));
    }

    #[test]
    fn moving_a_singularity_changes_theta_somewhere() {
        let a = loop_field();
        let mut b = loop_field();
        b.singularities[0].at = Vec2::new(0.52, 0.45);
        let mut differs = false;
        for gx in 1..6 {
            for gy in 1..6 {
                if (a.theta(gx as f32 / 6.0, gy as f32 / 6.0)
                    - b.theta(gx as f32 / 6.0, gy as f32 / 6.0))
                .abs()
                    > 1e-6
                {
                    differs = true;
                }
            }
        }
        assert!(differs);
    }
}
