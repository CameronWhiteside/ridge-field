//! The print boundary in the unit domain. Particles seed inside a `Shape` and
//! ridges are clipped to it. Two variants: an axis-aligned (optionally
//! rounded) `Square`, and a `Superellipse` (rounded-rectangle-to-ellipse
//! family), ported from `boundary.ts`.

use crate::vec2::{Rect, Vec2};

/// A boundary shape. `signed_value` is <= 1.0 inside, 1.0 on the edge, > 1.0
/// outside.
#[derive(Copy, Clone, Debug)]
pub enum Shape {
    /// An axis-aligned square, optionally with rounded corners.
    Square {
        /// Center of the square.
        center: Vec2,
        /// Half of the side length.
        half: f32,
        /// Corner rounding radius (0.0 for sharp corners).
        corner_radius: f32,
    },
    /// A superellipse: `|dx/rx|^exponent + |dy/ry|^exponent <= 1`.
    Superellipse {
        /// Center of the superellipse.
        center: Vec2,
        /// Horizontal radius.
        rx: f32,
        /// Vertical radius.
        ry: f32,
        /// Superellipse exponent: 2 = ellipse, >2 fuller (more rectangular).
        exponent: f32,
    },
}

impl Shape {
    /// Signed membership value: <= 1.0 inside, 1.0 on the edge, > 1.0 outside.
    pub fn signed_value(&self, p: Vec2) -> f32 {
        match *self {
            Shape::Square {
                center,
                half,
                corner_radius,
            } => {
                let dx = (p.x - center.x).abs();
                let dy = (p.y - center.y).abs();
                if corner_radius <= 0.0 {
                    return dx.max(dy) / half;
                }
                let inset = (half - corner_radius).max(0.0);
                let qx = (dx - inset).max(0.0);
                let qy = (dy - inset).max(0.0);
                if qx > 0.0 && qy > 0.0 {
                    (inset + (qx * qx + qy * qy).sqrt()) / half
                } else {
                    dx.max(dy) / half
                }
            }
            Shape::Superellipse {
                center,
                rx,
                ry,
                exponent,
            } => {
                let u = ((p.x - center.x) / rx).abs();
                let v = ((p.y - center.y) / ry).abs();
                u.powf(exponent) + v.powf(exponent)
            }
        }
    }

    /// Whether `p` is inside (or on the boundary of) the shape.
    pub fn is_inside(&self, p: Vec2) -> bool {
        self.signed_value(p) <= 1.0
    }

    /// Push a point back onto the boundary if it has drifted outside (a
    /// radial clamp about the shape's center).
    pub fn clamp_inside(&self, p: Vec2) -> Vec2 {
        let val = self.signed_value(p);
        if val <= 1.0 {
            return p;
        }
        match *self {
            Shape::Square {
                center,
                corner_radius,
                ..
            } if corner_radius <= 0.0 => {
                // Sharp corners: `signed_value` is homogeneous degree-1 in the
                // offset from `center`, so a single radial rescale by `1/val`
                // lands exactly on the boundary.
                let offset = p.sub(center);
                center.add(offset.scale(1.0 / val))
            }
            Shape::Square { center, .. } => {
                // Rounded corners: the `inset` term breaks the homogeneity
                // that makes a single radial rescale exact, so bisect along
                // the ray from `center` through `p` for the `t` that lands
                // `signed_value` on the boundary.
                let offset = p.sub(center);
                let mut lo = 0.0f32;
                let mut hi = 1.0f32;
                for _ in 0..40 {
                    let mid = 0.5 * (lo + hi);
                    let candidate = center.add(offset.scale(mid));
                    if self.signed_value(candidate) > 1.0 {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                center.add(offset.scale(lo))
            }
            Shape::Superellipse {
                center, exponent, ..
            } => {
                let offset = p.sub(center);
                let scale = 1.0 / val.powf(1.0 / exponent);
                center.add(offset.scale(scale))
            }
        }
    }

    /// The axis-aligned bounding rectangle of the shape.
    pub fn bounds(&self) -> Rect {
        match *self {
            Shape::Square { center, half, .. } => Rect {
                min: Vec2::new(center.x - half, center.y - half),
                max: Vec2::new(center.x + half, center.y + half),
            },
            Shape::Superellipse { center, rx, ry, .. } => Rect {
                min: Vec2::new(center.x - rx, center.y - ry),
                max: Vec2::new(center.x + rx, center.y + ry),
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec2::Vec2;

    fn unit_square() -> Shape {
        Shape::Square {
            center: Vec2::new(0.5, 0.5),
            half: 0.5,
            corner_radius: 0.0,
        }
    }

    #[test]
    fn square_inside_outside() {
        let s = unit_square();
        assert!(s.is_inside(Vec2::new(0.5, 0.5)));
        assert!(s.is_inside(Vec2::new(0.9, 0.1)));
        assert!(!s.is_inside(Vec2::new(1.2, 0.5)));
    }

    #[test]
    fn square_clamp_pulls_outside_point_to_edge() {
        let s = unit_square();
        let clamped = s.clamp_inside(Vec2::new(1.5, 0.5));
        assert!(s.signed_value(clamped) <= 1.0 + 1e-5);
    }

    #[test]
    fn rounded_square_clamp_lands_inside_boundary() {
        let s = Shape::Square {
            center: Vec2::new(0.5, 0.5),
            half: 0.5,
            corner_radius: 0.15,
        };
        let outside_points = [
            Vec2::new(1.5, 0.5),
            Vec2::new(0.5, -0.7),
            Vec2::new(1.4, 1.4), // outside near a rounded corner
            Vec2::new(-0.3, -0.3),
            Vec2::new(2.0, 0.55),
        ];
        for p in outside_points {
            let clamped = s.clamp_inside(p);
            assert!(
                s.signed_value(clamped) <= 1.0 + 1e-4,
                "point {:?} clamped to {:?} with signed_value {}",
                p,
                clamped,
                s.signed_value(clamped)
            );
        }
    }

    #[test]
    fn superellipse_matches_reference_convention() {
        let s = Shape::Superellipse {
            center: Vec2::new(0.5, 0.5),
            rx: 0.46,
            ry: 0.485,
            exponent: 2.35,
        };
        assert!(s.is_inside(Vec2::new(0.5, 0.5)));
        assert!(!s.is_inside(Vec2::new(0.99, 0.99)));
    }

    #[test]
    fn bounds_wraps_the_shape() {
        let b = unit_square().bounds();
        assert!(b.min.x <= 0.0 && b.max.x >= 1.0);
    }
}
