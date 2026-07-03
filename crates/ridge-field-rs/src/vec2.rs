//! 2D vector in the unit domain [0,1]^2 (or view space, per context).

/// A 2D vector with `f32` components.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Vec2 {
    /// X component.
    pub x: f32,
    /// Y component.
    pub y: f32,
}

impl Vec2 {
    /// Construct a vector from components.
    pub fn new(x: f32, y: f32) -> Self {
        Self { x, y }
    }
    /// Componentwise addition.
    // Named `add`/`sub` (rather than the `std::ops::Add`/`Sub` traits) per the
    // crate's canonical Vec2 API.
    #[allow(clippy::should_implement_trait)]
    pub fn add(self, o: Vec2) -> Vec2 {
        Vec2::new(self.x + o.x, self.y + o.y)
    }
    /// Componentwise subtraction.
    #[allow(clippy::should_implement_trait)]
    pub fn sub(self, o: Vec2) -> Vec2 {
        Vec2::new(self.x - o.x, self.y - o.y)
    }
    /// Scalar multiplication.
    pub fn scale(self, k: f32) -> Vec2 {
        Vec2::new(self.x * k, self.y * k)
    }
    /// Dot product.
    pub fn dot(self, o: Vec2) -> f32 {
        self.x * o.x + self.y * o.y
    }
    /// Euclidean length.
    pub fn len(self) -> f32 {
        self.dot(self).sqrt()
    }
    /// Unit vector in the same direction, or the zero vector if this is zero.
    pub fn normalized(self) -> Vec2 {
        let l = self.len();
        if l == 0.0 {
            Vec2::new(0.0, 0.0)
        } else {
            self.scale(1.0 / l)
        }
    }
}

/// An axis-aligned bounding rectangle.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Rect {
    /// Minimum corner (smallest x, y).
    pub min: Vec2,
    /// Maximum corner (largest x, y).
    pub max: Vec2,
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ops_and_norm() {
        let a = Vec2::new(3.0, 4.0);
        assert_eq!(a.len(), 5.0);
        assert_eq!(a.scale(2.0), Vec2::new(6.0, 8.0));
        assert_eq!(a.sub(Vec2::new(1.0, 1.0)), Vec2::new(2.0, 3.0));
        assert_eq!(a.dot(Vec2::new(1.0, 0.0)), 3.0);
        let n = a.normalized();
        assert!((n.len() - 1.0).abs() < 1e-6);
        assert_eq!(Vec2::new(0.0, 0.0).normalized(), Vec2::new(0.0, 0.0));
    }
}
