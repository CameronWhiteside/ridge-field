//! The Kücken–Champod interaction force (Düring et al. 2019). Two isotropic
//! radial kernels combine into an anisotropic force steered by the field:
//! short-range repulsion, long-range attraction. See docs for the derivation.

/// Paper baseline repulsion quadratic coefficient (lambda = 1).
pub const BASE_ALPHA: f32 = 270.0;
/// Paper baseline repulsion constant term (lambda = 1).
pub const BASE_BETA: f32 = 0.1;
/// Paper baseline attraction linear coefficient (lambda = 1).
pub const BASE_GAMMA: f32 = 35.0;
/// Paper baseline attraction decay rate (lambda = 1).
pub const BASE_EA: f32 = 95.0;
/// Paper baseline repulsion decay rate (lambda = 1).
pub const BASE_ER: f32 = 100.0;
/// Attraction weakening factor for the along-ridge coefficient.
pub const BASE_CHI: f32 = 0.1;
/// Empirical length calibration; see forces.ts "Calibration".
pub const BASE_SPACING: f32 = 0.00104;
/// Neighbor cutoff as a multiple of ridge spacing.
pub const CUTOFF_SPACINGS: f32 = 2.4;

/// Force coefficients rescaled for a target ridge spacing.
#[derive(Copy, Clone, Debug)]
pub struct ForceCoeffs {
    /// Repulsion quadratic coefficient.
    pub alpha: f32,
    /// Repulsion constant term.
    pub beta: f32,
    /// Attraction linear coefficient.
    pub gamma: f32,
    /// Attraction decay rate.
    pub e_a: f32,
    /// Repulsion decay rate.
    pub e_r: f32,
    /// Attraction weakening factor for the along-ridge coefficient.
    pub chi: f32,
    /// Distance beyond which the force is treated as zero.
    pub cutoff: f32,
}

/// Coefficients whose equilibrium ridge spacing is ~`spacing`, by rescaling the
/// paper baseline by lambda = spacing / BASE_SPACING.
pub fn coeffs_for_spacing(spacing: f32) -> ForceCoeffs {
    let lambda = spacing / BASE_SPACING;
    ForceCoeffs {
        alpha: BASE_ALPHA / (lambda * lambda),
        beta: BASE_BETA,
        gamma: BASE_GAMMA / lambda,
        e_a: BASE_EA / lambda,
        e_r: BASE_ER / lambda,
        chi: BASE_CHI,
        cutoff: CUTOFF_SPACINGS * spacing,
    }
}

/// Repulsion kernel (positive).
pub fn f_r(d: f32, c: &ForceCoeffs) -> f32 {
    (c.alpha * d * d + c.beta) * (-c.e_r * d).exp()
}
/// Attraction kernel (negative).
pub fn f_a(d: f32, c: &ForceCoeffs) -> f32 {
    -c.gamma * d * (-c.e_a * d).exp()
}
/// Along-ridge coefficient.
pub fn f_s(d: f32, c: &ForceCoeffs) -> f32 {
    c.chi * f_a(d, c) + f_r(d, c)
}
/// Across-ridge coefficient.
pub fn f_l(d: f32, c: &ForceCoeffs) -> f32 {
    f_a(d, c) + f_r(d, c)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn repulsion_positive_attraction_negative() {
        let c = coeffs_for_spacing(0.03);
        for r in [0.005_f32, 0.01, 0.02, 0.04] {
            assert!(f_r(r, &c) > 0.0);
            assert!(f_a(r, &c) < 0.0);
        }
    }
    #[test]
    fn f_s_less_attractive_than_f_l() {
        let c = coeffs_for_spacing(0.03);
        for r in [0.01_f32, 0.02, 0.03] {
            assert!(f_s(r, &c) > f_l(r, &c));
        }
    }
    #[test]
    fn coeffs_scale_length_monotonically() {
        let fine = coeffs_for_spacing(0.02);
        let coarse = coeffs_for_spacing(0.05);
        assert!(coarse.e_r < fine.e_r);
        assert!(coarse.cutoff > fine.cutoff);
    }
}
