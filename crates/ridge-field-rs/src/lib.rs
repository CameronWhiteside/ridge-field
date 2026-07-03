//! ridge-field-rs: deterministic synthetic friction-ridge prints.
//!
//! Grows a friction-ridge print by relaxing the Kücken–Champod anisotropic
//! interaction model (Düring et al. 2019, J. Math. Biol. 78:2171–2206,
//! CC BY 4.0) over a configurable boundary `Shape` and orientation `Field`.
//! All arithmetic is `f32` with fixed operation order (no `rand`, no clock,
//! no threads, no `HashMap` iteration), so a given `(spec, seed)` is
//! deterministic and yields a byte-identical print on a given
//! platform/toolchain. Cross-platform bit-identity is **not** guaranteed:
//! the pipeline calls transcendental functions (`sin`/`cos`/`atan2` in
//! `field`, `exp` in `forces`, `powf` in `shape`) that resolve to the
//! platform's libm, which can differ in the last ULP across OS/arch/toolchain
//! versions. Achieving true cross-target bit-identity would require vendoring
//! a correctly-rounded or otherwise fixed libm implementation; that is a
//! deferred option, not something this crate currently does.
#![forbid(unsafe_code)]

pub mod extract;
pub mod field;
pub mod forces;
pub mod hash;
pub mod shape;
pub mod simulate;
pub mod svg;
pub mod vec2;

pub use extract::{extract, ExtractedPrint, Minutia, MinutiaKind, Ridge};
pub use svg::{to_svg_paths, SvgView};

use field::Field;
use shape::Shape;
use simulate::SimParams;
use vec2::Rect;

/// A complete specification for a single deterministic print synthesis.
pub struct RidgeSpec {
    /// The boundary the print is grown inside.
    pub shape: Shape,
    /// The orientation field steering the relaxation.
    pub field: Field,
    /// The relaxation parameters.
    pub params: SimParams,
    /// The seed for all "randomness" in this synthesis.
    pub seed: u32,
}

/// A synthesized print: its ridges, minutiae, and the bounds they live in.
pub struct Print {
    /// The traced ridge polylines.
    pub ridges: Vec<Ridge>,
    /// The emergent minutiae.
    pub minutiae: Vec<Minutia>,
    /// The bounding rectangle of the shape used to grow this print.
    pub bounds: Rect,
}

/// Reasons `synthesize` can reject a `RidgeSpec`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum RidgeError {
    /// The shape's bounds have zero area.
    DegenerateShape,
    /// The field's background or a singularity coordinate is non-finite.
    NonFiniteField,
    /// `params.particle_count` is zero.
    ZeroParticles,
}

fn validate(spec: &RidgeSpec) -> Result<(), RidgeError> {
    if spec.params.particle_count == 0 {
        return Err(RidgeError::ZeroParticles);
    }
    if !spec.params.spacing.is_finite() || spec.params.spacing <= 0.0 {
        return Err(RidgeError::DegenerateShape);
    }
    let bounds = spec.shape.bounds();
    let area = (bounds.max.x - bounds.min.x) * (bounds.max.y - bounds.min.y);
    if area.is_nan() || area <= 0.0 {
        return Err(RidgeError::DegenerateShape);
    }
    if !spec.field.background.is_finite() {
        return Err(RidgeError::NonFiniteField);
    }
    for sing in &spec.field.singularities {
        if !sing.at.x.is_finite() || !sing.at.y.is_finite() {
            return Err(RidgeError::NonFiniteField);
        }
    }
    Ok(())
}

/// Synthesize a print from a `RidgeSpec`: relax the particle cloud, extract
/// ridges and minutiae, and report the shape's bounds. Deterministic in the
/// spec and seed.
pub fn synthesize(spec: &RidgeSpec) -> Result<Print, RidgeError> {
    validate(spec)?;
    let state = simulate::simulate(&spec.shape, &spec.field, &spec.params, spec.seed);
    let extracted = extract::extract(&state, &spec.shape, &spec.field, &spec.params);
    Ok(Print {
        ridges: extracted.ridges,
        minutiae: extracted.minutiae,
        bounds: spec.shape.bounds(),
    })
}
