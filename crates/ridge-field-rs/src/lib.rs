//! ridge-field-rs: deterministic synthetic friction-ridge prints.
//!
//! Grows a friction-ridge print by relaxing the Kücken–Champod anisotropic
//! interaction model (Düring et al. 2019, J. Math. Biol. 78:2171–2206,
//! CC BY 4.0) over a configurable boundary `Shape` and orientation `Field`.
//! All arithmetic is `f32` with fixed operation order so a given `(spec, seed)`
//! yields a byte-identical print on every platform.
#![forbid(unsafe_code)]

pub mod hash;
pub mod field;
pub mod forces;
pub mod shape;
pub mod extract;
pub mod simulate;
pub mod svg;
pub mod vec2;
