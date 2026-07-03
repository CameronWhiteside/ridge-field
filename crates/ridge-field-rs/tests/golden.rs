use ridge_field_rs::field::{Field, SingKind, Singularity};
use ridge_field_rs::shape::Shape;
use ridge_field_rs::simulate::SimParams;
use ridge_field_rs::svg::SvgView;
use ridge_field_rs::vec2::Vec2;
use ridge_field_rs::{synthesize, to_svg_paths, MinutiaKind, RidgeSpec};

// GOLDEN: observed for spec(7) on first run.
const GOLDEN_MINUTIAE_TOTAL: usize = 41;
const GOLDEN_MINUTIAE_ENDINGS: usize = 8;
const GOLDEN_MINUTIAE_BIFURCATIONS: usize = 33;

fn spec(seed: u32) -> RidgeSpec {
    RidgeSpec {
        shape: Shape::Square {
            center: Vec2::new(0.5, 0.5),
            half: 0.5,
            corner_radius: 0.0,
        },
        field: Field {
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
        },
        params: SimParams {
            spacing: 0.03,
            particle_count: 500,
            iterations: 160,
            convergence: 1e-4,
        },
        seed,
    }
}

#[test]
fn synthesize_is_byte_identical_for_same_spec() {
    let a = to_svg_paths(
        &synthesize(&spec(7)).unwrap().ridges,
        SvgView {
            width: 200.0,
            height: 200.0,
        },
    );
    let b = to_svg_paths(
        &synthesize(&spec(7)).unwrap().ridges,
        SvgView {
            width: 200.0,
            height: 200.0,
        },
    );
    assert_eq!(a, b);
}

#[test]
fn synthesize_changes_with_seed() {
    let a = to_svg_paths(
        &synthesize(&spec(7)).unwrap().ridges,
        SvgView {
            width: 200.0,
            height: 200.0,
        },
    );
    let b = to_svg_paths(
        &synthesize(&spec(8)).unwrap().ridges,
        SvgView {
            width: 200.0,
            height: 200.0,
        },
    );
    assert_ne!(a, b);
}

#[test]
fn synthesize_changes_when_a_singularity_moves() {
    let base = spec(7);
    let mut moved = spec(7);
    moved.field.singularities[0].at = Vec2::new(0.55, 0.45);
    let a = to_svg_paths(
        &synthesize(&base).unwrap().ridges,
        SvgView {
            width: 200.0,
            height: 200.0,
        },
    );
    let b = to_svg_paths(
        &synthesize(&moved).unwrap().ridges,
        SvgView {
            width: 200.0,
            height: 200.0,
        },
    );
    assert_ne!(a, b);
}

#[test]
fn rejects_zero_particles() {
    let mut s = spec(7);
    s.params.particle_count = 0;
    assert!(matches!(
        synthesize(&s),
        Err(ridge_field_rs::RidgeError::ZeroParticles)
    ));
}

#[test]
fn rejects_degenerate_shape() {
    let mut s = spec(7);
    s.shape = Shape::Square {
        center: Vec2::new(0.5, 0.5),
        half: 0.0,
        corner_radius: 0.0,
    };
    assert!(matches!(
        synthesize(&s),
        Err(ridge_field_rs::RidgeError::DegenerateShape)
    ));
}

#[test]
fn rejects_non_finite_field() {
    let mut s = spec(7);
    s.field.background = f32::NAN;
    assert!(matches!(
        synthesize(&s),
        Err(ridge_field_rs::RidgeError::NonFiniteField)
    ));

    let mut s2 = spec(7);
    s2.field.singularities[0].at = Vec2::new(f32::INFINITY, 0.45);
    assert!(matches!(
        synthesize(&s2),
        Err(ridge_field_rs::RidgeError::NonFiniteField)
    ));
}

#[test]
fn rejects_non_positive_spacing() {
    let mut s = spec(7);
    s.params.spacing = 0.0;
    assert!(matches!(
        synthesize(&s),
        Err(ridge_field_rs::RidgeError::DegenerateShape)
    ));
}

#[test]
fn golden_first_ridge_is_stable() {
    // Regression guard: pin the first path string. On the FIRST run, capture the
    // printed value and paste it here; thereafter it must not change.
    let paths = to_svg_paths(
        &synthesize(&spec(7)).unwrap().ridges,
        SvgView {
            width: 200.0,
            height: 200.0,
        },
    );
    let first = &paths[0];
    // GOLDEN: replace the expected string below with the captured value on first run.
    let expected = include_str!("golden_first_ridge.txt").trim_end();
    assert_eq!(first, expected);
}

#[test]
fn golden_minutiae_are_stable() {
    // Regression guard: pin the emergent minutiae for spec(7). On the FIRST
    // run, capture the observed counts and hard-code them here; thereafter
    // they must not change.
    let minutiae = synthesize(&spec(7)).unwrap().minutiae;
    let total = minutiae.len();
    let endings = minutiae
        .iter()
        .filter(|m| m.kind == MinutiaKind::Ending)
        .count();
    let bifurcations = minutiae
        .iter()
        .filter(|m| m.kind == MinutiaKind::Bifurcation)
        .count();
    // GOLDEN: observed on first run.
    assert_eq!(total, GOLDEN_MINUTIAE_TOTAL);
    assert_eq!(endings, GOLDEN_MINUTIAE_ENDINGS);
    assert_eq!(bifurcations, GOLDEN_MINUTIAE_BIFURCATIONS);
}
