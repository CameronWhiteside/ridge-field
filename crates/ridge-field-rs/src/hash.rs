//! Deterministic hashing + seeded PRNG. No `rand`, no clock: every "random"
//! value in the crate is derived from these so a `(spec, seed)` is reproducible.
//!
//! Inputs are treated as raw bytes (not UTF-16 code units as in the reference
//! TypeScript `charCodeAt`); all seeds used by this crate are ASCII, so the
//! two conventions agree.

/// FNV-1a 32-bit hash of a string. Stable across runs and hosts.
pub fn fnv1a32(s: &str) -> u32 {
    let mut h: u32 = 0x811c_9dc5;
    for byte in s.bytes() {
        h ^= u32::from(byte);
        h = h.wrapping_mul(0x0100_0193);
    }
    h
}

/// mulberry32 PRNG: pure, deterministic, yields successive f32 in [0, 1).
pub fn mulberry32(seed: u32) -> impl FnMut() -> f32 {
    let mut a = seed;
    move || {
        a = a.wrapping_add(0x6d2b_79f5);
        let mut t = (a ^ (a >> 15)).wrapping_mul(1 | a);
        t = t.wrapping_add((t ^ (t >> 7)).wrapping_mul(61 | t)) ^ t;
        ((t ^ (t >> 14)) as f32) / 4_294_967_296.0
    }
}

/// A sub-stream seed for a named label derived from a base seed.
pub fn sub_seed(base: u32, label: &str) -> u32 {
    fnv1a32(&format!("{base}:{label}"))
}

/// Map a u32 to an f32 in [0, 1).
pub fn unit_float(u: u32) -> f32 {
    (u as f32) / 4_294_967_296.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fnv1a32_is_stable_and_distinguishes_inputs() {
        assert_eq!(fnv1a32("abc"), fnv1a32("abc"));
        assert_ne!(fnv1a32("abc"), fnv1a32("abd"));
    }

    #[test]
    fn mulberry32_is_deterministic_and_in_unit_range() {
        let mut a = mulberry32(123);
        let mut b = mulberry32(123);
        for _ in 0..20 {
            let v = a();
            assert_eq!(v, b());
            assert!((0.0..1.0).contains(&v));
        }
    }

    #[test]
    fn sub_seed_diverges_by_label() {
        assert_ne!(sub_seed(7, "a"), sub_seed(7, "b"));
        assert_eq!(sub_seed(7, "a"), sub_seed(7, "a"));
    }
}
