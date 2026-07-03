# ridge-field

A pure-Rust library that deterministically synthesizes a friction-ridge print
(a fingerprint-like pattern) from an explicit boundary shape and orientation
field, using the Kücken–Champod anisotropic interaction model. Given the same
spec and seed, it produces a byte-identical print on a given platform/toolchain.
Cross-platform bit-identity is not guaranteed, since transcendental functions
(`sin`/`cos`/`atan2`/`exp`/`powf`) resolve to the platform's libm and can differ
in the last ULP across OS/arch. True cross-target bit-identity would require
vendoring a correctly-rounded/fixed libm — a deferred option.

Status: in development.

## Attribution

This library implements the anisotropic interaction model for simulating
fingerprints described in:

> Düring, B., Gottschlich, C., Huckemann, S., Kreusser, L.M., Schönlieb, C.-B.
> (2019). An anisotropic interaction model for simulating fingerprints.
> *Journal of Mathematical Biology*, 78, 2171–2206.
> doi:[10.1007/s00285-019-01338-3](https://doi.org/10.1007/s00285-019-01338-3)
> (Open Access, CC BY 4.0).

We implement this model with modifications (configurable boundary and field,
ridge extraction, SVG rendering). Our code is MIT licensed.

See [`docs/2026-07-03-ridge-field-library-design.md`](docs/2026-07-03-ridge-field-library-design.md)
for the full design spec.
