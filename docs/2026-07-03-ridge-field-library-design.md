# ridge-field: Design Spec

> This is the design spec for this repository.

**Goal:** A deterministic, high-performance library that grows synthetic friction-ridge prints from a configurable boundary and orientation field, implementing the anisotropic interaction model of Düring et al. (2019). Rust core, shipped as WASM (browser + Cloudflare Workers) and as a native binary (Cloudflare Container batch), with a thin TypeScript wrapper published to npm.

**Non-goals:** Fingerprint *matching* / recognition. Anatomically exact palm/hand modeling. Any handprint-product-specific coupling inside the library (the product is just one consumer that passes a square).

---

## 1. Motivation and context

The handprint web app already contains a pure-TypeScript implementation of this model at `handprint-web/src/lib/fingerprint/` (~1500 lines: `hash → field → forces → simulate → ridges → svg → boundary → synthesize`). It works and is framework-agnostic, but:

1. It is a single fingertip shape hardcoded into the boundary, and the consumer wants **arbitrary configurable boundaries** (square, circle, polygon, SDFs, boolean combos).
2. It settles a dense print in ~660ms in JS, which is fine for one glyph but **cannot scale** to ~1,000,000 prints for batch generation.
3. It is buried in an app repo; it deserves to be a **standalone, open-source, npm-published library** with a core that a systems programmer would respect.

This spec extracts the model into a new repo, generalizes the boundary and field into a small configurable algebra, and reimplements the hot path in Rust so the same code serves realtime single-print rendering and 1M-scale batch generation.

### The model (unchanged in substance)

Particles (Merkel cells) `x_j` on a 2D domain evolve by
`dx_j/dt = (1/N) Σ_{k≠j, |d|<cutoff} F(x_j − x_k, T(x_j))`, `d = x_j − x_k`,
with an anisotropic force steered by an orientation tensor field
`T(x) = χ·s(x)⊗s(x) + l(x)⊗l(x)`, ridges running along the smallest-stress direction `s`,
`F(d,T) = f_s(|d|)·(s·d)·s + f_l(|d|)·(l·d)·l`,
Kücken–Champod coefficients `f_R(d) = (α|d|² + β)·exp(−e_R|d|)`, `f_A(d) = −γ|d|·exp(−e_A|d|)`, `f_s ≈ χ·f_A + f_R`, `f_l ≈ f_A + f_R`, base params `α=270, β=0.1, γ=35, e_A=95, e_R=100, χ=0.2`, cutoff 0.5. Particles relax into equidistant ridge lines along `s`; minutiae (bifurcations, endings) emerge. The orientation field is built from Sherlock–Monro zero-pole singularities. This is the existing TS behavior; Rust reproduces it.

### License and attribution

The paper is **Open Access under CC BY 4.0** (J. Math. Biol. 78:2171–2206, 2019, doi:10.1007/s00285-019-01338-3). A public repo is unambiguously permitted; the algorithm itself is not copyrightable regardless. The repo will carry:
- Our code under **MIT**.
- A `CITATION.cff` and a README "References / Attribution" section citing the paper in full, linking CC BY 4.0, and stating that we implement the model with modifications (configurable boundary/field, ridge extraction, rendering).

---

## 2. Architecture

One Rust core, three delivery targets, one thin TS wrapper. Repo is a Cargo workspace + a pnpm-less single npm package folder.

```
ridge-field/                      (public repo, MIT)
├── crates/
│   ├── ridge-field-rs/           (the core crate: pure Rust, no I/O, no wasm/napi deps)
│   │   └── src/ { hash, shape, field, forces, simulate, extract, svg, lib }.rs
│   ├── ridge-field-wasm/         (wasm-bindgen shim over ridge-field-rs → wasm-pack output)
│   └── ridge-field-cli/          (native batch binary: rayon fan-out, streams prints to stdout/files)
├── packages/
│   └── ridge-field-ts/           (npm package: bundles the wasm-pack artifact + ergonomic TS API)
├── docs/                         (this spec + model derivation)
├── CITATION.cff
├── LICENSE            (MIT)
└── README.md
```

- **`ridge-field-rs`** — the whole pipeline over flat `f32`/`u32` buffers. No target-specific dependencies. This is where correctness and speed live and where all math unit tests run.
- **WASM** (`ridge-field-wasm` via `wasm-pack`) — runs in the **browser** (the live glyph) and in **Cloudflare Workers** (Workers execute WASM natively). Single-print latency target well under one frame for typical configs.
- **Native** (`ridge-field-cli`) — runs in a **Cloudflare Container** (or anywhere) for the **1M batch** job: reads a spec + a list of seeds, uses `rayon` to fan prints across cores, streams results out (NDJSON or a directory of SVGs). Same core crate; no reimplementation.
- **`ridge-field-ts`** — the npm package developers install. Wraps the wasm artifact with an ergonomic, typed builder API and the shape-algebra constructors. Zero heavy deps.

### Determinism as a hard contract

Same `(spec, seed)` produces a **byte-identical** print on every target (browser WASM, Worker WASM, native). To guarantee this across platforms:
- All arithmetic is `f32` with a fixed operation order; no reliance on FMA/`fast-math`. No threading inside a single print (batch parallelism is across independent prints, so per-print determinism is unaffected).
- A deterministic PRNG (`fnv1a32` seed → `mulberry32`-equivalent) ported verbatim from the TS lib.
- A **cross-target golden test**: a fixed set of `(spec, seed)` cases with committed golden ridge outputs; the native test suite and a WASM smoke test both assert equality against the goldens, proving a Worker and the batch container agree.

---

## 3. The configurable boundary (shape algebra)

The boundary stops being a hardcoded shape and becomes a first-class input. Everything lowers to a signed-distance function `sdf(x, y) -> f32` (negative inside, positive outside); the simulation and ridge tracing only ever consult `sdf` and its gradient.

**Primitives** (each a constructor returning a `Shape`):
- `rect(w, h)`, `square(s)`, with optional `corner_radius`
- `circle(r)`, `ellipse(rx, ry)`, `superellipse(rx, ry, n)`
- `regular_polygon(sides, r)`, `polygon(points)`
- `sdf(fn)` — raw escape hatch for any mathematical shape

**Combinators:**
- `union(a, b)`, `intersection(a, b)`, `difference(a, b)` (standard min/max SDF ops; smooth variants optional, YAGNI for v1 unless needed)
- `transform(shape, { translate, rotate, scale })`

A `Shape` is a small enum/tree evaluated to an `sdf`. **Handprint's config is simply `square(...)`** with hard or lightly-rounded corners (chosen at integration time; default hard corners for the clean mathematical look). The old fingertip superellipse remains expressible as `superellipse(...)` for anyone who wants it.

---

## 4. The configurable orientation field

The field is also an input, not a fixed derivation. A `Field` is:
- a set of **singularities** — `core(position, kind: loop|whorl, strength)` and `delta(position, strength)` — combined by the Sherlock–Monro zero-pole formula `θ(z) = background + ½·[Σ_deltas arg(z − δ) − Σ_cores arg(z − c)]`, and
- a **background flow** angle or function (default constant; `flow(fn)` escape hatch),
- optional **windowing** so a singularity's influence is local (Gaussian window), enabling composite fields.

`deriveField` in the TS lib currently maps a handprint profile → a field; that mapping is **product logic and stays in the handprint app**, not in `ridge-field`. The library exposes the primitives to *build* a field; the handprint app keeps its "profile → square boundary + field" mapping as a thin adapter on top of `ridge-field-ts`.

---

## 5. Public API

### Rust (`ridge-field-rs`)

```rust
pub struct RidgeSpec {
    pub shape: Shape,          // boundary
    pub field: Field,          // orientation field
    pub params: SimParams,     // spacing, particle target, iterations, force coeffs (defaults provided)
    pub seed: u32,
}
pub struct Print {
    pub ridges: Vec<Ridge>,        // polylines (Vec<Vec2>)
    pub minutiae: Vec<Minutia>,    // endings + bifurcations
    pub bounds: Rect,
}
pub fn synthesize(spec: &RidgeSpec) -> Print;   // one call: derive → simulate → extract
// plus the staged fns for advanced use: simulate(&spec) -> ParticleState; extract(&state, &spec) -> Print
pub fn to_svg_paths(print: &Print, view: SvgView) -> Vec<String>;  // Catmull-Rom smoothed paths
```

### TypeScript (`ridge-field-ts`)

```ts
import { synthesize, shapes, field, toSvgPaths } from 'ridge-field-ts';
const spec = {
  shape: shapes.square(1),                 // or circle/polygon/union(...)/sdf(...)
  field: field({ cores: [...], deltas: [...], background: 0 }),
  params: { spacing: 0.019, seed: 1234 },
};
const print = await synthesize(spec);      // returns { ridges, minutiae, bounds }
const paths = toSvgPaths(print, { width: 200, height: 200 });
```

The TS package lazy-inits the WASM module once and memoizes by a hash of `(spec)`; `synthesize` is `async` on first call (module init), synchronous thereafter.

### Native CLI (`ridge-field-cli`)

```
ridge-field-cli --spec spec.json --seeds seeds.txt --out prints/ --format svg|ndjson --threads N
```
Reads one spec + many seeds, fans across cores with `rayon`, streams output. This is the 1M-scale path.

---

## 6. Handprint integration

`handprint-web` swaps `src/lib/fingerprint` internals for `ridge-field-ts`:
- Keep `deriveField(profile)` as a **thin adapter** in the app that builds a `ridge-field` `Field` + `square()` boundary from the profile (the existing profile→singularity mapping, retuned for a square).
- `RidgePrint.svelte` calls `synthesize` from `ridge-field-ts` and renders the returned SVG paths, unchanged in look-and-feel except the boundary is now a square.
- Delete the app's now-duplicated core (`forces/simulate/ridges/field/svg/boundary`) once parity is verified. The `/dev/palmprint` spike route and `src/lib/fingerprint-spike/` are removed.
- Determinism/sensitivity of the *product glyph* is re-verified live.

This integration is a **later phase**, gated on the library reaching output parity with the current TS implementation (verified by porting the existing 22 tests + a visual diff on Alec's profile).

---

## 7. Testing and benchmarks

- **Rust unit tests** (in `ridge-field-rs`): port the existing 22 — determinism (identical spec+seed → identical `Print`), add/remove-singularity sensitivity, convergence (mean per-step displacement falls below threshold), ridges-stay-inside-boundary — plus new shape-algebra tests (SDF sign correctness for each primitive and combinator; particles never settle outside).
- **Cross-target golden test**: committed golden outputs for a fixed spec set; asserted by both native tests and a WASM smoke test (Node loading the wasm-pack artifact).
- **Benchmarks** (`criterion`): single-print latency across a few representative specs, and batch throughput (prints/sec/core) so the 1M claim is measured. README publishes the numbers.
- **CI**: `cargo test`, `cargo clippy -D warnings`, `wasm-pack build` + Node WASM smoke, `ridge-field-ts` typecheck. Bench runs on demand, not blocking.

---

## 8. Error handling

- Rust core returns `Result<Print, RidgeError>` for invalid specs (empty shape / degenerate boundary with zero interior area, non-finite field params, zero particle target). Valid-by-construction inputs cannot fail.
- The TS wrapper surfaces `RidgeError` as a typed thrown error with a discriminant; the handprint adapter guards against it and falls back to an empty print (never crashes the page).
- No hidden default env values; all `params` have explicit documented defaults in code, overridable per call.

---

## 9. Phasing (informs the implementation plan)

1. **Repo bootstrap** — Cargo workspace, MIT + CITATION.cff, README skeleton, CI, relocate this spec.
2. **Core port** — `hash → forces → simulate → extract → svg` in `ridge-field-rs` with the fixed fingertip/square behavior; port the 22 tests; golden outputs.
3. **Shape algebra** — primitives + combinators → SDF; tests.
4. **Field config** — singularities + background + windowing; tests.
5. **WASM target** — `ridge-field-wasm` + `wasm-pack`; Node smoke test; cross-target golden assertion.
6. **TS package** — `ridge-field-ts` ergonomic API + memoization; typecheck; example.
7. **Native batch CLI** — `ridge-field-cli` with `rayon`; throughput bench; verify 1M-scale feasibility and publish numbers.
8. **Handprint integration** — adapter + `RidgePrint.svelte` swap to a square print; delete duplicated core + spike; live re-verify.
9. **Publish** — npm publish `ridge-field-ts` (by the user; publishing from CI/agent env is not available), crates.io optional, README with benchmarks + attribution.
