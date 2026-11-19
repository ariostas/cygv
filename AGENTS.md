# AGENTS.md

This file provides guidance to agents when working with code in this repository.

## Project

`cygv` computes Gopakumar-Vafa (GV) and Gromov-Witten (GW) invariants of Calabi-Yau manifolds
realized as hypersurfaces or complete intersections in toric varieties, via the HKTY procedure.
It is a Rust reimplementation (with improvements) of the algorithm in
"[Computational Mirror Symmetry](https://arxiv.org/abs/2303.00757)".

It ships as both a Rust crate (`cygv` on crates.io) and a Python package (`cygv` on PyPI) built
with maturin/PyO3. Licensed GPLv3+.

## Commands

```bash
# Rust
cargo build
cargo test                            # unit tests in src/**, integration tests in tests/
cargo test test_threefold             # single test by name
cargo test --test full_hkty           # single integration test file
cargo doc --open
cargo run -- --file examples/threefold.yaml   # the CLI
cargo build --no-default-features     # library only, i.e. without the cli feature
cargo build --release --features gpu  # with the GPU extraction (see docs/gpu.md)
CYGV_GPU_REQUIRE=1 cargo test --release --features gpu --lib gpu   # GPU vs CPU, needs a device
gpu-kernels/build.sh                  # rebuild src/gpu/kernels.spv (cargo-gpu 0.11.0, nightly)

# Benchmarks (see the Benchmarks section below)
cargo bench                           # both targets, quick scenarios only
cargo bench --bench bench             # wall clock (criterion)
cargo bench --bench memory            # allocations and peak memory
cargo bench -- fourfold               # only the scenarios whose id contains "fourfold"
CYGV_BENCH_HEAVY=1 cargo bench        # add the high-degree scenarios
CYGV_BENCH_HUGE=1 cargo bench --bench memory  # add the largest ones (~45 min, ~12 GB peak)
CYGV_BENCH_THREADS=1 cargo bench      # pin the worker thread count

# Python (builds the Rust extension via maturin)
uv sync --extra tests                 # creates .venv and builds the extension
uv run pytest
uv run pytest python/tests/test_hkty.py::test_threefold

# Lint (runs rustfmt, cargo-check, clippy, ruff, mypy, codespell)
prek -a --quiet
```

Every dependency is pure Rust, so a stock Rust toolchain builds everything, on Windows the
default MSVC one. The big integers and rationals come from `malachite` (LGPL-3.0-only, which
GPL-3.0-or-later code may link: the combination is distributed under GPL-3.0). It replaced
`rug`, whose GMP had to be compiled from source with a C toolchain, `m4` and `make` (and on
Windows through MSYS2/MINGW64), and whose build and its caching dominated CI.

Both CI workflows cache `~/.cargo/registry` and the dependencies in `target/` with
`Swatinem/rust-cache`, which keys on the job id, the toolchain and the lockfile. Both workflows
name their job `build-and-test`, so each passes its own `key` (`dev` for the Rust workflow, which
builds the dev profile, `release` for the Python one); sharing an entry would leave whichever job
saved second restoring a `target/` built with the wrong profile.

The Rust workflow also has a `lint` job (its own cache key, `lint`): `cargo fmt --check` and
clippy with `-D warnings`, on all targets and on the Python bindings (`--no-default-features
--features python`), since pre-commit.ci skips the hooks that need a Rust toolchain, then
`scripts/third_party_licenses.py --check` and `cargo doc` with `-D warnings`. Its `msrv` job
checks the crate (all targets, and the bindings) with the toolchain of `rust-version` in
`Cargo.toml` (1.90), and its `package` job runs `cargo package`, which builds what would be
published: `exclude` in `Cargo.toml` leaves out what only CI, Python and development use, and
keeps `tests/data`, `benches/data` and `examples`, which the tests read. The deploy
workflow's `check-crate` job runs `cargo publish --dry-run`, and both deploys wait for it, so
that a crate that cannot be published does not leave the wheels published alone. The stress
test runs weekly (`stress.yml`, and by hand). `THIRD_PARTY_LICENSES.md`, the licenses of the
crates that the wheels and the executable link (from `cargo metadata` of the lockfile; the
malachite crates ship none, so the LGPL text comes from `licenses/LGPL-3.0.txt`), goes into
the wheels through `license-files`; regenerate it with the script after a lockfile change. The
release profile with LTO is built by the Python workflow, through maturin.

`[tool.uv] cache-keys` in `pyproject.toml` lists `src/**/*.rs`; without it uv would not rebuild the
editable extension when only Rust sources change, and `uv run pytest` would test a stale build.
`uv.lock` is gitignored — it pins only the dev environment and does not affect consumers.

`Cargo.lock`, by contrast, is tracked. The usual "libraries do not commit a lockfile" rule assumes
consumers re-resolve from `Cargo.toml`, which holds for the crates.io half of this project but not
for the PyPI half: those users install wheels that CI compiled, so the lockfile decides what they
actually get. It also keeps the benchmarks honest — comparing two revisions is only meaningful if
the dependency set is held fixed — and keeps CI failures attributable to commits rather than to a
dependency that drifted underneath them. The cost is that CI no longer continuously exercises the
newest semver-compatible dependencies; the monthly grouped cargo Dependabot PR is what covers that,
so it should be treated as a real test run rather than rubber-stamped.

Every workflow that compiles Rust enforces the lockfile, so a manifest change committed without its
lockfile update fails instead of silently re-resolving. The Rust workflow passes `--locked` to
cargo directly, as does the deploy workflow's `cargo publish`; the Python and deploy workflows reach cargo through maturin and set
`MATURIN_PEP517_ARGS=--locked` instead. Two wrinkles there: cibuildwheel needs it repeated inside
`CIBW_ENVIRONMENT` to reach the container builds, and maturin's `build_sdist` never reads the
variable, so the sdist job is unaffected by it.

PR titles must follow conventional commits (enforced by `.github/workflows/pr_title.yml`).

## Architecture

The modules split into the pipeline and the front end shared by everything that calls it.
There are two pipelines. `src/reference.rs` and `src/reference/` hold a faithful implementation
of the HKTY procedure in exact rationals (named *reference* because the faster, differently
structured `modular` pipeline sits beside it). `src/problem.rs` holds the public
input (`Problem`, `Options`) and `src/dispatch.rs` the public entry points, which pick a
pipeline by the `Method` enum of `src/lib.rs`, and `src/io.rs`, the CLI and `src/python.rs` sit
on top of those (see "One problem, one dispatch" below). The public surface is the root
(`Problem`, `Options`, the entry points and their results, `Method`, `Verify`, `Lift`,
`Consistency`, `MAX_DEGREE`, `InvariantKind`, `CYKind`, `Stratum`, `Interrupt`,
`log_to_stderr` and the two memory functions), `cone` and `phase` (the cone
computations and the fan), `io` (behind the `cli` feature), `modular`'s low-level entry
points (`compute_gv`, `compute_gw`, `bound_gv`, and their `Geometry`, `VexStratum`,
`Options`, `Tuning`, `ExtractionTuning`, `CandidateSource`, `CurveInvariants`, `Error`, and
`KeyError` and `Bound`, which those expose) and `reference`'s errors, and `pub mod python`
behind its feature; the stage submodules of both pipelines, and `reference::run_hkty`, are
`pub(crate)`, so items only the tests use are `#[cfg(test)]`. The input structs (`Problem`,
`Geometry`, `Options`, `modular::Options`, `Tuning`, `ExtractionTuning`) and the error enums
are `#[non_exhaustive]`, so that fields and variants can be added after the release: outside
the crate they are built by `Problem::new`, `Geometry::new` and `Default` and then set field
by field, which the tests and benches do too. `src/cone.rs` holds the *cone data*
(`ConeData`: the Mori cone's inequalities and equations, and the Hilbert basis of each cone
$K_T$, the curve classes in the Mori cone that only meet the divisors in $T$ negatively, for
every $T$ of one or two divisors and, in a vex phase, the three divisors of every stratum) and
its validation (`check_cone_data`), and the native cone computations,
shared by both pipelines. Callers may still supply the Hilbert bases, computed with an
external program such as Normaliz (`Problem::hilbert_bases`, with the cone given by
`MoriCone::Inequalities` or generators), and they are used as given. `src/cone/hull.rs`:
`cone::facets` and `cone::rays` convert between generators and inequalities by the double
description method, in `i128` with overflow checks (`TooLarge`), with a canonical output
(equations in reduced row echelon form, each hyperplane reduced to vanish at their pivots).
It sorts its input by 1-norm first, which is what makes it fast on Mori cones of thousands of
generators, and tests two rays for adjacency only if they share at least $n - l - 2$ tight
inequalities ($l$ the dimension of the lineality space so far), a cheap necessary condition
that cut a hard case from minutes to seconds. `src/cone/hilbert.rs`: `cone::hilbert_basis` and `cone::cone_data`
compute Hilbert bases by Pottier's algorithm (Normaliz's dual algorithm): cut a pointed cone
with a known basis by one inequality at a time, pairing elements of opposite signs and
dropping the sums an element of the same sign lies below. Its reduction is only sound for a
pointed cone, so it starts from the simplicial cone of the first independent facets (found
modulo a prime, incrementally, with the exact rank as the fallback), not from $\pm e_i$: its
basis from the lattice points of the fundamental parallelepiped, at most
`MAX_PARALLELEPIPED`, enumerated once each from the box of the diagonal of the Hermite normal
form of the rays' lattice (`representatives`) and kept only while no other lies below them
(`Antichain`), so that the group is never held, and a face is handled in a lattice basis of its
span. `cone_data` cuts the Mori cone's basis by the rows $Q_r$ down a tree (each row cut or
left out, at most two left out, three for a stratum), dropping sums above `max_deg`, which
is sound because every cone is then inside the Mori cone. As in #102's `ed93fb4`, only the
rows negative on some element of that basis enter the tree ($K_T = K_{T \cap N}$), and each
distinct cone is given once, labeled by a $T$ with the same negative set $M$ on its basis
that is not a pair when there is one, so that the candidates' skip of vanishing pair forms
keeps exactly the union of the full set (the Mori cone alone, as $K_{\{0\}}$, when nothing is
negative): a face of the Mori cone at $h^{1,1} = 491$ goes from minutes to under a second.
User-supplied Hilbert bases must still have every $T$. Errors are `ConeError`.
Enumerating the lattice points of each $K_T$ directly was tried too; both matched
Normaliz, and the Hilbert bases won because they feed the existing cone path unchanged.
`src/phase.rs` (a port of `cgv_phase.py` of cgv): `phase::Fan`
takes the maximal cones of the fan of the ambient toric fourfold and the charges, with the
rays as the integer Gale dual of the charges (`kernel_basis` of `src/cone/hilbert.rs`), and
checks the paper's assumptions as far as the fan shows them (simplicial, complete, a reflexive polytope of rays
none of which is interior to a facet, regular through a pointed Mori cone, no vex 2-cones;
that every boundary point not interior to a facet is a ray is not checked). `Fan::strata`
gives the strata (the 3-cones whose rays share no facet of the polytope, from
`cone::facets`, with their wall classes, Cox–Little–Schenck 6.4.4), `Fan::mori_cone` the
Mori cone (the facets of the cone of the wall classes) and the default grading vector (the
sum of its facets), `Fan::check_grading` checks a given grading vector on the wall classes,
and `Fan::check_intnums` compares the intersection numbers with the toric intersection ring
(`Ring`, recursive by linear equivalence, over the neighbors of each divisor) as sparse
trilinear forms on $h^{1,1}$ independent divisors. The wall classes go through a left
inverse of the charges computed once (`left_inverse`, free for CYTools' identity block).
Everything but `mori_cone`, a double description in dimension $h^{1,1}$, takes about a
second at $h^{1,1} = 491$, so the dispatch only calls it for a default it needs. Exact
`malachite::Rational` arithmetic; errors are `FanError`.
`tests/phase.rs` compares it with what `cgv_phase.prepare` derived for the 20 fans of
`tests/data/refs_vex.yaml`.

`src/modular.rs` and `src/modular/` hold the faster pipeline, which is still being extended and
tuned. It computes modulo word-sized primes and lifts the results with the CRT, and shares no
code with `reference`. Its primitives are `field` (Montgomery arithmetic,
`Lanes<NL>` residues, and the `Ring` trait the stages are written against, which takes the
primes as a context), `bound` (`BoundRing`, the other `Ring`: upward-rounded nonnegative
bounds for the certifier, an `f32` mantissa with an `i32` exponent, 8
bytes, moved up by `next_up` after each operation, subtraction being addition), `key` (curve classes packed
into keys of 128, 256 or 512 bits that add like the classes, `PackedLayout<W>` over a
`Word`, `u128` or `Wide<N>` of `N` words, with field widths sized per run from coordinate
bounds; `Setup` takes the narrowest word that fits, `Tuning::min_key_bits` forces a wider
one for the tests, `with_word!` dispatches, and the `Lift` trait runs wide keys with four
lanes only, which keeps the build from compiling the pipeline for every lane count and
width; 64-bit keys were measured and gave nothing), `lattice` (after the
C's `setup_lattice`: when the vectors the candidates are sums of span a lattice of rank
below $h^{1,1}$, as on a face of the Mori cone, the run keys the curves by their coordinates
in an LLL-reduced basis of it, which takes a face of rank 24 at $h^{1,1} = 491$ from ~300
bits to ~120; `Lattice::spanned` finds the rank modulo a 61-bit prime first, returning
before any reduction when it is full, reduces the independent vectors once by Cohen's
integral LLL in malachite integers, and then goes through the vectors shortest first,
solving for the coordinates in floating point and checking them exactly, and joining one of
fractional coordinates exactly; `Setup` moves the source, the targets, the grading
vector and the geometry into it (`Reduced`, `Geometry::in_lattice`), `pass` restricts
$\alpha$ to it after the instanton (`restrict_series`) unless the extraction goes along the
rows, and the output goes back; `Tuning::lattice` turns it off), `table` (open-addressing tables and sparse series over those keys, each entry
holding a run-time number of values; the index of a `SlotMap` has 8-byte buckets of a tag
and a slot, at most three quarters full) and `level` (the extraction's level tables, after cgv's of
PR #102: they key the offsets of an exponential by the linear hash $H = \varphi(m) M$, with
$\varphi$ packing a box of the offsets, less the coordinate the degree fixes, into a `u64`
when it fits, a `u128` otherwise, and for wide keys into a word as wide as theirs
(`Key::Level`), so that a scatter's target is one addition, and
`OffsetKeys` turns a hash back into a key only for the emitted terms; the tree's nodes keep
their terms in `CompactTable`s, of any capacity and filled to 13/16, which take two thirds of
the memory of a `LevelTable` and are as fast; both store a `u128` hash as two `u64`,
`LevelWord::Stored`, so that an entry with one prime's residues takes 24 bytes, not 32, and
`extraction`'s `with_level!` picks the word for both kinds of extraction). A *pass* (`pass`, generic over the `Ring`) runs the
stages modulo `NL` primes: `candidates` (from a `CandidateSource`: either
the sums of the Hilbert basis elements of each $K_T$ of the cone data, skipping cones contained
in another and two-divisor cones whose form $Q_s K^{(k)} Q_u$ vanishes, as cgv does, or the
whole semigroup of the generators up to `max_deg`, enumerated in order of degree and filtered
to the classes with at most two negative intersections; the cones are much faster and give
every lattice point of the Mori cone, the enumeration only those the generators generate, so
the dispatch always passes cones, computed when the caller gave none, and `Generators` is
left to library callers and the tests; in
a vex phase both also keep the curves of negative anticanonical degree on a stratum,
`Geometry::carries_period`), `period` (tables of factorials and harmonic numbers, then $c_0$,
$c_1$ and the second derivatives already contracted with the bilinear forms, $S_2$, to which
a curve on a stratum adds $U_0\,(w \cdot d_S)$, the reference's $c_0^{-1}$ `vex[t]` term
contracted with the grading; the strata reach `Geometry` through `with_strata`), `instanton` (sparse
products and reciprocal, $\alpha$, and the instanton series $I$, which it takes a block of
degrees at a time so that only one block is accumulated at once), `extraction` (the
coefficients of $I$ in the basis $z^C \exp(C\cdot\alpha)$, curve by curve in order of degree,
each exponential built by the Euler recurrence in per-degree level tables, the emitted terms
subtracted through shards whose buffers are hashed first and prefetched while they are
folded in; along the rows of the charges, $\exp(C \cdot \alpha) = \prod_r E_r^{Q_r \cdot C}$
with $E_r = \exp \beta_r$, and `extraction/tree.rs` shares the powers of
the rows of the most terms between the curves: a tree of the curves by their exponents on
those rows, by default at most two of them, whose nodes are multiplied by the power of their
row once for all of their curves, relaxed in the degree, while each curve builds the
exponential of the other rows, for an exact ring as a chain (`Chain`): the few terms of
$\beta$ on several of those rows by the Euler recurrence, then a product in place by the
power of each row of the terms on it alone, computed once per layer for the curves that
need it and shared by the threads (1.06–1.12x on 8 threads of an M1 Max, 1.2x on one, 1.4–1.7x
in the low-memory mode, whose leaf windows build the exponentials again; the bound ring keeps
the recurrence, whose order is fixed); the pass takes $\beta$ along the rows whenever the
tree is used, which `extraction::Tuning::tree_depth` and `uses_tree` decide: by default for a
series of one component, while an n-fold's several components go curve by curve, the tree
taking them one at a time; the shards evict the final terms after every layer, most of them
zero, the others handed in order to a callback (`extract_into`; `extract` appends them to its
result), so that the result is never held twice, and two options of the tuning trade time for memory, which the low-memory mode turns
on: `sinks`, which sends the terms of the degrees no power reaches beyond straight to the
root, into tables split by hash that the threads fill through buffers (for a ring that is
not exact, by pieces whose buffers each part takes in order, `sink_in_order`), and `leaf_window`,
which has the leaves take a window of degrees at a time, every curve building its
exponential again for each later window) and `multicover` (the GV
invariants from those, by gcd of the coordinates, solved in place in order of degree;
exponent 3 and a division by the degree for threefolds, exponent 2 for n-folds). `compute_gv` in `src/modular.rs` repeats passes with the
next primes until `crt::Residues` gives a stable lift (the lift from all but the last
`check_primes` primes must agree with those; `Residues::unstable` finds the first values
that do not, in parallel, and `Residues::fraction` tries them as fractions, `Error::NotInteger`),
skipping a pass whose primes cannot invert a
denominator of the strata (`Error::NotInvertible`), with `Options` for the lane count (1 to 4 primes
per pass; by default `choose_lanes` predicts it from a probe run at 3/4 of the degree, as the
C's driver does), a minimum number of primes and a maximum (`max_primes`, 32 by default
whatever the lane count, after which an unstable lift is `Error::NotStable` and bounds that
need more are `Error::CertifyPrimes`), the thread count, the extraction's tuning,
`certify` and `low_memory` (one prime per pass, the sinks and leaf windows
of one degree, for about a third of the memory in two and a half times the time; the
command line and the Python module also call `return_freed_memory`, which sets glibc's
`M_MMAP_THRESHOLD` so that large freed blocks go back to the system, a third less resident
memory; that turns off glibc's moving threshold for good, which made numpy code after it
five times slower, so the Python module then sets it and the trim threshold to the most they
move to, `keep_freed_memory`. Both also call `trim_freed_memory` (`malloc_trim`) after each
computation, or document, which gives back about half of what the exited threads' arenas
keep: 578 MB to 274 MB after h11_10 at degree 20); big integers (`malachite::Integer`) are only built by `crt`, for the final values.
With `certify` (the certifier, after cgv's `cgv_maj` and `certify.py`),
`lifted` runs the majorant pass on the lift and `primes_needed` compares the largest bound
with half the product of the primes, adding passes until it is below (when the new primes
leave the lift unchanged, `Residues::is_stable` over them, its bounds are not taken again);
`largest_bound` folds the bounds into their maximum as the extraction finishes them, keeping
only those up to half the maximum degree, which the multiples need (`Largest`, exactly the
maximum of `bounds`), so the certifier's pass holds about as much as an ordinary one. `bounds` is a `pass` over `BoundRing`
whose extraction `source` makes every curve pass on what the candidates imply,
$\deg(C) \sum_{n \mid C} \lvert\mathrm{GV}_{C/n}\rvert / n^3$ ($n^2$ and no degree for n-folds), instead of
its own bound, and whose exponentials go along the rows of the charges ($c_1$ along the rows
from `period`, $\beta$ from `instanton`, `rows` in `extract`), so a term vanishes with
$Q_r \cdot C$; the result matches `cgv_maj`'s curve set and is at or below its bounds. Vex
phases are refused (`Error::CertifyStrata`), as by cgv. `bound_gv` exposes the bounds.
`compute_gw` derives the GW invariants from the lifted GV invariants
(`multicover::gw_from_gv`, in `malachite::Rational`), since they are not integers: every
multiple is a term of three integers, sorted in parallel by the class it gives (computed in
the comparisons) and summed by runs in parallel, 0.2 s on h11_10 at degree 20 where a map of
the classes took 2. Both truncate by
`max_deg` and optionally by target points: `lightcone` holds the union of their backward
lightcones (the $C$ with $P - C$ in the Mori cone), tested by the Mori cone's hyperplanes with
cone data and by membership in the generated semigroup otherwise (which is then enumerated up
to the targets' degree, matching the reference), and applied at cgv's three points: the
candidates, the curves the extraction subtracts, and each pass's output (GW too, since the
multiples of a curve leave the lightcones). `Geometry` in `src/modular.rs` holds the integer data
the stages read: the CY kind, the charges, one anticanonical row per part of the nef
partition, and $M$ bilinear forms, one for a threefold ($\sum_t w_t \kappa_{tab}$) and one per
reference surface for an n-fold, which give $I$ $M$ components. In a lattice the charges have
two sides: `q`/`q0` on the curves, in its coordinates (`dim`), which the candidates, the
period's intersections and the extraction's rows read, and `divisor_q`/`divisor_q0` in the
$h^{1,1}$ coordinates of the forms, which the period's derivatives, $c_1$ and the instanton
keep. `src/modular/reference_tests.rs`
compares $c_0$, $c_1$, $S_2$ and $I$ with the reference stages modulo the primes, curve by curve
(a mismatch there pins a bug to a stage), and the GV invariants of `compute_gv` with those of
`run_hkty` and the GW invariants of the two methods, which only agree on consistent geometries
(on others the reference's series inversion fails with `SeriesInversionError::Inconsistent`:
a threefold's instanton corrections $I_t$ hold $C_t$ times the invariant at $C$, which it
checks is the same for every $t$, while the modular pipeline only has their grading-weighted
sum).

The computation is a four-stage pipeline, orchestrated by `reference::run_hkty`
(`src/reference.rs`), whose stages are submodules of `reference`:

1. **`semigroup`** — builds the truncated affine semigroup $S_\sigma = \sigma \cap \mathbb{Z}^n$ of
   curve classes in the Mori cone. Four constructors select which points get computed:
   `from_data`, `with_max_degree`, `with_min_elements`, `with_target_points`. The middle two
   (and the base of the last) enumerate the semigroup with the modular pipeline's
   `candidates::lowest_elements`, in packed keys, when 128 bits hold the classes, and with
   sets of vectors otherwise, over four times slower (h11_8 at degree 14, 1.26M classes: 1.3 s
   against 5.6). Elements are stored
   as **columns** of a `DMatrix<i32>`, sorted by degree under the grading vector and then
   lexicographically, so the order does not depend on hashing; downstream code relies on that
   sort order and on element 0 being the identity. Degrees are taken in `i64`.
2. **`fundamental_period`** — computes $\omega$, $\omega^{-1}$, and first/second derivatives of its
   coefficients (`FundamentalPeriod { c0, c1, c2, c0_inv, vex }`). Curves are bucketed by how many
   negative intersections they have with the GLSM charge matrix `q` (`group_by_neg_int`), and each
   bucket has its own coefficient routine (`compute_c_0neg` / `_1neg` / `_2neg`). Curves of
   negative anticanonical degree $m$ stay out of those: in a vex phase of the toric variety
   (`Stratum` in `src/lib.rs`, the `strata` input; threefold hypersurfaces only) one that meets
   exactly the three divisors of a stratum negatively gets the stratum term of `compute_c_vex`
   in `vex[t]`, every other one contributes nothing, and $m < 0$ with fewer than two negative
   intersections is an error. The formula comes from cgv.
3. **`instanton`** — derives the alpha, beta, F, instanton, and exp(alpha) polynomials from the
   fundamental period, returning `InstantonData { inst, expalpha }`. The stratum terms enter
   instanton correction $t$ as $c_0^{-1}$ `vex[t]`.
4. **`series_inversion`** — `invert_series` walks degrees in increasing order, extracting GV/GW
   invariants level by level; it keeps a sliding window of `previous_qn` levels whose size scales
   with $h^{1,1}$. For a threefold it reads each invariant off the first $t$ with $C_t \ne 0$
   and checks that every correction $I_t$ holds $C_t$ times it (`Inconsistent` otherwise),
   which only an inconsistent geometry breaks.

`misc::process_int_nums` preprocesses the intersection-number dict into the canonicalized dict, the
set of relevant index pairs, and the index count. Threefolds and higher-dimensional CYs canonicalize
indices differently (the first index is a reference surface in the n-fold case).

### Key cross-cutting patterns

- **Progress** goes through the `log` facade: `info!` for the stages, the cone data, each pass
  of the modular pipeline and the certifier's rounds, `debug!` for each degree of a pass (or of
  the reference's series inversion). Nothing is printed unless a logger is installed:
  `log_to_stderr` in `src/lib.rs`, a minimal one stamping the seconds since it was installed,
  which the CLI's `-v`/`-vv` installs, and the Python bindings' `Progress`, which keeps the
  lines for the wait of `_compute` to write to Python's `sys.stderr` (the one Jupyter shows)
  when the keyword `verbose` (read by `src/python.rs`, not part of `Options`) is set. It keeps
  each computation's verbosity, clock and lines apart, by the identifier of its interrupt
  handle (`interrupt::current_id`, which the pools' threads have), and only ever raises the
  process's level, so that concurrent computations and other loggers are left alone.

- **Interrupts** (`src/interrupt.rs`): `Options::interrupt` holds an `Interrupt`, an
  `Arc<AtomicBool>` that another thread sets. The dispatch makes it the current thread's
  (`interrupt::with`), the pipelines build their pools with `interrupt::pool`, whose threads
  take it, and `interrupt::check` polls it at the checkpoints: each vector of the double
  description (`HullError`), each cut of the Hilbert bases, each degree of the modular
  candidates, each chunk of the period, each layer of the extraction and of the tree, each
  block of the instanton, each round of the reference's semigroup, the end of each half of
  its period (whose producers skip their curves once it is set), each term of its series
  (`PolynomialError`) and each degree of its series inversion, returning
  `Error::Interrupted` (the sub-errors' variants map to it). Checking a thread-local saves
  threading the handle through every stage. The lift and the final sort have none. In
  Python, a second ctrl+c stops the wait for the computation to stop.

- **One problem, one dispatch.** The public input is `src/problem.rs`: a `Problem` of a
  `Geometry` (`q` with one row per divisor,
  `intnums`, `nefpart` as divisor indices, `ambient`: `Plain`, `Fan(cones)` or
  `Strata(list)`, and an optional `dimension` checked against `implied_dimension`, which a
  complete intersection without its `nefpart` gets wrong), a `MoriCone` (`Generators`, `Inequalities { hyperplanes, equations }` or
  `FromFan`) with the optional `hilbert_bases` of its cones $K_T$, a `Selection` (`MaxDeg`,
  `TargetPoints { points, max_deg }`, `MinPoints`, `CurveClasses`) and an optional
  `grading_vector`, plus `Options` (`method`, `n_threads`, `certify`, `verify`, `low_memory`,
  and `tuning: modular::Tuning`), none of which change the results. Every field has the name of the
  Python keyword and YAML key that set it, and every choice is an enum, so conflicting input
  cannot be built. `compute_gv`, `compute_gw` and the runtime-kind `compute` (returning
  `Computed::Gv` or `Computed::Gw`, for Python and the CLI) in `src/dispatch.rs` (a private
  module, re-exported at the root) take `&Problem` and `&Options` and return `Invariants<T>`:
  the `dimension`, the `grading_vector` used, the nonzero `entries` (`Invariant { curve,
  surface: Option<usize>, degree, value }`, sorted by degree, curve, surface) and a `Report`
  (`#[non_exhaustive]`: the method that ran, `lift` (`Lift::Exact` for the reference,
  `Stable` or `Certified` for the modular pipeline: about the arithmetic only), `consistency`
  (`Consistency::Unchecked`, `Quick` or `Full`: which check of the input ran, `Full` for the
  reference on a threefold with $h^{1,1} \ge 2$), `grading_vector_derived`, `elapsed`). `Problem::validate` (also run by `compute`, through `Problem::check`) checks
  everything that is cheap before computing — `check_nefpart`, the dimension (with a hint
  when `q` looks transposed, and against `dimension` when given), a `max_deg` above
  `MAX_DEGREE` ($2^{20}$; target points are checked once their degrees are known), `check_intnums`, `check_strata`, the fan (`Fan::new`, its
  intersection ring, its strata), the shapes of the cone and the selection, a given grading
  vector against the fan's wall classes and the generators, the target degrees, the Hilbert bases when the
  cone is given by inequalities, `method: modular` with a selection it does not support, and
  certify in a vex phase — and returns `Error::Input { field, reason }` naming the field
  (`Error::Unsupported`, `Error::MoriCone`, `Error::Modular`, `Error::Reference` otherwise).
  `compute` then resolves the cone's inequalities (given, `cone::facets` of the generators, or
  `Fan::mori_cone`), checks that a hypersurface's cone given by generators, with a fan or
  without, contains the rays of $\{C : Q_r \cdot C \ge 0\}$ within
  its span (`outside_class`: that cone is dual to the effective cone, so it lies in the Mori
  cone of every phase and in the cap CYTools passes, and within the span of a face, in the
  face; a cone given with a fan need not contain its walls, since CYTools' cone leaves out
  those that are not curves of the CY, and a missing curve is left to `verify`; skipped when
  the double description overflows, for complete intersections, whose
  charges may leave out divisors, and for inequalities, which can imply equations of a span
  that only the generators' facets give), that a plain hypersurface's cone (its generators, or the
  rays of at most `MAX_RAYS_FROM` inequalities, and below the Hilbert bases each pipeline
  uses) has no curve of negative anticanonical degree (`check_negative_degree`: that is a vex
  phase given without its strata, whose contributions would be dropped; field `fan`), and that the
  target points lie in the cone and below `MAX_DEGREE`, takes the default grading vector (the primitive sum of those
  inequalities), runs `CurveClasses` as the `TargetPoints` of the nonzero classes (whose
  lightcones their invariants depend on; a set not closed downward gave wrong invariants
  silently) and keeps only theirs, and picks the pipeline: `Auto` runs `modular` for
  everything but `MinPoints` and the reference for that; curve classes too wide for the modular keys are `Error::Unsupported`
  naming `method: reference`, never a silent fallback. `modular` takes its candidates from
  `Problem::hilbert_bases` (checked by `check_cone_data`, and spot-checked by `spot_check`:
  at most `SPOT_CHECKS` of the cones, spread over the list, recomputed by
  `cone::hilbert_bases_of`, must contain every computed element up to the top degree) or from
  `cone::cone_data` of the inequalities, truncated at the maximum degree lowered to the targets'; the reference runs on
  `cone::hilbert_basis` of the inequalities, and checks the Hilbert bases but does not use them. Errors of the cone computations that come
  from the input (`NotPointed`, `NonpositiveDegree`) name the Mori cone's field or the grading
  vector's (`cone_input`). With `TargetPoints` and `max_deg` the reference's results are
  truncated by degree, since its semigroup only takes the targets. `run_hkty<T>` is generic over
  the coefficient type, which is only ever `reference::Rational` (`src/reference/rational.rs`)
  today, takes the `InvariantKind` and `CYKind` enums at runtime, and returns the error of
  the stage that fails (`reference::Error`): the checks come first so that those are about
  the geometry (invariants that are not integers), not about the shape of the input. Adding an option means a field of `Options` (or
  `Problem`), its key in `src/io.rs` and its keyword in `src/python.rs` and `hkty.py`
  (`compute_gv` and `compute_gw` there list every keyword explicitly). The
  computation is always exact: floating-point arithmetic (the old `prec` option) was removed.
- **Consistency of the input** (`Verify`, `Options::verify`). For a threefold the modular
  pipeline only sees $K = \sum_t w_t \kappa_{tab}$, so inconsistent input gives $n_C / \deg C$
  with a denominator dividing the degree, which at low degree is often an integer: wrong
  invariants, silently. The reference checks $I_t[C] = C_t N_C$ for every $t$
  (`series_inversion`); the modular pipeline checks the same condition in one more direction:
  the dispatch adds to a threefold with $h^{1,1} \ge 2$ a second geometry contracted with
  the weights of `check_weights` (16-bit SplitMix64 numbers from a fixed seed, so runs repeat)
  by `modular::Geometry::with_check` (its strata contracted with them too; `in_lattice` moves
  both), and `run_in`, after the lift, runs `verify`: the stages up to the extraction modulo
  a prime the lift did not take, on the candidates up to `Verify::degree` (`Quick`: half the
  maximum degree rounded up, at least the maximum up to 4; `Full`: all), comparing $n'_C$ with
  $(w' \cdot C) A_C$ from the lift at every curve in the lightcones with a coefficient or a
  lifted invariant, and returns `Error::Inconsistent { degree, curve }` at the first that
  differs. The candidates' skip of pair cones with vanishing $Q_s K Q_u$ must also see the
  second form vanish, or the check would miss their curves. Measured on `h11_8` (cones, degree
  20) and `h11_10` (cones at 16, generators at 18), release build, 8 threads: `Quick` within the
  noise, `Full` 55–75% more time (its one-prime pass costs about what a two-prime pass of the
  run does) and up to 8% more peak memory; the spot check of given Hilbert bases took 30 ms.
  It cannot see uniform scalings of
  $\kappa$, $h^{1,1} = 1$ or n-folds (no such condition); `tests/consistency.rs` holds the
  review's cases of inconsistent input, the blind spots among them.
- **`PolynomialCoeff<T>`** (`src/reference/polynomial/coefficient.rs`) is the compound trait the
  pipeline is written against, so that the exact number type can be swapped. It is built almost
  entirely from `*Assign` traits (`Assign` itself is ours): coefficient arithmetic is done in
  place to avoid allocating bignums. When adding a numeric operation, add it as an in-place trait
  (see `RecipMut`, `IsInteger`) rather than a by-value one. `Default` must give zero.
  `reference::Rational` implements it as a newtype over `malachite::Rational`, since the orphan
  rule forbids implementing `AddAssign<i32>` and the like on the foreign type directly. The typed
  entry points return `malachite::Integer` and `malachite::Rational`, and the crate re-exports
  `malachite` so callers can name them.
- **`Polynomial<T>`** (`src/reference/polynomial.rs`) is sparse over the fixed monomial set of the
  semigroup: `coeffs: HashMap<monomial index, T>` plus a sorted `nonzero: Vec<usize>` index list.
  Both must be kept consistent — code that inserts into `coeffs` directly (e.g. when assembling
  from worker threads) must rebuild and re-sort `nonzero` afterwards, and `clean_up` drops the
  terms that cancelled to zero. `PolynomialProperties` carries the semigroup reference, the
  monomial→index map, and a `zero` coefficient that new ones are cloned from.
- **Threading** uses rayon throughout stages 2–4. `run_hkty` builds a private `ThreadPool` with
  `n_threads` workers and `install`s the pipeline in it, so the stage functions take no thread
  count and simply run in whatever pool they are called from (the global one, when called
  directly as the unit tests do). Deliberately not the global pool: that would ignore `n_threads`
  and share workers with any rayon use of a library consumer. Results are mostly `collect`ed and
  then assembled on the calling thread — collecting a `Vec` from an indexed iterator keeps its
  order, so `alpha[t]` and friends stay put. Errors are propagated by collecting into a `Result`,
  which stops the remaining items early. The exception is `compute_omega`, which produces far
  more, smaller results than the other stages: collecting all of its coefficients before filing
  them into their polynomials raised its peak memory by half, so `file_while` streams them over
  a bounded `mpsc` channel to a filing thread instead. That thread is a plain `std` thread outside
  the pool on purpose; a pool worker blocked on the channel could starve the producers, and
  deadlocks outright with `n_threads = 1`. The bound makes the producers wait whenever the filing
  thread falls behind (a busy machine is enough), which keeps the peak at its floor instead of
  swinging by tens of MiB from run to run. Where a worker needs bignum scratch space it gets it from
  `for_each_init`, which builds it once per rayon job instead of once per item (see `CScratch` in
  `src/reference/fundamental_period.rs`, which also tabulates the harmonic numbers as far as its
  curves need them).
- **Threading in `modular`** follows the same pattern: `modular::run` builds a private pool with
  `Options::threads` workers (the dispatch passes `n_threads`, which must be positive) and installs
  candidates, passes and lift in it. The candidates enumerate the cones in parallel, the period
  splits the candidates into chunks, and the products of `instanton` and the extraction use
  shards: a `table::ShardedMap` (or the extraction's own shards, which also carry a degree heap)
  splits a table by the high bits of the key hash, each shard behind a `Mutex`, and workers add
  to it in batches (a chunk's own map, or per-shard buffers of `FLUSH` terms, fewer past 16
  threads so that the buffers of a worker hold at most `FLUSH_TOTAL` in all, rather than a
  number quadratic in the threads), so each lock is taken rarely. The adds of buffered terms
  into the tree's tables prefetch `ADD_AHEAD` terms ahead (`ahead`), since each one misses
  the caches otherwise. The extraction's tree builds the curves' exponentials in parallel by curve,
  sums up the tree by parent, subtracts by table and multiplies by target table (its products
  into one table are one task, but for the tables of the root, which are in one part per
  thread for an exact ring on several threads, `Tab`, and take the products in pieces of
  their sources through buffers), and reads each layer's curves from the shards in
  parallel. Lists of tasks sorted largest first go through rayon with `with_max_len(1)`: left
  to itself it runs such a list in about twice as many runs as threads, each in order, and the
  first run takes the largest tasks one after the other. The instanton's products by
  $c_0^{-1}$, which has a handful of terms, split their work by the terms of the longer
  factor. The pipeline sorts its results into the output's order in its pool, and the CLI
  formats them in parallel chunks. Prefetches go through `table::prefetch`, on x86-64 and
  AArch64. The curve-by-curve
  extraction applies the curves of a layer (degrees $[d, d + \delta)$, $\delta$
  the lowest degree of $\alpha$) in parallel, each worker indexed by
  `rayon::current_thread_index` with its own level tables; layers of few large curves (the first
  ones) instead go level-synchronously, with the scatter of each curve into each of its levels as
  a task (`extraction::Tuning`). Results do not depend on the thread count, since the arithmetic
  is exact and every table is sorted when taken. The certifier's bounds round, so their sums
  depend on their order, and for a `Ring` that is not `EXACT` the stages fix it: the
  instanton products use chunks that do not depend on the threads and merge them in order
  (`ShardedMap::add_in_order`), the exponentials sort their sources by hash, the tree sorts
  each layer by key before numbering its nodes, adds the curves' terms in their order (kept
  a group of about a million terms at a time, `KEEP_TERMS`), fills its sinks by pieces
  whose buffers each part takes in their order (`sink_in_order`), and folds the subtractions in the
  order of pieces of their tables, a batch at a time (`EMIT_PIECE`, `EMIT_BATCH`; each depth
  groups the bounds' sums differently, so the bounds depend on it), and the curve-by-curve
  extraction sorts each layer and applies it in groups of curves (`GROUP_TERMS`,
  `GROUP_CURVES`), whose terms record their curve and are kept until the group is done, when
  each shard takes its terms in the order of the curves (`Shard::fold_ordered`;
  `modular::tests::test_bounds_threads`). That costs a certified run 3–13% of its time and
  4–14% of its memory (measured again with the low-memory mode, and kept); `tests/stress.rs` (ignored, run with
  `cargo test --release --test stress -- --ignored` before releases and after changes to the
  parallel code) checks that over repeated runs, and `reference_tests::test_threads` forces
  trees of several depths and both modes of the curve-by-curve extraction on a few threads in
  every test run. The tuning constants were measured on a
  4-core machine with hyperthreading, and checked on a 16-thread Zen 5 and an 8+2-core M1 Max.

### GPU extraction (feature `gpu`)

`ExtractionTuning::gpu` (CLI `--gpu` or `CYGV_GPU=1`) runs the tree extraction on a GPU through
Vulkan; `docs/gpu.md` is the user's guide (requirements, environment variables, testing,
benchmarks). The host side is `src/modular/extraction/tree/gpu.rs`, hooked at the top of
`tree_with`: a port of cgv's `tree_extract` (`gtree.cuh`). Per degree e: the nodes' terms of
degree e are added up the tree (`k_snap`, `k_prop`); the root's terms are then $-n_C$ (`k_root`,
written to host memory, decoded and sorted for the output on a thread of its own); the host finds
the curves' exponents, tree nodes (K = min(NT, 2) rows unless `tree_depth` says otherwise, as
cgv's GPU tree) and the powers they need, which the GPU computes by the Euler recurrence
(`k_pw_*`) into a pool that starts with the rows' series; `k_nodes` adds $n_C$ to the nodes; the
leaves are chains of full-row powers built in two scratch tables by batches of curves, one
submit per batch (`k_ch_*`; rows of the fewest terms first, a row skipped per curve when its
power has no terms low enough), emitted to the curves' deepest nodes; then the nodes' terms of
degree e times their powers go into the parents (`k_tr_src`, `k_tr_scatter`, in chunks of the
overflow buffer). The top degree is a sink. Tables are open addressing per degree, keyed by
(node, level hash of 64 or 128 bits) with raw accumulators per prime (`TEntN<A>`: 48 bytes for up
to three primes, 56 for four), in descriptor arrays of storage buffers (each below 4 GiB, which
rust-gpu needs without physical pointers); an index that differs between lanes goes through a
`subgroup_broadcast_first` waterfall (rust-gpu does not decorate it NonUniform). A full table
sends inserts to an overflow buffer that the host drains by growing the table (rehash) and
inserting again; the scratch tables are emptied by an epoch in the slot state. Kernels loop with
the grid's stride and read their counts from device memory, so a submit holds whole phases.

Safety (the GPU may drive the display): the claim loop of `t_find` keeps its publishing stores
inside the loop; lookups give up after `MAX_PROBES` slots or `MAX_SPINS` looks and refuse new
keys at the load limit; every other loop is bounded; any `G_FATAL`, a submit over
`CYGV_GPU_TIMEOUT`, an allocation failure or a missing feature makes the extraction run on the
CPU (the output is only handed over at the end). Test kernel changes on small cases first.

`src/gpu/mod.rs` is the ash context (device choice, a compute-only queue when there is one,
buffers with a small reuse pool, recording with a barrier between commands, timestamps per
phase) and `src/gpu/abi.rs` the layout shared with the kernels. The kernels are the rust-gpu
crate `gpu-kernels/` (its own workspace, nightly-2026-08-15 through cargo-gpu 0.11.0), built by
`gpu-kernels/build.sh` into `src/gpu/kernels.spv`, which is checked in and embedded, so the crate
builds on stable and does not depend on spirv-std; `src/gpu/kernels.sha256` records the hashes of
its sources, checked by `gpu::tests::test_kernels_up_to_date`. `Ring::gpu_primes`/`gpu_lanes`/
`gpu_elem` and `LevelWord::to_u128`/`from_u128` (behind the feature) are what it needs of the
generic types. `tree::gpu::tests::test_gpu_matches_cpu` compares GPU and CPU (one to four primes,
64/128-bit hashes, tree depth 1 to 3; `CYGV_GPU_REQUIRE=1` makes a missing device an error); it
also passes on lavapipe (`CYGV_GPU_DEVICE=llvmpipe`). The Python bindings do not expose it.

### Command line interface

`src/bin/cygv/main.rs` is a thin clap front end: it reads YAML from a file or stdin, parses it with
`io::Input::parse_all` (which takes `--max-deg` as the `max_deg` of a document that selects no
curve classes, and leaves the checks to `Input::validate`), applies the overrides (`--threads`,
`--method`, `--max-deg` through `Input::set_max_deg`, `--invariants`,
`--certify`/`--no-certify`, `--verify`, `--low-memory`, and `-v`/`-vv`, which installs `log_to_stderr`) and
validates every document before computing any (a closed output pipe, as from `head`, ends it
quietly), and writes one YAML document of results per input document to a file or
stdout, flushing after each one. All of the parsing and formatting lives in `src/io.rs`, whose
`Input` holds a `Problem`, the `InvariantKind` and the `Options`, with the field names of the
Python API (each inner list is a *column*), in a flat document. `Input::from_yaml` rejects
unknown fields (with what replaced the removed `cones`, `is_threefold` and `prec`), parses the one-of
groups (`fan`/`strata`; `generators`/`mori_hyperplanes`(+`mori_equations`)/nothing with a fan;
`max_deg`/`target_points`(+`max_deg`)/`min_points`/`curve_classes`) into their enums
(`IoError::Conflicting`, `IoError::MissingOneOf`), and calls `Problem::validate`, mapping
`Error::Input { field, .. }` to `IoError::InvalidField`; it does not check anything itself. The
output carries `dimension`, the `grading_vector` and a `report` line (method, lift,
consistency, grading_vector_derived; no timing, so outputs stay comparable), and `surface` for n-folds.
Example inputs live in `examples/*.yaml` and are exercised by `tests/cli.rs`.
`tests/data/h11_9_*.yaml` holds the inequalities and Hilbert bases computed with Normaliz for
`benches/data/h11_9.yaml` (the whole Mori cone, and a facet with its generators), which
`tests/cones.rs` and the modular pipeline's comparison tests append to that file in place of
its generators. `tests/data/refs.yaml` and `refs_vex.yaml` are the frozen fixtures: CLI inputs whose GV invariants neither pipeline computed (cygv 0.2.3 for
threefolds up to $h^{1,1} = 10$, cgv for vex phases and FRSTs, with the
FRST side of each pair mapped from its vex phase), with the expected results in the output
format in the matching `*_gv.yaml`, compared by `tests/fixtures.rs` (the reference method too,
on the cheap ones). `refs_030.yaml` adds what those do not cover, from the released cygv 0.3.0:
the fourfold of `examples/fourfold.yaml` (GV and GW), GW invariants of a threefold and target
points; its expected file has GW values as strings and `surface` for the n-fold, and gives no
grading vector. The files say where each geometry comes from, and adding a fixture is a
document in each. `tests/data/` is published with the crate, since the unit tests read it.

The whole CLI sits behind the default `cli` feature: `clap` and `yaml-rust2` are optional
dependencies, `[[bin]]` declares `required-features = ["cli"]`, and both `io` (in `src/lib.rs`) and
`tests/cli.rs` are `#[cfg]`-gated on it. The wheel does not need any of it, so `[tool.maturin]` sets
`no-default-features = true` — which means the Python build never exercises `src/io.rs`, and
`cargo build --no-default-features` (run in CI) is what keeps the gate honest.

### Python layer

`src/python.rs` exposes a single `_compute(kind, args)` PyO3 function (module built with `gil_used =
false`) taking the keywords as one dict of plain lists and ints, which it parses into a `Problem`
and `Options` (the one-of groups as in the YAML layer) and passes to `compute`. A new field is
one key there and one keyword in `hkty.py`. The computation runs in process, on a thread of
its own (`STACK`, as large as a main thread's) with the GIL released, while the calling thread
waits for it in polls of `POLL` (100 ms): each poll forwards the progress and runs
`check_signals`, and on ctrl+c (or a Jupyter interrupt) it sets the computation's `Interrupt`,
waits for it to stop and raises the `KeyboardInterrupt`. It replaced a `multiprocessing`
subprocess, whose pickling of the results took over half as long again as a large computation
(h11_10 at degree 20: 32 s against 20 s; now 18.2 s against 17.9 s), held the results twice,
and failed opaquely in scripts without a main guard under `spawn` and `forkserver` (the
default on Linux from Python 3.14). The results come back in columns (`Columns`), built on the
computation's thread: the curves as one `int32` numpy array, the surfaces and degrees as
`int64` arrays, all of them owning the Rust vectors without a copy (the `numpy` crate), and the
values (and denominators of GW invariants) as an `int64` array when they all fit, as a list of
Python ints otherwise (malachite's `enable_pyo3`).

`python/cygv/hkty.py` wraps it: `Problem` is a dataclass of the geometry and the Mori cone (`q`,
`intnums` as a dict or `[i, j, k, value]` entries, and by keyword only, since the generators
given by position went to `nefpart`: `nefpart`, `dimension`, `fan`, `strata`, `generators`,
`mori_hyperplanes`, `mori_equations`, `hilbert_bases`, `grading_vector`) whose `gv` and `gw`
methods take the selection and the options as keywords; `compute_gv(q, intnums, ...)` and
`compute_gw` list both sets of keywords (so that `help()` shows them) and split them, and turn
the arguments of cygv 0.3 (more positional arguments, `prec`, `cones`, `is_threefold`, no
selection with generators) into errors that say what to write instead. The result, `Invariants`, is a `Sequence` of `(key, value)`
pairs (the key a curve tuple, or `(curve, surface)` for an n-fold), built lazily from the
read-only arrays `curves`, `surfaces`, `degrees` and `values`, with `kind`, `dimension`,
`grading_vector` and a `Report` dataclass attached. It must not have a `keys` method, which
would make `dict(invariants)` take it for a mapping. Indexing by anything but an int or a
slice, and `in`, look up keys (any sequence of ints), as a dict's do. Invalid or unsupported input is a
`ValueError`, a failed computation (`NotStable`, `CertifyPrimes`, `Inconsistent`, invariants that
are not integers or corrections that disagree in the reference, cones too large) a `cygv.ComputationError` (a `RuntimeError` created
in `src/python.rs`), and a panic a `RuntimeError`. `hkty.py` checks that the vectors and counts
are integers (integral floats too) that fit their Rust types, rather than truncating them.

Note the transpose convention: the Rust API takes column-major matrices, while the Python API
takes row-oriented lists (`to_matrix` in `src/python.rs` treats each inner list as a column).

## Benchmarks

Both bench targets are driven by the same scenario list in `benches/common/mod.rs`: a model
crossed with one or both `Variant`s (GV or GW), at a couple of maximum degrees. A scenario id looks
like `fourfold/deg15/gw-rational` (the suffix predates the removal of the floating-point variants
and is kept so that saved criterion baselines still match), and any argument after `--` that is
not a flag filters on it. Adding a model or a degree means adding a row to `scenarios()`; nothing else has to
change. Each row also names a `Pipeline`: the reference (`Method::Reference`, explicitly, since
the default is `Auto`), or the modular one without or with the supplied cone data (the
inequalities as the cone, and the Hilbert bases as `Problem::hilbert_bases`), or in its
low-memory mode without it. The modular
ids end in `/modular`, `/modular-cones` or `/modular-lowmem` (the reference ones have no suffix, so that older
baselines still match), so `cargo bench -- modular` runs only those. The modular scenarios go
to much higher degrees, mostly with the cone data. Those without it compute the cone data from
the generators (the facets, then the Hilbert bases); before the native cone computations they enumerated the
semigroup of the generators, which took most of their time, so their numbers are not
comparable across that change.

There are two kinds of model. `threefold` ($h^{1,1} = 2$ hypersurface) and `fourfold` ($h^{1,1} = 6$
CICY) are small, hardcoded, and run both variants. `h11_8`, `h11_9`, `h11_10` and `h11_11`
(named after their $h^{1,1}$) are realistic threefold hypersurfaces loaded from
`benches/data/*.yaml`, which are ordinary CLI inputs (so the benches need the `cli` feature, and
each file also runs with `cygv --file`). Their generators are thousands of Mori cone lattice points,
the way CYTools passes them, so they also exercise semigroup construction at scale; that is what
catches something like an accidentally cubic `find_generators`. `h11_9_plike` is `h11_9` under a
sparse grading vector with large entries, which spreads the curve classes over hundreds of degree
levels and stresses the series inversion rather than the bignum arithmetic. The realistic models
only run `gv-rational`. Their data comes from an external project's test set and was cross-checked
against an independent HKTY implementation; the files record where each geometry comes from, and
some drop generators above the highest degree any scenario reaches. `benches/data/cones/` holds
their cone data, computed with Normaliz and truncated at the highest degree of the modular
scenarios; like `tests/data/`, it is published with the crate. `h11_9_plike` has none,
since the truncation is by the other grading.

- `benches/bench.rs` measures wall clock with criterion. Each scenario carries a `sample_size` and
  an `expected_secs` that only sizes criterion's measurement window;
  criterion will suggest raising the target time, which is expected — the window is deliberately
  set just under one run per sample so slow cases are not sampled twice over.
- `benches/memory.rs` measures allocations. `cargo bench --bench memory` prints peak live bytes,
  total bytes allocated, allocation count, peak RSS and wall clock per scenario.

All of the memory goes through Rust's global allocator, the big numbers included, so
`benches/memory.rs` counts it with a `GlobalAlloc` wrapper. Its counters are shared atomics, so
its wall clock is inflated on allocation-heavy runs (twice criterion's on `threefold` at degree 50);
take timings from criterion. Each scenario runs in a child process
(`--run <id>`, spawned by the parent), so peaks do not leak between scenarios and `VmHWM` reflects
one scenario only.

Scenarios come in three `Tier`s. The high-degree ones are gated behind `CYGV_BENCH_HEAVY` because
criterion has to run each of them ten or more times; the memory target runs everything once, so
enabling them there is cheap. The `Huge` ones, behind `CYGV_BENCH_HUGE`, take minutes and several
GB each even for a single run, so only the memory target runs them; they are what to check when a
change is meant to reduce peak memory.
`CYGV_BENCH_THREADS` pins the worker count (default: one thread per core), which cuts the noise
when comparing two revisions.

## Docs

`src/lib.rs` includes `README.md` as the crate-level doc, and doc comments use `$...$` LaTeX
rendered by KaTeX via `docs-header.html` (wired up through `[package.metadata.docs.rs]`).
