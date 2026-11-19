//! The extraction along a tree of the rows of the charges, which shares the exponentials of
//! the rows of the most terms between the curves.
//!
//! Along the rows $M_r$, $C \cdot \alpha = \sum_r m_r(C)\, \beta_r$ with $m_r(C) = M_r \cdot C$,
//! so with $E_r = \exp \beta_r$ the exponential of a curve factors as
//! $\exp(C \cdot \alpha) = \prod_r E_r^{m_r(C)}$. Each $\beta_r$ has the terms of the
//! classes with no negative intersection and those whose one negative intersection is with
//! row $r$, so a few rows hold most of the terms. Take the $k$ rows of the most terms,
//! $r_1, \dots, r_k$, and let $L'_C$ be $C \cdot \alpha$ along the others. The series to
//! subtract, $\sum_C n_C\, z^C \exp(C \cdot \alpha)$, is then evaluated as a tree over the
//! prefixes $(m_{r_1}(C), \dots, m_{r_j}(C))$ of the curves: a node of depth $j$ holds
//! $N = \sum_C n_C\, z^C \prod_{i > j} E_{r_i}^{m_{r_i}(C)} \exp(L'_C)$ over its curves, which
//! is $\sum_m E_{r_{j+1}}^m N_m$ over its children $N_m$, and the root holds the series. Each
//! curve builds $\exp(L'_C)$ as [`extract`] builds its exponential, but adds $n_C\, z^C$ times
//! it to its leaf, and every node with $m \ne 0$ is multiplied by the power $E^m$ of its row
//! once, for all of its curves, instead of once per curve. For an exact ring, the curves build
//! $\exp(L'_C)$ as a [`Chain`] instead: most terms of $\beta$ along the other rows are on one
//! of them alone, so the exponential is that of the few others times a power of each row,
//! which the threads share.
//!
//! The products are relaxed. Every term of a power but the first has positive degree, so the
//! terms of a node of degree $e$ are final once the curves of degree at most $e$ are applied,
//! and those of degree below $e$ scattered against the powers. The curves are applied a layer
//! of degrees $[d, d + \delta)$ at a time, as by [`extract`]. Before a layer, the terms of its
//! degrees are summed up the tree (the first term, 1, of each power) and subtracted from the
//! series at the root; the curves of the layer are then read, and their terms added to their
//! leaves, and $n_C\, z^C$ to every node above them but the root (the series keeps it); and
//! then the terms of the degrees of the layer, now final, are scattered against the other terms
//! of the power of each node into its parent. The nodes keep their terms in compact tables of
//! absolute classes ([`CompactTable`]), keyed by linear hashes over a box that holds every class
//! the extraction touches.
//!
//! Most of the memory is the terms that wait for their degree, and two options of
//! [`Tuning`] trade time for it. With [`Tuning::sinks`], the terms of the
//! degrees above `max_deg - delta`, which no power reaches beyond and which therefore only sum
//! up to the root, go to the root directly wherever they arise, into a table per degree split
//! in parts by hash that the threads fill through buffers, instead of into every node on the
//! way. With [`Tuning::leaf_window`], the leaves take the terms of a window of that many degrees
//! at a time: the curves add those of the window they are applied in, and at the start of every
//! later window, each curve applied before builds its exponential again for the terms of the
//! window's degrees.
//!
//! Each kind of work runs in parallel: the reading of the curves of a layer from the shards,
//! and the curves themselves, as by [`extract`]; the sums by parent; the subtractions by
//! table; and the products by target table, each writing one table of one node. The tables of
//! the root, the largest, are split by hash into one part per thread, and the products into
//! them go in pieces of their sources, which the threads add to the parts through buffers, as
//! they fill the sinks. Lists of tasks sorted largest first go one task at a time
//! (`with_max_len(1)`): rayon would otherwise run them in a few runs in order, the first of
//! which would take the largest one after the other. Unless the ring is exact, every sum is
//! taken in an order that does not depend on the threads: the curves of a layer are sorted,
//! their terms kept until those of a group of them are all built and then added in that order
//! (a group keeps about a million terms), the subtractions buffered a batch of pieces of the
//! tables at a time and taken in their order, the terms for the sinks buffered by part, a
//! batch of pieces of the work at a time, each part taking them in the order of the pieces,
//! and no table but the sinks is in parts.
//!
//! A series with several values per term (an n-fold) is extracted one component at a time,
//! since the components do not mix.

use super::*;
use core::ops::Range;
#[cfg(feature = "gpu")]
mod gpu;
use std::collections::HashMap;
use std::sync::MutexGuard;

/// When [`Tuning::tree_depth`] leaves the depth open, the rows of the tree are those with at
/// least this fraction of the terms of the row of the most terms, at most [`AUTO_MAX_DEPTH`] of
/// them.
const AUTO_SHARE: f64 = 0.1;

/// The most rows of the tree when [`Tuning::tree_depth`] leaves the depth open. The nodes cost
/// more with each row, while the rows below the first two hold few terms: on the benchmark
/// models a third row saves pairs but no time, except on one thread at $h^{1,1} = 10$.
const AUTO_MAX_DEPTH: usize = 2;

/// The terms of positive degree of a power $E_r^m$, in order of degree, as hashes and values,
/// with the range of each degree.
struct Power<W, E> {
    hashes: Vec<W>,
    vals: Vec<E>,
    groups: Vec<(u32, usize, usize)>,
}

/// A power, by the depth of the node whose row it is of, less one, and its exponent; or for
/// the powers of a [`Chain`], by the index of its row there.
type PowerKey = (usize, i64);

/// The power $E^m$ of the series `b` of a row, whose terms hash to `h`, up to degree `top`.
#[allow(clippy::too_many_arguments)]
fn row_power<R: Ring, K: Key, W: LevelWord>(
    ring: &R,
    marker: W,
    (b, h): &RowSeries<K, W, R::Elem>,
    m: i64,
    top: u32,
    ints: &[R::Elem],
    inv: &[R::Elem],
) -> Power<W, R::Elem> {
    let mut p = Power {
        hashes: Vec::new(),
        vals: Vec::new(),
        groups: Vec::new(),
    };
    let mut ws = ExpWorkspace::new(marker, top);
    ws.exp(ring, &[m as i32], b, h, None, ints, inv, top, |h, e, f| {
        match p.groups.last_mut() {
            Some(g) if g.0 == e => g.2 += 1,
            _ => p.groups.push((e, p.hashes.len(), p.hashes.len() + 1)),
        }
        p.hashes.push(h);
        p.vals.push(f);
    });
    p
}

/// The powers of the rows of a [`Chain`] that the curves applied so far needed, by the index
/// of the row there and the exponent, each with the degree it goes up to.
type ChainPowers<W, E> = HashMap<PowerKey, (u32, Power<W, E>)>;

/// The series of a row of the tree, with the hashes of its terms.
type RowSeries<K, W, E> = (SparsePoly<K, E>, Vec<W>);

/// A row of a [`Chain`], by its index among the rows outside the tree, with its series.
type ChainRow<K, W, E> = (usize, RowSeries<K, W, E>);

/// A worker thread, behind a lock that only its thread takes, but when the terms it kept are
/// added to the leaves.
type Worker<K, W, E> = Mutex<TreeWorker<K, W, E>>;

/// The final terms of a node of one degree: the node, the degree and the terms.
type NodeTerms<W, E> = (usize, u32, Vec<(W, E)>);

/// A product into a table: the target node and degree, the index of the terms of the source
/// among the [`NodeTerms`], and the range of the terms of the power.
type Task = ((usize, u32), usize, usize, usize);

/// The products into one table that one thread computes: their cost, the products, and for a
/// table in parts, which of them, and which range of the terms of its source; all of them
/// otherwise.
type Item<'a> = (usize, &'a [Task], Option<(usize, Range<usize>)>);

/// A node of the tree: the curves with a prefix $(m_1, \dots, m_j)$ of the exponents of the
/// rows of the tree, with the terms known so far in a table per degree.
struct Node<W: LevelWord, E> {
    parent: usize,
    depth: usize,
    /// The last entry of the prefix, the exponent of the power of its row.
    m: i64,
    tabs: Vec<Tab<W, E>>,
}

/// The table of a node for one degree, in parts by hash ([`part_of`]): a single one for most
/// nodes, and several for the root, whose tables are the largest, so that a product into one
/// of them can be split between the threads, which fill its parts through buffers as they
/// fill a [`Sink`]. Its children keep one part: a product in pieces takes about twice the
/// time per pair, and theirs were faster whole (by 3–10% on 8 threads of an M1 Max).
struct Tab<W: LevelWord, E>(Sink<W, E>);

impl<W: LevelWord, E: Copy + Default> Tab<W, E> {
    fn new(marker: W, parts: usize) -> Self {
        Self(
            (0..parts)
                .map(|_| Mutex::new(CompactTable::new(marker)))
                .collect(),
        )
    }

    /// Takes the locks of all of its parts.
    fn lock(&self) -> TabGuard<'_, W, E> {
        TabGuard(self.0.iter().map(|t| t.lock().unwrap()).collect())
    }

    /// Adds the terms of `sources`, and returns whether it had none before. A table of one
    /// part, as most are, takes its lock without collecting the guards.
    fn add<R: Ring<Elem = E>>(&self, ring: &R, sources: impl IntoIterator<Item = (W, E)>) -> bool {
        if let [t] = &self.0[..] {
            let mut t = t.lock().unwrap();
            let was_empty = t.is_empty();
            add_all(ring, sources, &mut t);
            return was_empty;
        }
        let mut t = self.lock();
        let was_empty = t.is_empty();
        t.add_all(ring, sources);
        was_empty
    }

    fn is_empty_mut(&mut self) -> bool {
        self.0.iter_mut().all(|t| t.get_mut().unwrap().is_empty())
    }

    /// Adds the term $(h, v)$.
    fn add_mut<R: Ring<Elem = E>>(&mut self, ring: &R, h: W, v: E) {
        let n = self.0.len();
        let t = self.0[part_of(h, n)].get_mut().unwrap().get_or_insert(h);
        *t = ring.add(*t, v);
    }

    fn release(&mut self) {
        for t in self.0.iter_mut() {
            t.get_mut().unwrap().release();
        }
    }
}

/// A [`Tab`] with the locks of all of its parts.
struct TabGuard<'a, W: LevelWord, E>(Vec<MutexGuard<'a, CompactTable<W, E>>>);

impl<W: LevelWord, E: Copy + Default> TabGuard<'_, W, E> {
    fn is_empty(&self) -> bool {
        self.0.iter().all(|t| t.is_empty())
    }

    fn iter(&self) -> impl Iterator<Item = (W, E)> + '_ {
        self.0.iter().flat_map(|t| t.iter())
    }

    fn release(&mut self) {
        for t in self.0.iter_mut() {
            t.release();
        }
    }

    /// Adds the terms of `sources`.
    fn add_all<R: Ring<Elem = E>>(&mut self, ring: &R, sources: impl IntoIterator<Item = (W, E)>) {
        let n = self.0.len();
        if n == 1 {
            add_all(ring, sources, &mut self.0[0]);
            return;
        }
        ahead(
            &mut self.0[..],
            sources,
            |t, (h, _)| t[part_of(h, n)].prefetch(h),
            |t, (h, v)| {
                let t = t[part_of(h, n)].get_or_insert(h);
                *t = ring.add(*t, v);
            },
        );
    }
}

/// A curve of a layer, 32 bytes with a 128-bit key and residues of one prime: the low-memory
/// mode keeps every one but those of the last window. Its hash is taken again from the key.
#[derive(Clone, Copy)]
struct TreeCurve<K, E> {
    key: K,
    deg: u32,
    /// The index of its leaf.
    leaf: u32,
    /// What is subtracted at the curve: $n_C$, or what the source gives.
    val: E,
}

/// What a worker thread keeps from one curve to the next.
struct TreeWorker<K, W: LevelWord, E> {
    ws: ExpWorkspace<W, E>,
    curve: Vec<i32>,
    /// The terms of the curves built so far, as hashes, degrees and values, when they are
    /// kept until the layer is done.
    terms: Vec<(W, u32, E)>,
    /// The index of each curve built so far, with the range of its terms.
    curves: Vec<(usize, usize, usize)>,
    /// The tables of the leaves that the terms filled, as node and degree.
    filled: Vec<(usize, u32)>,
    /// One buffer per shard.
    out: Vec<OutBuf<K, E>>,
    /// One buffer per part of a sink.
    bufs: Vec<Vec<(W, E)>>,
    /// The terms of the mixed part of the exponential of a curve, for the [`Chain`].
    mixed: Vec<(W, u32, E)>,
}

/// The tables of the root for one of the top degrees, which no power reaches beyond, so that
/// every term of those degrees, wherever in the tree it arises, only sums up to the root:
/// it goes there directly, into parts by hash that the threads fill at once.
type Sink<W, E> = Vec<Mutex<CompactTable<W, E>>>;

/// The part of a [`Sink`] of `n` parts that hash `h` goes to: a mix of its top bits, since
/// the tables take their buckets from those in order.
#[inline]
fn part_of<W: LevelWord>(h: W, n: usize) -> usize {
    let x = (h.top(32) as u32).wrapping_mul(0x9E37_79B9);
    ((x as u64 * n as u64) >> 32) as usize
}

/// Adds the terms in `bufs`, one buffer per part of `sink`, to their parts, and empties
/// them.
fn sink_flush<R: Ring, W: LevelWord>(
    ring: &R,
    sink: &Sink<W, R::Elem>,
    bufs: &mut [Vec<(W, R::Elem)>],
) {
    for (part, buf) in sink.iter().zip(bufs.iter_mut()) {
        if !buf.is_empty() {
            add_all(ring, buf.drain(..), &mut part.lock().unwrap());
        }
    }
}

/// Buffers the term $(h, v)$ for its part of `sink` in `bufs`, and adds the buffer to the
/// part if it holds `flush` terms, `flush_at(sink.len())` (as many as the extraction buffers
/// for a shard, for as many parts), which the callers take once.
#[inline]
fn sink_push<R: Ring, W: LevelWord>(
    ring: &R,
    sink: &Sink<W, R::Elem>,
    bufs: &mut [Vec<(W, R::Elem)>],
    flush: usize,
    h: W,
    v: R::Elem,
) {
    let k = part_of(h, sink.len());
    let buf = &mut bufs[k];
    buf.push((h, v));
    if buf.len() >= flush {
        add_all(ring, buf.drain(..), &mut sink[k].lock().unwrap());
    }
}

/// Adds `terms` to `sink`, through the buffers `bufs`.
fn sink_add<R: Ring, W: LevelWord>(
    ring: &R,
    sink: &Sink<W, R::Elem>,
    terms: impl IntoIterator<Item = (W, R::Elem)>,
    bufs: &mut Vec<Vec<(W, R::Elem)>>,
) {
    bufs.resize_with(sink.len(), Vec::new);
    let flush = flush_at(sink.len());
    for (h, v) in terms {
        sink_push(ring, sink, bufs, flush, h, v);
    }
    sink_flush(ring, sink, bufs);
}

/// The buffers of one piece of [`sink_in_order`], one per part of every sink.
type SinkBufs<W, E> = Vec<Vec<(W, E)>>;

/// About the most terms a piece of [`sink_in_order`] produces.
const SINK_PIECE: usize = 1 << 16;

/// About the most terms the pieces of a batch of [`sink_in_order`] produce.
const SINK_BATCH: usize = 1 << 20;

/// Adds the terms that `n` pieces produce to `sinks` in an order that does not depend on the
/// threads, for a ring that is not exact: each piece runs on one thread and fills one buffer
/// per part of every sink, the part of index `k` of the sink of index `i` taking the buffer
/// of index `i * parts + k`, and each part takes the buffers of the pieces in their order, a
/// batch of pieces of about [`SINK_BATCH`] terms by `cost` at a time.
fn sink_in_order<R: Ring, W: LevelWord>(
    ring: &R,
    sinks: &[Sink<W, R::Elem>],
    n: usize,
    cost: impl Fn(usize) -> usize,
    piece: impl Fn(usize, &mut [Vec<(W, R::Elem)>]) + Sync,
) {
    let parts = sinks.first().map_or(0, Vec::len);
    let n_bufs = sinks.len() * parts;
    let mut at = 0;
    while at < n {
        let (mut end, mut size) = (at + 1, cost(at));
        while end < n && size.saturating_add(cost(end)) <= SINK_BATCH {
            size += cost(end);
            end += 1;
        }
        let outs: Vec<SinkBufs<W, R::Elem>> = (at..end)
            .into_par_iter()
            .map(|i| {
                let mut bufs = vec![Vec::new(); n_bufs];
                piece(i, &mut bufs);
                bufs
            })
            .collect();
        (0..n_bufs).into_par_iter().for_each(|j| {
            let mut t = sinks[j / parts][j % parts].lock().unwrap();
            for out in &outs {
                add_all(ring, out[j].iter().copied(), &mut t);
            }
        });
        at = end;
    }
}

/// The node of `prefix`, created with its ancestors if needed, with tables of one part.
fn node_of<W: LevelWord, E: Copy + Default>(
    prefix: &[i64],
    nodes: &mut Vec<Node<W, E>>,
    index: &mut HashMap<Vec<i64>, usize>,
    marker: W,
    max_deg: u32,
) -> usize {
    if let Some(&n) = index.get(prefix) {
        return n;
    }
    let parent = node_of(&prefix[..prefix.len() - 1], nodes, index, marker, max_deg);
    nodes.push(Node {
        parent,
        depth: prefix.len(),
        m: prefix[prefix.len() - 1],
        tabs: new_tabs(marker, max_deg, 1),
    });
    index.insert(prefix.to_vec(), nodes.len() - 1);
    nodes.len() - 1
}

/// The tables of a node, one per degree up to `max_deg`, empty, in `parts` parts.
fn new_tabs<W: LevelWord, E: Copy + Default>(
    marker: W,
    max_deg: u32,
    parts: usize,
) -> Vec<Tab<W, E>> {
    (0..=max_deg).map(|_| Tab::new(marker, parts)).collect()
}

/// How many terms ahead [`ahead`] prefetches, a power of two.
const ADD_AHEAD: usize = 8;

/// Applies `f` to `state` and each term of `sources` in their order, after applying `pre` to
/// it [`ADD_AHEAD`] terms earlier, which prefetches the entry of a table in `state` that `f`
/// will add it to: each add misses the caches otherwise, which made the adds of buffered
/// terms the costliest part of the tree.
#[inline]
fn ahead<S: ?Sized, T: Copy + Default>(
    state: &mut S,
    sources: impl IntoIterator<Item = T>,
    pre: impl Fn(&S, T),
    mut f: impl FnMut(&mut S, T),
) {
    let mut window = [T::default(); ADD_AHEAD];
    let (mut read, mut done) = (0, 0);
    for x in sources {
        pre(state, x);
        if read - done == ADD_AHEAD {
            f(state, window[done % ADD_AHEAD]);
            done += 1;
        }
        window[read % ADD_AHEAD] = x;
        read += 1;
    }
    while done < read {
        f(state, window[done % ADD_AHEAD]);
        done += 1;
    }
}

/// Adds the terms of `sources` to `target`.
fn add_all<R: Ring, W: LevelWord>(
    ring: &R,
    sources: impl IntoIterator<Item = (W, R::Elem)>,
    target: &mut CompactTable<W, R::Elem>,
) {
    ahead(
        target,
        sources,
        |t, (h, _)| t.prefetch(h),
        |t, (h, v)| {
            let t = t.get_or_insert(h);
            *t = ring.add(*t, v);
        },
    );
}

/// Adds $f_v l_j$ at $v + u_j$ to `target` for every source $(v, f_v)$ and every term
/// $(u_j, l_j)$ of `hs` and `vs`, the classes given by their hashes.
fn product<R: Ring, W: LevelWord>(
    ring: &R,
    sources: &[(W, R::Elem)],
    hs: &[W],
    vs: &[R::Elem],
    target: &mut CompactTable<W, R::Elem>,
) {
    for &(hb, fb) in sources {
        for (j, (&hu, &lu)) in hs.iter().zip(vs).enumerate() {
            if let Some(&hp) = hs.get(j + PREFETCH) {
                target.prefetch(hb.wadd(hp));
            }
            ring.fma(target.get_or_insert(hb.wadd(hu)), lu, fb);
        }
    }
}

/// [`extract`] along the tree of the rows `rows`, with `beta` along them.
#[allow(clippy::too_many_arguments)]
pub(super) fn extract_tree<R: Ring, L: KeyLayout>(
    ring: &R,
    layout: &L,
    grading: &[i32],
    beta: SparsePoly<L::Key, R::Elem>,
    rows: &[Vec<i32>],
    inst: SparsePoly<L::Key, R::Elem>,
    inv: &[R::Elem],
    max_deg: u32,
    lightcone: &Lightcone<L::Key>,
    tuning: &Tuning,
    source: Option<Source<'_, R::Elem>>,
    out: Out<'_, L::Key, R::Elem>,
) -> Result<(), Error> {
    let h11 = layout.dim();
    // Every class the extraction touches is a sum of terms of beta and of the series.
    let mut bounds = BoxBounds::new(h11, max_deg);
    let mut c = vec![0; h11];
    for p in [&beta, &inst] {
        for i in 0..p.len_upto(max_deg) {
            if p.degs()[i] > 0 {
                layout.unpack(p.keys()[i], &mut c);
                bounds.add(&c, p.degs()[i]);
            }
        }
    }
    let level_box = bounds.finish(grading);
    with_level!(L::Key, &level_box, grading, tuning, |level| tree_with(
        ring, layout, &level, beta, rows, inst, inv, max_deg, lightcone, tuning, source, out,
    ))
}

/// What the tree takes from beta: its rows, the series of each one with the hashes of its
/// terms, and beta along the other rows, without the terms where they all vanish, with the
/// hashes of its terms.
struct TreeRows<K, W, E> {
    tree: Vec<usize>,
    row_series: Vec<RowSeries<K, W, E>>,
    rest_rows: Vec<Vec<i32>>,
    rest_beta: SparsePoly<K, E>,
    rest_hashes: Vec<W>,
    /// The hashes of the classes.
    level: LevelLayout<W>,
    /// The lowest degree of beta.
    delta: u32,
    /// [`Tuning::leaf_window`].
    window: Option<u32>,
    /// [`Tuning::sinks`].
    sinks: bool,
    /// How the curves build their exponentials along the other rows, for an exact ring; by the
    /// Euler recurrence over `rest_beta` otherwise.
    chain: Option<Chain<K, W, E>>,
}

/// The exponential of a curve along the rows outside the tree as a chain of products by powers
/// of single rows. Each term of $\beta$ along those rows with one negative intersection is on
/// one row $r$ only, so with $\beta'_r$ those of row $r$ and $\mu$ the others (the terms with
/// none, a few dozen), $\exp(L'_C) = \exp(C \cdot \mu) \prod_r \exp(\beta'_r)^{m_r(C)}$. A
/// curve builds the first factor by the Euler recurrence and multiplies it in place by the
/// powers, computed once per row and exponent for all threads ([`chain_powers`]): on `h11_8`
/// at degree 24 that takes the 270 M pairs of the recurrence to 30 M and 72 M of products. The
/// products are regrouped sums, so a ring that is not exact keeps the recurrence, whose order
/// is fixed.
struct Chain<K, W, E> {
    mixed: SparsePoly<K, E>,
    mixed_hashes: Vec<W>,
    /// The rows with terms of their own, as indices into the rows outside the tree, with
    /// those terms, the rows of the fewest terms first.
    single: Vec<ChainRow<K, W, E>>,
    marker: W,
}

/// [`extract_tree`] with the classes hashed by `level`: the series one component at a time.
#[allow(clippy::too_many_arguments)]
fn tree_with<R: Ring, L: KeyLayout, W: LevelWord>(
    ring: &R,
    layout: &L,
    level: &LevelLayout<W>,
    beta: SparsePoly<L::Key, R::Elem>,
    rows: &[Vec<i32>],
    inst: SparsePoly<L::Key, R::Elem>,
    inv: &[R::Elem],
    max_deg: u32,
    lightcone: &Lightcone<L::Key>,
    tuning: &Tuning,
    source: Option<Source<'_, R::Elem>>,
    out: Out<'_, L::Key, R::Elem>,
) -> Result<(), Error> {
    log::debug!("level hashes of {} bits", W::BITS);
    #[cfg(feature = "gpu")]
    if tuning.gpu && inst.width() == 1 && lightcone.is_all() && source.is_none() {
        let done = gpu::extract(
            ring, layout, level, &beta, rows, &inst, inv, max_deg, tuning, &mut *out,
        );
        match done {
            Ok(r) => return r,
            Err(why) => log::warn!("gpu: {why}; extracting on the CPU"),
        }
    }
    let tree_rows = {
        let h11 = layout.dim();
        let mut c = vec![0; h11];
        let n_beta = beta.len_upto(max_deg);
        let hashes: Vec<W> = (0..n_beta)
            .map(|u| {
                layout.unpack(beta.keys()[u], &mut c);
                level.hash(&c)
            })
            .collect();
        let tree = tree_rows(ring, &beta, rows.len(), max_deg, tuning.tree_depth);
        let row_series: Vec<RowSeries<L::Key, W, R::Elem>> = tree
            .iter()
            .map(|&r| {
                let mut b = SparsePoly::new(1);
                let mut h = Vec::new();
                for (u, &hash) in hashes.iter().enumerate() {
                    let v = beta.values(u)[r];
                    if !ring.is_zero(v) {
                        b.push(beta.keys()[u], beta.degs()[u], &[v]);
                        h.push(hash);
                    }
                }
                (b, h)
            })
            .collect();
        let rest: Vec<usize> = (0..rows.len()).filter(|r| !tree.contains(r)).collect();
        let rest_rows: Vec<Vec<i32>> = rest.iter().map(|&r| rows[r].clone()).collect();
        let mut rest_beta = SparsePoly::new(rest.len());
        let mut rest_hashes = Vec::new();
        let mut v = vec![R::Elem::default(); rest.len()];
        for (u, &hash) in hashes.iter().enumerate() {
            for (x, &r) in v.iter_mut().zip(&rest) {
                *x = beta.values(u)[r];
            }
            if v.iter().any(|&x| !ring.is_zero(x)) {
                rest_beta.push(beta.keys()[u], beta.degs()[u], &v);
                rest_hashes.push(hash);
            }
        }
        let chain = if R::EXACT {
            chain(ring, &rest_beta, &rest_hashes, level.marker())
        } else {
            None
        };
        TreeRows {
            tree,
            row_series,
            rest_rows,
            rest_beta,
            rest_hashes,
            level: level.clone(),
            delta: beta.degs().first().map_or(1, |&d| d.max(1)),
            window: tuning.leaf_window,
            sinks: tuning.sinks,
            chain,
        }
    };
    // The tree only needs what it took.
    drop(beta);
    let width = inst.width();
    if width == 1 {
        return tree_in(
            ring, layout, level, &tree_rows, rows, inst, inv, max_deg, lightcone, source, 0, 1, out,
        );
    }
    let mut map = SlotMap::new(width, inst.len());
    for k in 0..width {
        let mut part = SparsePoly::new(1);
        for i in 0..inst.len() {
            let v = inst.values(i)[k];
            if !ring.is_zero(v) {
                part.push(inst.keys()[i], inst.degs()[i], &[v]);
            }
        }
        tree_in(
            ring,
            layout,
            level,
            &tree_rows,
            rows,
            part,
            inv,
            max_deg,
            lightcone,
            source,
            k,
            width,
            &mut |got| {
                for i in 0..got.len() {
                    map.get_or_insert(got.keys()[i], got.degs()[i])[k] = got.values(i)[0];
                }
            },
        )?;
    }
    out(map.take());
    Ok(())
}

/// The [`Chain`] of `beta` along the rows outside the tree, whose terms hash to `hashes`, if
/// some of its terms are on one row only.
fn chain<R: Ring, K: Key, W: LevelWord>(
    ring: &R,
    beta: &SparsePoly<K, R::Elem>,
    hashes: &[W],
    marker: W,
) -> Option<Chain<K, W, R::Elem>> {
    let nr = beta.width();
    let mut mixed = SparsePoly::new(nr);
    let mut mixed_hashes = Vec::new();
    let mut single: Vec<ChainRow<K, W, R::Elem>> = (0..nr)
        .map(|r| (r, (SparsePoly::new(1), Vec::new())))
        .collect();
    for (u, &h) in hashes.iter().enumerate() {
        let vals = beta.values(u);
        let mut nz = (0..nr).filter(|&r| !ring.is_zero(vals[r]));
        match (nz.next(), nz.next()) {
            (Some(r), None) => {
                single[r]
                    .1
                     .0
                    .push(beta.keys()[u], beta.degs()[u], &[vals[r]]);
                single[r].1 .1.push(h);
            }
            _ => {
                mixed.push(beta.keys()[u], beta.degs()[u], vals);
                mixed_hashes.push(h);
            }
        }
    }
    single.retain(|(_, (b, _))| !b.is_empty());
    if single.is_empty() {
        return None;
    }
    single.sort_by_key(|(_, (b, _))| b.len());
    Some(Chain {
        mixed,
        mixed_hashes,
        single,
        marker,
    })
}

/// Adds to `powers` those that the exponentials of `curves` up to degree `hi` need, or
/// extends those that do not go far enough. A power $E^m$ is only needed by curves of degree
/// about $|m|$ at least, whose exponentials go that much less far, so that each goes as far
/// as its curves need, and the threads share one.
#[allow(clippy::too_many_arguments)]
fn chain_powers<R: Ring, L: KeyLayout, W: LevelWord>(
    ring: &R,
    layout: &L,
    chain: &Chain<L::Key, W, R::Elem>,
    rows: &[Vec<i32>],
    curves: &[TreeCurve<L::Key, R::Elem>],
    hi: u32,
    ints: &[R::Elem],
    inv: &[R::Elem],
    powers: &mut ChainPowers<W, R::Elem>,
) {
    let needed: HashMap<PowerKey, u32> = curves
        .par_iter()
        .fold(
            || (vec![0; layout.dim()], HashMap::new()),
            |(mut c, mut needed), t| {
                if t.deg < hi {
                    layout.unpack(t.key, &mut c);
                    for (i, (r, (b, _))) in chain.single.iter().enumerate() {
                        let m = crate::modular::dot(&c, &rows[*r]);
                        let top = hi - t.deg;
                        if m != 0 && b.degs()[0] <= top {
                            let x = needed.entry((i, m)).or_insert(0);
                            *x = top.max(*x);
                        }
                    }
                }
                (c, needed)
            },
        )
        .map(|(_, needed)| needed)
        .reduce(HashMap::new, |mut a, b| {
            for (k, top) in b {
                let x = a.entry(k).or_insert(0);
                *x = top.max(*x);
            }
            a
        });
    let missing: Vec<(PowerKey, u32)> = needed
        .into_iter()
        .filter(|(k, top)| powers.get(k).is_none_or(|p| p.0 < *top))
        .collect();
    let computed: Vec<_> = missing
        .into_par_iter()
        .with_max_len(1)
        .map(|((i, m), top)| {
            let p = row_power(ring, chain.marker, &chain.single[i].1, m, top, ints, inv);
            ((i, m), (top, p))
        })
        .collect();
    powers.extend(computed);
}

/// Calls `emit(h, e, f)` for every nonzero term of positive degree `e` up to `top` of the
/// exponential of `curve` along `rows`, the rows outside the tree, in order of degree, as
/// [`ExpWorkspace::exp`] does, but by `chain`.
#[allow(clippy::too_many_arguments)]
fn chain_exp<R: Ring, K: Key, W: LevelWord>(
    ring: &R,
    chain: &Chain<K, W, R::Elem>,
    rows: &[Vec<i32>],
    ws: &mut ExpWorkspace<W, R::Elem>,
    powers: &ChainPowers<W, R::Elem>,
    mixed: &mut Vec<(W, u32, R::Elem)>,
    curve: &[i32],
    ints: &[R::Elem],
    inv: &[R::Elem],
    top: u32,
    mut emit: impl FnMut(W, u32, R::Elem),
) {
    mixed.clear();
    ws.exp(
        ring,
        curve,
        &chain.mixed,
        &chain.mixed_hashes,
        Some(rows),
        ints,
        inv,
        top,
        |h, e, f| mixed.push((h, e, f)),
    );
    // The recurrence leaves the levels empty; they take the mixed part, then the products.
    let levels = &mut ws.levels;
    *levels[0].get_or_insert(W::default()) = ring.one();
    for &(h, e, f) in mixed.iter() {
        *levels[e as usize].get_or_insert(h) = f;
    }
    for (i, (r, series)) in chain.single.iter().enumerate() {
        let m = crate::modular::dot(curve, &rows[*r]);
        if m == 0 || series.0.degs()[0] > top {
            continue;
        }
        // Computed by `chain_powers` up to at least `top`.
        let p = &powers[&(i, m)].1;
        // In place, from the top down: every term of the power but the first, 1, has positive
        // degree, so each level is read before anything is added to it.
        for e in (0..top).rev() {
            let (below, above) = levels.split_at_mut(e as usize + 1);
            let src = &below[e as usize];
            if src.is_empty() {
                continue;
            }
            for &(g, j0, j1) in &p.groups {
                if g > top - e {
                    break;
                }
                let target = &mut above[g as usize - 1];
                let (hs, vs) = (&p.hashes[j0..j1], &p.vals[j0..j1]);
                for (h, f) in src.iter() {
                    if ring.is_zero(f) {
                        continue;
                    }
                    for (j, (&hu, &lu)) in hs.iter().zip(vs).enumerate() {
                        if let Some(&hp) = hs.get(j + PREFETCH) {
                            target.prefetch(h.wadd(hp));
                        }
                        ring.fma(target.get_or_insert(h.wadd(hu)), lu, f);
                    }
                }
            }
        }
    }
    for e in 0..=top {
        let level = &mut levels[e as usize];
        if level.is_empty() {
            continue;
        }
        if e > 0 {
            for (h, f) in level.iter() {
                if !ring.is_zero(f) {
                    emit(h, e, f);
                }
            }
        }
        if level.capacity() > LEVEL_KEEP {
            level.release();
        } else {
            level.clear();
        }
    }
}

/// The rows of the tree for `beta` along `rows`, those of the most terms up to `max_deg` first:
/// `depth` of them, or as [`AUTO_SHARE`] says.
fn tree_rows<R: Ring, K: Key>(
    ring: &R,
    beta: &SparsePoly<K, R::Elem>,
    n_rows: usize,
    max_deg: u32,
    depth: Option<usize>,
) -> Vec<usize> {
    let mut counts = vec![0usize; n_rows];
    for u in 0..beta.len_upto(max_deg) {
        for (n, &v) in counts.iter_mut().zip(beta.values(u)) {
            if !ring.is_zero(v) {
                *n += 1;
            }
        }
    }
    let mut order: Vec<usize> = (0..n_rows).filter(|&r| counts[r] > 0).collect();
    order.sort_by_key(|&r| core::cmp::Reverse(counts[r]));
    let depth = depth.unwrap_or_else(|| {
        let top = order.first().map_or(0, |&r| counts[r]) as f64;
        order
            .iter()
            .take_while(|&&r| counts[r] as f64 >= AUTO_SHARE * top)
            .count()
            .min(AUTO_MAX_DEPTH)
    });
    order.truncate(depth);
    order
}

/// [`extract_tree`] for component `k` of `width`, given in `inst`, with the classes hashed by
/// `level`.
#[allow(clippy::too_many_arguments)]
fn tree_in<R: Ring, L: KeyLayout, W: LevelWord>(
    ring: &R,
    layout: &L,
    level: &LevelLayout<W>,
    tree_rows: &TreeRows<L::Key, W, R::Elem>,
    rows: &[Vec<i32>],
    inst: SparsePoly<L::Key, R::Elem>,
    inv: &[R::Elem],
    max_deg: u32,
    lightcone: &Lightcone<L::Key>,
    source: Option<Source<'_, R::Elem>>,
    k: usize,
    width: usize,
    out: Out<'_, L::Key, R::Elem>,
) -> Result<(), Error> {
    let h11 = layout.dim();
    let marker = level.marker();
    let units: Vec<L::Key> = (0..h11)
        .map(|t| {
            let mut e = vec![0; h11];
            e[t] = 1;
            layout.try_pack(&e).unwrap_or_default()
        })
        .collect();
    let keys = level.offset_keys(&units);
    let ints: Vec<R::Elem> = (0..=max_deg).map(|n| ring.int(n as i64)).collect();
    let TreeRows {
        tree,
        row_series,
        delta,
        ..
    } = tree_rows;
    let (depth, delta) = (tree.len(), *delta);

    // The power $E_j^m$ of the row of depth j + 1, up to degree `top`.
    let power =
        |j: usize, m: i64, top: u32| row_power(ring, marker, &row_series[j], m, top, &ints, inv);
    let mut powers: HashMap<PowerKey, Power<W, R::Elem>> = HashMap::new();

    let threads = rayon::current_num_threads();
    let n_shards = if threads == 1 { 1 } else { 4 * threads };
    let mut shards = new_shards(&inst, n_shards);
    // The shards hold the series now.
    drop(inst);
    let mut workers: Vec<Worker<L::Key, W, R::Elem>> = (0..threads)
        .map(|_| {
            Mutex::new(TreeWorker {
                ws: ExpWorkspace::new(marker, max_deg),
                curve: vec![0; h11],
                terms: Vec::new(),
                curves: Vec::new(),
                filled: Vec::new(),
                out: (0..n_shards).map(|_| OutBuf::new(n_shards)).collect(),
                bufs: Vec::new(),
                mixed: Vec::new(),
            })
        })
        .collect();
    // The tables of the root are in parts when the threads can share the products into them,
    // which needs an exact ring, whose sums may be taken in any order.
    let wide = if R::EXACT && threads > 1 {
        TAB_PARTS * threads
    } else {
        1
    };
    let mut nodes: Vec<Node<W, R::Elem>> = vec![Node {
        parent: usize::MAX,
        depth: 0,
        m: 0,
        tabs: new_tabs(marker, max_deg, wide),
    }];
    let mut index: HashMap<Vec<i64>, usize> = HashMap::from([(Vec::new(), 0)]);
    // The nodes whose tables of each degree have terms, possibly with repetitions.
    let mut active: Vec<Vec<usize>> = vec![Vec::new(); max_deg as usize + 1];
    let in_lightcone = |key: L::Key, c: &mut [i32]| {
        lightcone.is_all() || {
            layout.unpack(key, c);
            lightcone.contains(key, c)
        }
    };

    let mut layer: Vec<TreeCurve<L::Key, R::Elem>> = Vec::new();
    // With a window of leaf degrees, the leaves only take the terms of its degrees, and the
    // curves of the earlier windows build their exponentials again for each new one.
    let mut win_end = 1;
    // Every term of a power but the first has degree at least delta, so the terms of the
    // degrees from `root_from` on go to the sinks.
    let root_from = if tree_rows.sinks {
        (max_deg + 1).saturating_sub(delta).max(1)
    } else {
        max_deg + 1
    };
    let n_parts = if threads == 1 { 1 } else { 4 * threads };
    let sinks: Vec<Sink<W, R::Elem>> = (root_from..=max_deg)
        .map(|_| {
            (0..n_parts)
                .map(|_| Mutex::new(CompactTable::new(marker)))
                .collect()
        })
        .collect();
    let mut stored: Vec<TreeCurve<L::Key, R::Elem>> = Vec::new();
    let mut chain_powers: ChainPowers<W, R::Elem> = HashMap::new();
    let mut d = 1;
    while d <= max_deg {
        crate::interrupt::check(Error::Interrupted)?;
        let top = (d + delta).min(max_deg + 1);
        // A new window: the curves of the earlier ones add their terms of its degrees.
        if d >= win_end {
            let h = tree_rows.window.map_or(max_deg, |h| h.max(delta));
            let start = d;
            win_end = d.saturating_add(h).min(max_deg + 1);
            push_exps(
                ring,
                layout,
                tree_rows,
                &ints,
                inv,
                &nodes,
                &mut workers,
                &stored,
                start,
                win_end - 1,
                (root_from, &sinks),
                threads,
                &mut active,
                &mut chain_powers,
            );
            if win_end > max_deg {
                stored = Vec::new();
            }
        }

        // Sum the terms of the degrees of the layer up the tree, and subtract the root and its
        // children from the series.
        for x in d..top {
            let xi = x as usize;
            for j in (2..=depth).rev() {
                let mut kids: Vec<(usize, usize)> = active[xi]
                    .iter()
                    .filter(|&&n| nodes[n].depth == j)
                    .map(|&n| (nodes[n].parent, n))
                    .collect();
                kids.sort_unstable();
                kids.dedup();
                let nodes = &nodes;
                let filled: Vec<usize> = kids
                    .chunk_by(|a, b| a.0 == b.0)
                    .collect::<Vec<_>>()
                    .into_par_iter()
                    .with_max_len(1)
                    .filter_map(|g| {
                        let p = g[0].0;
                        let mut t = nodes[p].tabs[xi].lock();
                        let was_empty = t.is_empty();
                        for &(_, n) in g {
                            t.add_all(ring, nodes[n].tabs[xi].lock().iter());
                        }
                        (was_empty && !t.is_empty()).then_some(p)
                    })
                    .collect();
                active[xi].extend(filled);
            }
            let mut emitted: Vec<usize> = active[xi]
                .iter()
                .copied()
                .filter(|&n| nodes[n].depth == 1)
                .chain([0])
                .collect();
            emitted.sort_unstable();
            emitted.dedup();
            let sink = (x >= root_from).then(|| &sinks[(x - root_from) as usize]);
            let tables: Vec<MutexGuard<CompactTable<W, R::Elem>>> = emitted
                .iter()
                .flat_map(|&n| nodes[n].tabs[xi].0.iter())
                .chain(sink.into_iter().flatten())
                .map(|t| t.lock().unwrap())
                .collect();
            // An exact ring subtracts the terms as its buffers fill. Otherwise they are kept
            // until they are subtracted in order, so the tables go in pieces, a batch of them
            // at a time, a piece taking the place of a curve.
            let (piece, batch) = if R::EXACT {
                (usize::MAX, usize::MAX)
            } else {
                (EMIT_PIECE, EMIT_BATCH)
            };
            let mut pieces: Vec<(usize, Range<usize>)> = Vec::new();
            for (t, tab) in tables.iter().enumerate() {
                let n = tab.capacity();
                let mut a: usize = 0;
                while a < n {
                    let b = a.saturating_add(piece).min(n);
                    pieces.push((t, a..b));
                    a = b;
                }
            }
            let mut at = 0;
            while at < pieces.len() {
                let (mut end, mut size) = (at + 1, pieces[at].1.len());
                while end < pieces.len() && size.saturating_add(pieces[end].1.len()) <= batch {
                    size += pieces[end].1.len();
                    end += 1;
                }
                let (shards_r, workers_r, keys, tables) = (&shards, &workers, &keys, &tables);
                pieces[at..end]
                    .par_iter()
                    .enumerate()
                    .for_each(|(i, (t, range))| {
                        let w = rayon::current_thread_index().unwrap_or(0);
                        let mut worker = workers_r[w].lock().unwrap();
                        let TreeWorker { curve, out, .. } = &mut *worker;
                        let src = (!R::EXACT).then_some(i as u32);
                        for (h, f) in tables[*t].iter_range(range.clone()) {
                            if ring.is_zero(f) {
                                continue;
                            }
                            let key = keys.key(h, x);
                            if in_lightcone(key, curve) {
                                emit_values(ring, shards_r, out, src, key, x, [f]);
                            }
                        }
                    });
                if !R::EXACT {
                    fold_outs(ring, &mut workers, &mut shards);
                }
                at = end;
            }
        }
        for x in d..top {
            nodes[0].tabs[x as usize].release();
            if x >= root_from {
                for part in &sinks[(x - root_from) as usize] {
                    part.lock().unwrap().release();
                }
            }
        }
        fold_outs(ring, &mut workers, &mut shards);

        // The curves of the layer, read from the shards in parallel and sorted by key.
        let parts: Vec<Vec<TreeCurve<L::Key, R::Elem>>> = shards
            .par_iter_mut()
            .map(|shard| {
                let shard = shard.get_mut().unwrap();
                let (mut c, mut values) = (vec![0; h11], vec![R::Elem::default(); width]);
                let mut part = Vec::new();
                while shard.heap.min_deg().is_some_and(|e| e < top) {
                    let slot = shard.heap.pop().unwrap();
                    let (key, deg) = (shard.map.key(slot), shard.map.deg(slot));
                    let mut val = shard.map.values(slot)[0];
                    // A curve of the maximum degree has nothing left to change, and one
                    // outside the lightcones only changes curves outside them.
                    if deg == 0 || deg >= max_deg || ring.is_zero(val) || !in_lightcone(key, &mut c)
                    {
                        continue;
                    }
                    if let Some(source) = source {
                        layout.unpack(key, &mut c);
                        source(&c, deg, &mut values);
                        val = values[k];
                        if ring.is_zero(val) {
                            continue;
                        }
                    }
                    part.push(TreeCurve {
                        key,
                        deg,
                        leaf: 0,
                        val,
                    });
                }
                part
            })
            .collect();
        layer.clear();
        layer.extend(parts.into_iter().flatten());
        layer.par_sort_unstable_by_key(|t| t.key);
        log::debug!("degree {d}: {} curves", layer.len());
        // The leaves, from the prefixes of the curves, computed in parallel. The nodes are
        // numbered as they appear, in an order that does not depend on the threads, since the
        // sums go in their order.
        let mut prefixes = vec![0i64; layer.len() * depth];
        prefixes
            .par_chunks_mut(depth.max(1))
            .zip(layer.par_iter())
            .for_each_init(
                || vec![0; h11],
                |c, (prefix, t)| {
                    layout.unpack(t.key, c);
                    for (x, &r) in prefix.iter_mut().zip(tree) {
                        *x = super::super::dot(c, &rows[r]);
                    }
                },
            );
        for (i, t) in layer.iter_mut().enumerate() {
            let prefix = &prefixes[i * depth..(i + 1) * depth];
            let leaf = node_of(prefix, &mut nodes, &mut index, marker, max_deg);
            t.leaf = u32::try_from(leaf).expect("fewer than 2^32 nodes");
        }

        // Build the exponentials of the curves along the other rows, as far as the window.
        push_exps(
            ring,
            layout,
            tree_rows,
            &ints,
            inv,
            &nodes,
            &mut workers,
            &layer,
            0,
            win_end - 1,
            (root_from, &sinks),
            threads,
            &mut active,
            &mut chain_powers,
        );
        if win_end <= max_deg {
            stored.reserve_exact(layer.len());
            stored.extend(layer.iter().copied());
        }
        // The curves themselves, in every node above them but the root.
        let mut c = vec![0; h11];
        for t in &layer {
            layout.unpack(t.key, &mut c);
            let hash = level.hash(&c);
            let mut n = t.leaf as usize;
            while n != 0 {
                let tab = &mut nodes[n].tabs[t.deg as usize];
                if tab.is_empty_mut() {
                    active[t.deg as usize].push(n);
                }
                tab.add_mut(ring, hash, t.val);
                n = nodes[n].parent;
            }
        }

        // The terms of the degrees of the layer are final: take them out of the nodes, but
        // those outside the lightcones, which only change classes outside them.
        let mut srcs: Vec<NodeTerms<W, R::Elem>> = Vec::new();
        for x in d..top {
            let mut list = core::mem::take(&mut active[x as usize]);
            list.retain(|&n| n != 0);
            list.sort_unstable();
            list.dedup();
            let (nodes, keys) = (&nodes, &keys);
            srcs.par_extend(list.into_par_iter().filter_map(|n| {
                let mut t = nodes[n].tabs[x as usize].lock();
                // Every term of a power but the first has degree at least delta.
                if x + delta > max_deg {
                    t.release();
                    return None;
                }
                let mut c = vec![0; h11];
                let s: Vec<(W, R::Elem)> = t
                    .iter()
                    .filter(|&(h, f)| !ring.is_zero(f) && in_lightcone(keys.key(h, x), &mut c))
                    .collect();
                t.release();
                (nodes[n].m != 0 && !s.is_empty()).then_some((n, x, s))
            }));
        }
        // The powers they need, as far as the lowest degree of their terms needs them.
        let mut need: Vec<(usize, i64, u32)> = srcs
            .iter()
            .map(|&(n, x, _)| (nodes[n].depth - 1, nodes[n].m, max_deg - x))
            .filter(|&(j, m, _)| !powers.contains_key(&(j, m)))
            .collect();
        need.sort_unstable_by_key(|&(j, m, top)| (j, m, core::cmp::Reverse(top)));
        need.dedup_by_key(|&mut (j, m, _)| (j, m));
        let computed: Vec<(PowerKey, Power<W, R::Elem>)> = need
            .into_par_iter()
            .with_max_len(1)
            .map(|(j, m, top)| ((j, m), power(j, m, top)))
            .collect();
        powers.extend(computed);
        // The products into the parents, as tasks by target table, the largest first.
        let mut tasks: Vec<Task> = Vec::new();
        for (si, (n, x, _)) in srcs.iter().enumerate() {
            let pw = &powers[&(nodes[*n].depth - 1, nodes[*n].m)];
            for &(g, j0, j1) in &pw.groups {
                if g > max_deg - x {
                    break;
                }
                tasks.push(((nodes[*n].parent, x + g), si, j0, j1));
            }
        }
        tasks.sort_by_key(|t| t.0);
        let mut by_target: Vec<(usize, &[Task])> = tasks
            .chunk_by(|a, b| a.0 == b.0)
            .map(|g| {
                let cost = g
                    .iter()
                    .map(|&(_, si, j0, j1)| srcs[si].2.len() * (j1 - j0))
                    .sum();
                (cost, g)
            })
            .collect();
        by_target.sort_by_key(|&(cost, _)| core::cmp::Reverse(cost));
        // Unless the ring is exact, the products into the sinks go in order, in pieces of a
        // range of the terms of a source each, after the others.
        let mut to_sinks: Vec<(u32, usize, Range<usize>, usize, usize)> = Vec::new();
        if !R::EXACT {
            let mut sink_tasks: Vec<&[Task]> = Vec::new();
            by_target.retain(|&(_, g)| {
                let y = g[0].0 .1;
                if y >= root_from {
                    sink_tasks.push(g);
                }
                y < root_from
            });
            sink_tasks.sort_by_key(|g| g[0].0);
            for &(t, si, j0, j1) in sink_tasks.into_iter().flatten() {
                let n = srcs[si].2.len();
                let step = (SINK_PIECE / (j1 - j0).max(1)).max(1);
                let mut a = 0;
                while a < n {
                    let b = (a + step).min(n);
                    to_sinks.push((t.1, si, a..b, j0, j1));
                    a = b;
                }
            }
        }
        // A product into a table in parts goes in pieces of its sources, which the threads
        // add to the parts through buffers; one into a table of one part is a single task.
        let filled: Vec<(usize, u32)> = {
            let (nodes, powers, srcs, sinks, workers) = (&nodes, &powers, &srcs, &sinks, &workers);
            let parts_of = |p: usize, y: u32| -> &Sink<W, R::Elem> {
                if y >= root_from {
                    &sinks[(y - root_from) as usize]
                } else {
                    &nodes[p].tabs[y as usize].0
                }
            };
            let total: usize = by_target.iter().map(|t| t.0).sum();
            let piece = (total / (PIECES_PER_THREAD * threads)).max(PIECE_MIN_PAIRS);
            let mut items: Vec<Item<'_>> = Vec::new();
            for &(cost, g) in &by_target {
                let (p, y) = g[0].0;
                if parts_of(p, y).len() == 1 {
                    items.push((cost, g, None));
                    continue;
                }
                for (k, &(_, si, j0, j1)) in g.iter().enumerate() {
                    let (n, w) = (srcs[si].2.len(), (j1 - j0).max(1));
                    let per = (piece / w).max(1);
                    let mut a = 0;
                    while a < n {
                        let b = (a + per).min(n);
                        items.push((w * (b - a), g, Some((k, a..b))));
                        a = b;
                    }
                }
            }
            items.sort_by_key(|&(cost, ..)| core::cmp::Reverse(cost));
            // One item per task: the costliest come first, and a contiguous run of them on one
            // thread would leave the others idle.
            items
                .into_par_iter()
                .with_max_len(1)
                .filter_map(|(_, g, piece)| {
                    let (p, y) = g[0].0;
                    let parts = parts_of(p, y);
                    let Some((k, range)) = piece else {
                        let mut t = parts[0].lock().unwrap();
                        let was_empty = t.is_empty();
                        for &(_, si, j0, j1) in g {
                            let (n, _, s) = &srcs[si];
                            let pw = &powers[&(nodes[*n].depth - 1, nodes[*n].m)];
                            product(ring, s, &pw.hashes[j0..j1], &pw.vals[j0..j1], &mut t);
                        }
                        return (y < root_from && was_empty && !t.is_empty()).then_some((p, y));
                    };
                    let (_, si, j0, j1) = g[k];
                    let (n, _, s) = &srcs[si];
                    let pw = &powers[&(nodes[*n].depth - 1, nodes[*n].m)];
                    let (hs, vs) = (&pw.hashes[j0..j1], &pw.vals[j0..j1]);
                    let w = rayon::current_thread_index().unwrap_or(0);
                    let mut worker = workers[w].lock().unwrap();
                    let bufs = &mut worker.bufs;
                    if bufs.len() < parts.len() {
                        bufs.resize_with(parts.len(), Vec::new);
                    }
                    let flush = flush_at(parts.len());
                    for &(hb, fb) in &s[range] {
                        for (&hu, &lu) in hs.iter().zip(vs) {
                            sink_push(ring, parts, bufs, flush, hb.wadd(hu), ring.mul(lu, fb));
                        }
                    }
                    sink_flush(ring, parts, bufs);
                    (y < root_from).then_some((p, y))
                })
                .collect()
        };
        for (n, y) in filled {
            active[y as usize].push(n);
        }
        if !to_sinks.is_empty() {
            let parts = sinks[0].len();
            sink_in_order(
                ring,
                &sinks,
                to_sinks.len(),
                |i| to_sinks[i].2.len() * (to_sinks[i].4 - to_sinks[i].3),
                |i, bufs| {
                    let (y, si, ref range, j0, j1) = to_sinks[i];
                    let (n, _, s) = &srcs[si];
                    let pw = &powers[&(nodes[*n].depth - 1, nodes[*n].m)];
                    let (hs, vs) = (&pw.hashes[j0..j1], &pw.vals[j0..j1]);
                    let bufs = &mut bufs[(y - root_from) as usize * parts..][..parts];
                    for &(hb, fb) in &s[range.clone()] {
                        for (&hu, &lu) in hs.iter().zip(vs) {
                            let h = hb.wadd(hu);
                            bufs[part_of(h, parts)].push((h, ring.mul(lu, fb)));
                        }
                    }
                },
            );
        }
        evict(&mut shards, top, false, 1, out);
        d = top;
    }
    evict(&mut shards, u32::MAX, true, 1, out);
    Ok(())
}

/// The parts of the tables of the root, per thread.
const TAB_PARTS: usize = 1;

/// About how many pieces per thread the products into tables in parts are split into, at
/// least [`PIECE_MIN_PAIRS`] pairs each.
const PIECES_PER_THREAD: usize = 8;

/// The fewest pairs of a piece of a product into a table in parts.
const PIECE_MIN_PAIRS: usize = 1 << 16;

/// The most entries of a table in a piece of what the root and its children emit, when the
/// terms are subtracted in order.
const EMIT_PIECE: usize = 1 << 14;

/// About the most entries of the pieces of a batch of what the root and its children emit,
/// whose terms are kept until they are subtracted, when that is in order.
const EMIT_BATCH: usize = 1 << 20;

/// Subtracts the terms in the buffers of the workers from the shards, and empties them; in
/// order of their sources unless the ring is exact.
fn fold_outs<R: Ring, K: Key, W: LevelWord>(
    ring: &R,
    workers: &mut [Worker<K, W, R::Elem>],
    shards: &mut [Mutex<Shard<K, R::Elem>>],
) {
    let mut outs: Vec<Vec<&mut OutBuf<K, R::Elem>>> =
        (0..shards.len()).map(|_| Vec::new()).collect();
    for worker in workers.iter_mut() {
        for (s, o) in worker.get_mut().unwrap().out.iter_mut().enumerate() {
            outs[s].push(o);
        }
    }
    shards
        .par_iter_mut()
        .zip(outs)
        .for_each(|(shard, mut outs)| {
            let shard = shard.get_mut().unwrap();
            if R::EXACT {
                for o in outs {
                    shard.fold(ring, o);
                }
            } else {
                shard.fold_ordered(ring, &mut outs);
            }
        });
}

/// Builds the exponentials of `curves` along the rows that are not in the tree, up to degree
/// `hi`, and adds $n_C\, z^C$ times their terms of degree `lo` to `hi` to the leaves of the
/// curves, recording in `active` the tables that had no terms. An exact ring adds the terms
/// of each curve right away; otherwise they are kept, and each leaf takes those of its curves
/// in their order.
#[allow(clippy::too_many_arguments)]
fn push_exps<R: Ring, L: KeyLayout, W: LevelWord>(
    ring: &R,
    layout: &L,
    tree_rows: &TreeRows<L::Key, W, R::Elem>,
    ints: &[R::Elem],
    inv: &[R::Elem],
    nodes: &[Node<W, R::Elem>],
    workers: &mut [Worker<L::Key, W, R::Elem>],
    curves: &[TreeCurve<L::Key, R::Elem>],
    lo: u32,
    hi: u32,
    sinks: (u32, &[Sink<W, R::Elem>]),
    threads: usize,
    active: &mut [Vec<usize>],
    powers: &mut ChainPowers<W, R::Elem>,
) {
    if let Some(chain) = &tree_rows.chain {
        chain_powers(
            ring,
            layout,
            chain,
            &tree_rows.rest_rows,
            curves,
            hi,
            ints,
            inv,
            powers,
        );
    }
    let powers = &*powers;
    if R::EXACT {
        push_group(
            ring, layout, tree_rows, ints, inv, nodes, workers, curves, lo, hi, sinks, threads,
            active, powers,
        );
        release_terms(workers);
        return;
    }
    // The terms that are kept until they are added in order are kept a group of curves at a
    // time, of about KEEP_TERMS terms by the terms per curve of the last group, at most twice
    // its curves and GROUP_CURVES. Each leaf takes the terms of its curves in their order
    // whatever the groups, so they only bound the memory.
    let (mut start, mut size) = (0, threads.max(1));
    while start < curves.len() {
        let end = (start + size).min(curves.len());
        let kept = push_group(
            ring,
            layout,
            tree_rows,
            ints,
            inv,
            nodes,
            workers,
            &curves[start..end],
            lo,
            hi,
            sinks,
            threads,
            active,
            powers,
        );
        let n = end - start;
        size = (KEEP_TERMS * n / kept.max(1))
            .min(2 * n)
            .min(GROUP_CURVES)
            .max(threads.max(1));
        start = end;
    }
    release_terms(workers);
}

/// Gives back the space of the workers' terms after a layer, about a million terms in all,
/// more with few curves of many, which would otherwise stay through the emission.
fn release_terms<K, W: LevelWord, E>(workers: &mut [Worker<K, W, E>]) {
    for worker in workers {
        worker.get_mut().unwrap().terms = Vec::new();
    }
}

/// About the most terms the curves of a group of [`push_exps`] keep until the leaves take
/// them, when their sums must be taken in order.
const KEEP_TERMS: usize = 1 << 20;

/// [`push_exps`] for one group of curves, which returns the number of terms they kept.
#[allow(clippy::too_many_arguments)]
fn push_group<R: Ring, L: KeyLayout, W: LevelWord>(
    ring: &R,
    layout: &L,
    tree_rows: &TreeRows<L::Key, W, R::Elem>,
    ints: &[R::Elem],
    inv: &[R::Elem],
    nodes: &[Node<W, R::Elem>],
    workers: &mut [Worker<L::Key, W, R::Elem>],
    curves: &[TreeCurve<L::Key, R::Elem>],
    lo: u32,
    hi: u32,
    sinks: (u32, &[Sink<W, R::Elem>]),
    threads: usize,
    active: &mut [Vec<usize>],
    powers: &ChainPowers<W, R::Elem>,
) -> usize {
    let apply = |i: usize| {
        let t = &curves[i];
        if t.deg >= hi {
            return;
        }
        let w = rayon::current_thread_index().unwrap_or(0);
        let mut worker = workers[w].lock().unwrap();
        let TreeWorker {
            ws,
            curve,
            terms,
            curves: kept,
            filled,
            bufs,
            mixed,
            ..
        } = &mut *worker;
        layout.unpack(t.key, curve);
        let hash = tree_rows.level.hash(curve);
        let start = terms.len();
        let emit = |h: W, e: u32, f: R::Elem| {
            if t.deg + e >= lo {
                terms.push((hash.wadd(h), t.deg + e, ring.mul(t.val, f)));
            }
        };
        match &tree_rows.chain {
            Some(chain) => chain_exp(
                ring,
                chain,
                &tree_rows.rest_rows,
                ws,
                powers,
                mixed,
                curve,
                ints,
                inv,
                hi - t.deg,
                emit,
            ),
            None => ws.exp(
                ring,
                curve,
                &tree_rows.rest_beta,
                &tree_rows.rest_hashes,
                Some(&tree_rows.rest_rows),
                ints,
                inv,
                hi - t.deg,
                emit,
            ),
        }
        if R::EXACT {
            add_terms(
                ring,
                nodes,
                t.leaf as usize,
                &terms[start..],
                filled,
                sinks,
                bufs,
            );
            terms.truncate(start);
        } else {
            kept.push((i, start, terms.len()));
        }
    };
    {
        if threads == 1 {
            (0..curves.len()).for_each(apply);
        } else {
            (0..curves.len()).into_par_iter().for_each(apply);
        }
    }
    if !R::EXACT {
        let mut kept: Vec<(usize, usize, usize, usize)> = Vec::new();
        for (w, worker) in workers.iter_mut().enumerate() {
            let worker = worker.get_mut().unwrap();
            kept.extend(worker.curves.drain(..).map(|(i, s, e)| (i, w, s, e)));
        }
        kept.sort_unstable_by_key(|&(i, ..)| (curves[i].leaf, i));
        // Only read now, so shared without the locks.
        let terms: Vec<&[(W, u32, R::Elem)]> = workers
            .iter_mut()
            .map(|w| w.get_mut().unwrap().terms.as_slice())
            .collect();
        let filled: Vec<(usize, u32)> = kept
            .chunk_by(|a, b| curves[a.0].leaf == curves[b.0].leaf)
            .collect::<Vec<_>>()
            .into_par_iter()
            .flat_map_iter(|g| {
                let leaf = curves[g[0].0].leaf as usize;
                let mut filled = Vec::new();
                for &(_, w, s, e) in g {
                    // The terms of the sinks are added below, in order.
                    let terms = &terms[w][s..e];
                    let n = terms.partition_point(|t| t.1 < sinks.0);
                    let mut bufs = Vec::new();
                    add_terms(
                        ring,
                        nodes,
                        leaf,
                        &terms[..n],
                        &mut filled,
                        sinks,
                        &mut bufs,
                    );
                }
                filled
            })
            .collect();
        for (n, x) in filled {
            active[x as usize].push(n);
        }
        // The terms of the sinks, in the order of the curves, in pieces of consecutive curves.
        let (root_from, sink_tabs) = sinks;
        if !sink_tabs.is_empty() {
            kept.sort_unstable_by_key(|&(i, ..)| i);
            let sunk = |&(_, w, s, e): &(usize, usize, usize, usize)| {
                let t = &terms[w][s..e];
                &t[t.partition_point(|t| t.1 < root_from)..]
            };
            let mut pieces: Vec<Range<usize>> = Vec::new();
            let (mut a, mut size) = (0, 0);
            for (b, k) in kept.iter().enumerate() {
                size += sunk(k).len();
                if size >= SINK_PIECE {
                    pieces.push(a..b + 1);
                    (a, size) = (b + 1, 0);
                }
            }
            if a < kept.len() {
                pieces.push(a..kept.len());
            }
            let parts = sink_tabs[0].len();
            sink_in_order(
                ring,
                sink_tabs,
                pieces.len(),
                |i| kept[pieces[i].clone()].iter().map(|k| sunk(k).len()).sum(),
                |i, bufs| {
                    for k in &kept[pieces[i].clone()] {
                        for &(h, x, f) in sunk(k) {
                            let j = (x - root_from) as usize * parts + part_of(h, parts);
                            bufs[j].push((h, f));
                        }
                    }
                },
            );
        }
    }
    let mut kept = 0;
    for worker in workers.iter_mut() {
        let worker = worker.get_mut().unwrap();
        kept += worker.terms.len();
        worker.terms.clear();
        for (n, x) in worker.filled.drain(..) {
            active[x as usize].push(n);
        }
    }
    kept
}

/// Adds `terms`, as hashes, degrees and values in order of degree, to the tables of `node`,
/// whose index is `n`, and records in `filled` the tables that had no terms before.
fn add_terms<R: Ring, W: LevelWord>(
    ring: &R,
    nodes: &[Node<W, R::Elem>],
    n: usize,
    terms: &[(W, u32, R::Elem)],
    filled: &mut Vec<(usize, u32)>,
    (root_from, sinks): (u32, &[Sink<W, R::Elem>]),
    bufs: &mut Vec<Vec<(W, R::Elem)>>,
) {
    for run in terms.chunk_by(|a, b| a.1 == b.1) {
        let x = run[0].1;
        if x >= root_from {
            let sink = &sinks[(x - root_from) as usize];
            sink_add(ring, sink, run.iter().map(|&(h, _, f)| (h, f)), bufs);
            continue;
        }
        if nodes[n].tabs[x as usize].add(ring, run.iter().map(|&(h, _, f)| (h, f))) {
            filled.push((n, x));
        }
    }
}
