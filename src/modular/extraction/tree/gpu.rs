//! The extraction along the tree on a GPU (feature `gpu`, [`Tuning::gpu`]): a port of cgv's
//! `tree_extract` (`gtree.cuh`, from cgv PR #102), with the kernels in rust-gpu
//! (`gpu-kernels/`) and the host on Vulkan ([`crate::gpu`]).
//!
//! It computes what [`tree_with`](super::tree_with) does, but one degree at a time and with
//! the leaves as cgv builds them. The terms live in one hash table per degree, keyed by the
//! node and the level hash of the class, as raw sums modulo the primes; the root's starts as
//! $-I$. At each degree $e$:
//!
//! - A: the nodes' terms of degree $e$ are added to every ancestor, the root included, whose
//!   terms are then $-n_C$ for the curves $C$ of degree $e$ (B), which go to the output;
//! - C: the host finds each curve's exponents on the rows, the nodes of its prefix on the tree
//!   rows (created as needed) and the powers $E_r^m$ that it needs, computed on the CPU by
//!   [`row_power`] up to the degree they are needed to; each curve's $n_C$ is added to its
//!   nodes, and its leaf, the product of the powers of the other rows, is built in scratch
//!   tables by batches of curves, one row at a time (the rows of the fewest terms first), its
//!   terms above degree $e$ going to the curve's deepest node;
//! - D: every node's terms of degree $e$ are multiplied by the terms of positive degree of its
//!   power into its parent's tables of the degrees above. The top degree is a sink: its terms
//!   go to the root directly.
//!
//! A table at its load limit sends inserts to an overflow buffer, which the host empties after
//! each submit by growing the tables and inserting them again. Every kernel reads its counts
//! from device memory, so a submit holds whole phases, and the host only waits where it has
//! to decide something: twice per degree, once per batch of leaves and per chunk of products
//! (as many as the overflow buffer can take). The output is identical to the CPU's.

use super::*;
use crate::gpu::{abi::*, Gpu, Mem, Phase};
use rustc_hash::FxHashMap;
use std::time::Instant;

/// The most workgroups of a dispatch; the kernels loop over the items with the grid's stride.
const MAXG: u64 = 8192;

/// The largest capacity of the scratch tables of the leaves; their load limit also stays
/// within the overflow buffer (see `Ext::s_max`), so that the terms one batch emits always fit.
const S_MAX: u64 = 1 << 22;

/// The most curves per batch of leaves.
const CB_MAX: u64 = 1 << 16;

/// Bytes per table entry.
fn ent_bytes(nl: usize) -> u64 {
    if nl > 3 {
        core::mem::size_of::<TEnt4>() as u64
    } else {
        core::mem::size_of::<TEnt>() as u64
    }
}

/// Why the GPU stopped: interrupted, or failed, in which case the CPU takes over.
enum Stop {
    Interrupted,
    Failed(String),
}

impl From<String> for Stop {
    fn from(s: String) -> Self {
        Stop::Failed(s)
    }
}

type Res<T> = Result<T, Stop>;

fn bytes<T: Copy>(v: &[T]) -> &[u8] {
    unsafe { core::slice::from_raw_parts(v.as_ptr() as *const u8, core::mem::size_of_val(v)) }
}

fn groups(n: u64) -> u32 {
    n.div_ceil(WG as u64).clamp(1, MAXG) as u32
}

/// [`extract_tree`] on the GPU, handing `out` the same terms. `Err` says why it did not run,
/// before anything went to `out`, and the caller then extracts on the CPU.
#[allow(clippy::too_many_arguments)]
pub(super) fn extract<R: Ring, L: KeyLayout, W: LevelWord>(
    ring: &R,
    layout: &L,
    level: &LevelLayout<W>,
    beta: &SparsePoly<L::Key, R::Elem>,
    rows: &[Vec<i32>],
    inst: &SparsePoly<L::Key, R::Elem>,
    inv: &[R::Elem],
    max_deg: u32,
    tuning: &Tuning,
    out: Out<'_, L::Key, R::Elem>,
) -> Result<Result<(), Error>, String> {
    let primes = ring.gpu_primes().ok_or("not a ring of residues")?;
    if !(1..=4).contains(&primes.len()) {
        return Err(format!(
            "{} primes per pass, at most 4 on the GPU",
            primes.len()
        ));
    }
    if W::default().to_u128().is_none() {
        return Err("level hashes wider than 128 bits".into());
    }
    if max_deg > MAX_D {
        return Err(format!("degree {max_deg}, at most {MAX_D} on the GPU"));
    }
    let mut guard = crate::gpu::get()?;
    let gpu = guard.as_mut().map_err(|e| e.clone())?;
    let start = Instant::now();
    gpu.reset_profile();
    let pw = Rows::new(ring, layout, level, beta, rows, inv, max_deg, tuning);
    let t_rows = start.elapsed().as_secs_f64();
    let mut x = Ext::new(ring, layout, level, inst, &pw, &primes, gpu);
    // The terms of the output are sorted into series on a thread of their own, while the
    // GPU goes on.
    let (r, host) = std::thread::scope(|s| {
        let (tx, rx) = std::sync::mpsc::channel::<(u32, Vec<(L::Key, R::Elem)>)>();
        let sorter = s.spawn(move || {
            let mut parts = Vec::new();
            for (e, mut terms) in rx {
                terms.sort_unstable_by_key(|t| t.0);
                let mut part = SparsePoly::new(1);
                for (key, v) in &terms {
                    part.push(*key, e, &[*v]);
                }
                parts.push(part);
            }
            parts
        });
        let r = x.run(tx);
        let parts = sorter.join().expect("the sorting thread panicked");
        (r.map(|(low, high)| (low, parts, high)), x.host)
    });
    let t_run = start.elapsed().as_secs_f64();
    gpu.release();
    log::debug!(
        "gpu: rows {t_rows:.3}s, run {:.3}s, release {:.3}s",
        t_run - t_rows,
        start.elapsed().as_secs_f64() - t_run
    );
    match r {
        Ok((low, parts, high)) => {
            log::info!(
                "gpu extraction in {:.2}s; host: curves {:.2}s, powers {:.2}s; leaf sources {:.3e}, products {:.3e}; {}",
                start.elapsed().as_secs_f64(),
                host.0,
                host.1,
                (gpu.g[G_SUMN] as u64 | (gpu.g[G_SUMNHI] as u64) << 32) as f64,
                (gpu.g[G_SUMWLO] as u64 | (gpu.g[G_SUMWHI] as u64) << 32) as f64,
                gpu.profile()
            );
            #[cfg(test)]
            RUNS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            out(low);
            for p in parts {
                out(p);
            }
            out(high);
            Ok(Ok(()))
        }
        Err(Stop::Interrupted) => Ok(Err(Error::Interrupted)),
        Err(Stop::Failed(why)) => Err(why),
    }
}

/// The state of one extraction.
struct Ext<'a, R: Ring, L: KeyLayout, W: LevelWord> {
    ring: &'a R,
    layout: &'a L,
    level: &'a LevelLayout<W>,
    keys: OffsetKeys<W, L::Key>,
    inst: &'a SparsePoly<L::Key, R::Elem>,
    pw: &'a Rows<'a, R, L, W>,
    g: &'a mut Gpu,
    nl: usize,
    d: u32,
    /// The capacity and load limit of each table, and whether the device's copy is stale.
    tinfo: Vec<TabInfo>,
    tinfo_dirty: bool,
    /// The powers by row (index into `rs`) and exponent, and the terms of the pool.
    powers: FxHashMap<(u32, i64), u32>,
    pterms: u64,
    /// The powers of the rows outside the tree, by row and exponent: the lowest exponent
    /// covered and the indices.
    dense: Vec<(i64, Vec<u32>)>,
    /// The nodes by parent, row and exponent; node 0 is the root.
    nodes: FxHashMap<(u32, u32, i64), u32>,
    npar: Vec<u32>,
    npi: Vec<u32>,
    nup: usize,
    /// The capacity of the curve arrays.
    ncap: u64,
    /// The capacity of the scratch tables, their epoch, the batch size.
    s_cap: u64,
    epoch: u32,
    cb: u64,
    /// The capacity of the overflow buffer, and the largest one of the scratch tables, which
    /// fit the device's buffers.
    ovcap: u64,
    s_max: u64,
    /// The capacity of the table of the powers being computed.
    p_cap: u64,
    /// The lowest degree of the terms of each power (after the rows) of the pool.
    pmin: Vec<u32>,
    t0: Instant,
    /// Host seconds: the curves, the powers.
    host: (f64, f64),
    /// The constants of the kernels (see [`C_LEN`]).
    consts: Vec<u64>,
}

impl<'a, R: Ring, L: KeyLayout, W: LevelWord> Ext<'a, R, L, W> {
    fn new(
        ring: &'a R,
        layout: &'a L,
        level: &'a LevelLayout<W>,
        inst: &'a SparsePoly<L::Key, R::Elem>,
        pw: &'a Rows<'a, R, L, W>,
        primes: &[(u64, u64)],
        g: &'a mut Gpu,
    ) -> Self {
        let h11 = layout.dim();
        let units: Vec<L::Key> = (0..h11)
            .map(|t| {
                let mut e = vec![0; h11];
                e[t] = 1;
                layout.try_pack(&e).unwrap_or_default()
            })
            .collect();
        let keys = level.offset_keys(&units);
        let nl = primes.len();
        let mut cv = vec![0u64; C_LEN];
        for (l, &(p, pinv)) in primes.iter().enumerate() {
            cv[C_P + l] = p;
            cv[C_PINV + l] = pinv;
            cv[C_R64 + l] = ((1u128 << 64) % p as u128) as u64;
        }
        cv[C_HIMASK] = if W::BITS <= 64 { 0 } else { u64::MAX };
        let ovcap = (OVCAP as u64).min(g.max_range / (OV_W as u64 * 8));
        cv[C_OVCAP] = ovcap;
        // A power of two whose load limit (3/4) fits the overflow buffer and whose entries fit
        // a buffer.
        let mut s_max = S_MAX;
        while s_max > 1 << 12 && (s_max * 3 / 4 > ovcap || s_max * ent_bytes(nl) > g.max_range) {
            s_max /= 2;
        }
        cv[C_INV..C_INV + pw.inv.len()].copy_from_slice(&pw.inv);
        Self {
            ring,
            layout,
            level,
            keys,
            inst,
            pw,
            g,
            nl,
            d: pw.d,
            tinfo: vec![TabInfo::default(); MAXT as usize],
            tinfo_dirty: true,
            powers: FxHashMap::default(),
            pterms: 0,
            nodes: FxHashMap::default(),
            dense: vec![(0, Vec::new()); pw.rs.len()],
            npar: vec![0],
            npi: vec![NONE],
            nup: 0,
            ncap: 0,
            s_cap: s_max,
            epoch: 0,
            cb: CB_MAX,
            p_cap: 1 << 20,
            ovcap,
            s_max,
            pmin: Vec::new(),
            t0: Instant::now(),
            host: (0.0, 0.0),
            consts: cv,
        }
    }

    fn kname(&self, base: &str) -> String {
        format!("{base}_{}", self.nl)
    }

    /// Records a dispatch, after the table infos if they changed.
    fn kernel(&mut self, name: &str, pc: Pc, n: u64, phase: Phase, sg32: bool) -> Res<()> {
        if self.tinfo_dirty {
            self.tinfo_dirty = false;
            let t = self.tinfo.clone();
            self.g.upload(B_TINFO, 0, bytes(&t))?;
        }
        let pc = Pc { d: self.d, ..pc };
        self.g.dispatch(name, &pc, groups(n), phase, sg32)?;
        Ok(())
    }

    /// Puts a new empty table of `cap` slots at `t` (zeroed by the next submit).
    fn alloc_tab(&mut self, t: u32, cap: u64) -> Res<()> {
        let ent = ent_bytes(self.nl);
        if cap * ent > self.g.max_range {
            return Err(Stop::Failed(format!(
                "a table of {cap} entries is beyond the device's buffers"
            )));
        }
        self.g.set_tab(t, None, None);
        let e = self.g.alloc(cap * ent, Mem::Device)?;
        let o = self.g.alloc(cap * 4, Mem::Device)?;
        self.g.set_tab(t, Some(e), Some(o));
        let lim =
            ((cap as f64 * if t >= T_SA { 0.75 } else { 0.85 }) as u64).min(0xFFFF_FFF0) as u32;
        self.tinfo[t as usize] = TabInfo { cap, lim, pad: 0 };
        self.tinfo_dirty = true;
        self.g.zero_tab(t);
        Ok(())
    }

    fn free_tab(&mut self, t: u32) {
        self.g.set_tab(t, None, None);
        self.tinfo[t as usize] = TabInfo::default();
        self.tinfo_dirty = true;
    }

    /// Grows table t, which holds about `need` entries, so that it is at most a third full.
    fn grow(&mut self, t: u32, need: u64) -> Res<()> {
        let old = self.tinfo[t as usize];
        let mut cap = old.cap.max(1 << 14);
        while (cap as f64) < 3.0 * need as f64 || cap == old.cap {
            cap = if cap >= 1 << 24 {
                cap + cap / 2
            } else {
                2 * cap
            };
        }
        let (e, o) = self.g.take_tab(t);
        self.g.set_tab(T_TMP, e, o);
        self.alloc_tab(t, cap)?;
        let pc = Pc {
            ts: T_TMP,
            ts2: t,
            w1: old.cap,
            ..Default::default()
        };
        let name = if self.nl > 3 {
            "k_rehash_4"
        } else {
            "k_rehash"
        };
        self.kernel(name, pc, old.cap, "rehash", false)?;
        self.g.submit()?;
        self.g.set_tab(T_TMP, None, None);
        if self.g.g[G_FATAL] != 0 {
            return Err(Stop::Failed(
                "a table did not take its entries again".into(),
            ));
        }
        Ok(())
    }

    /// Inserts the overflow again, growing the tables it is for, until there is none.
    fn drain(&mut self) -> Res<()> {
        loop {
            if self.g.g[G_FATAL] != 0 {
                return Err(Stop::Failed(format!("fatal error {}", self.g.g[G_FATAL])));
            }
            let n = self.g.g[G_OVN] as u64;
            if n == 0 {
                return Ok(());
            }
            let ovd: Vec<u32> = self.g.g[G_OVD..G_OVD + MAXT as usize].to_vec();
            for (x, &k) in ovd.iter().enumerate() {
                if k > 0 {
                    let need = self.g.cnt[x].min(self.tinfo[x].lim) as u64 + k as u64;
                    self.grow(x as u32, need)?;
                }
            }
            self.g.ensure(B_OVSRC, n * OV_W as u64 * 8)?;
            self.g.copy(B_OV, B_OVSRC, n * OV_W as u64 * 8);
            self.g.fill(B_G, (G_OVN * 4) as u64, 4, 0);
            self.g.fill(B_G, (G_OVD * 4) as u64, MAXT as u64 * 4, 0);
            let name = self.kname("k_reins");
            self.kernel(
                &name,
                Pc {
                    n: n as u32,
                    ..Default::default()
                },
                n,
                "reinsert",
                false,
            )?;
            self.g.submit()?;
        }
    }

    /// Makes room for `n` sources.
    fn ensure_src(&mut self, n: u64) -> Res<()> {
        let n = n.max(1024);
        let nl = self.nl as u64;
        self.g.ensure(B_SCNT, 8 * n)?;
        self.g.ensure(B_SINCL, 8 * n)?;
        self.g.ensure(B_SKEY, 16 * n)?;
        self.g.ensure(B_SPAR, 4 * n)?;
        self.g.ensure(B_SPI, 4 * n)?;
        self.g.ensure(B_SVAL, 8 * nl * n)?;
        self.g.ensure(B_BSUM, 8 * SCAN_WG as u64)?;
        Ok(())
    }

    /// Records the scan of the counts of the sources.
    fn scan(&mut self, phase: Phase) -> Res<()> {
        for pass in 0..3 {
            let pc = Pc {
                pass,
                d: self.d,
                ..Default::default()
            };
            let n = if pass == 1 { 1 } else { SCAN_WG };
            self.g.dispatch("k_scan", &pc, n, phase, false)?;
        }
        Ok(())
    }

    /// The extraction: the terms of the series of degree 0 and those above the maximum, which
    /// it leaves as they are, with those of the degrees between sent to `parts` as they are
    /// final.
    #[allow(clippy::type_complexity)]
    fn run(
        &mut self,
        parts: std::sync::mpsc::Sender<(u32, Vec<(L::Key, R::Elem)>)>,
    ) -> Res<(SparsePoly<L::Key, R::Elem>, SparsePoly<L::Key, R::Elem>)> {
        let d = self.d;
        let nl = self.nl;
        // The device's buffers that every run needs.
        self.g.ensure(B_OV, self.ovcap * OV_W as u64 * 8)?;
        self.g.ensure(B_NPAR, 4096)?;
        self.g.ensure(B_NPI, 4096)?;
        // The pool starts with the rows' series.
        let (pkey, pdeg, pval, pstart, pcum) = &self.pw.pool;
        self.g.ensure(B_PSTART, 4 * pstart.len() as u64 + 4096)?;
        self.g.ensure(B_PCUM, 4 * pcum.len() as u64 + 4096)?;
        self.g.ensure(B_PKEY, 8 * pkey.len() as u64 + 4096)?;
        self.g.ensure(B_PDEG, 4 * pdeg.len() as u64 + 4096)?;
        self.g.ensure(B_PVAL, 8 * pval.len() as u64 + 4096)?;
        self.g.ensure(B_BSUM, 8 * SCAN_WG as u64)?;
        self.g.upload(B_PSTART, 0, bytes(pstart))?;
        self.g.upload(B_PCUM, 0, bytes(pcum))?;
        self.g.upload(B_PKEY, 0, bytes(pkey))?;
        self.g.upload(B_PDEG, 0, bytes(pdeg))?;
        self.g.upload(B_PVAL, 0, bytes(pval))?;
        self.pterms = pdeg.len() as u64;
        let cv = self.consts.clone();
        self.g.upload(B_C, 0, bytes(&cv))?;
        self.g.fill(B_G, 0, (G_LEN * 4) as u64, 0);
        self.g.fill(B_CNT, 0, MAXT as u64 * 4, 0);

        // The tables, at twice the terms of the series of their degree.
        let mut n_deg = vec![0u64; d as usize + 1];
        let mut parts_low = SparsePoly::new(1);
        let mut parts_high = SparsePoly::new(1);
        for i in 0..self.inst.len() {
            let e = self.inst.degs()[i];
            if (1..=d).contains(&e) {
                n_deg[e as usize] += 1;
            } else if e == 0 {
                parts_low.push(self.inst.keys()[i], e, self.inst.values(i));
            } else {
                parts_high.push(self.inst.keys()[i], e, self.inst.values(i));
            }
        }
        for x in 1..=d {
            self.alloc_tab(x, (2 * n_deg[x as usize]).max(1 << 14).next_power_of_two())?;
        }
        // The curves of a degree are about the terms of the series of that degree: room for
        // a quarter more up front, since growing host memory can be slow.
        let most = n_deg.iter().copied().max().unwrap_or(0);
        self.ensure_curves(most + most / 4)?;
        self.g.submit()?;
        // The root starts at -I, inserted as overflow items, a buffer at a time.
        let h11 = self.layout.dim();
        let (layout, level, ring, inst) = (self.layout, self.level, self.ring, self.inst);
        let per = self.ovcap as usize;
        let mut i = 0;
        while i < inst.len() {
            let j = inst.len().min(i + per);
            let items: Vec<u64> = (i..j)
                .into_par_iter()
                .with_min_len(4096)
                .flat_map_iter(|t| {
                    let e = inst.degs()[t];
                    let mut item = [0u64; OV_W];
                    let keep = (1..=d).contains(&e);
                    if keep {
                        let mut c = vec![0; h11];
                        layout.unpack(inst.keys()[t], &mut c);
                        let h = level.hash(&c).to_u128().unwrap();
                        item[..3].copy_from_slice(&[h as u64, (h >> 64) as u64, (e as u64) << 32]);
                        ring.gpu_lanes(ring.neg(inst.values(t)[0]), &mut item[3..3 + nl]);
                    }
                    keep.then_some(item).into_iter().flatten()
                })
                .collect();
            i = j;
            let n = (items.len() / OV_W) as u64;
            if n > 0 {
                self.g.ensure(B_OVSRC, 8 * items.len() as u64)?;
                self.g.upload(B_OVSRC, 0, bytes(&items))?;
                let name = self.kname("k_reins");
                self.kernel(
                    &name,
                    Pc {
                        n: n as u32,
                        ..Default::default()
                    },
                    n,
                    "preload",
                    false,
                )?;
                self.g.submit()?;
                self.drain()?;
            }
        }

        log::debug!("gpu: preloaded at {:.3}s", self.t0.elapsed().as_secs_f64());
        for e in 1..=d {
            crate::interrupt::check(()).map_err(|_| Stop::Interrupted)?;
            let t_deg = Instant::now();
            if self.g.cnt[e as usize] == 0 {
                self.free_tab(e);
                continue;
            }
            // A: the nodes' terms up the tree.
            let n = self.g.cnt[e as usize].min(self.tinfo[e as usize].lim) as u64;
            self.ensure_src(n)?;
            self.g.fill(B_G, (G_NSNAP * 4) as u64, 8, 0);
            let name = self.kname("k_snap");
            self.kernel(
                &name,
                Pc {
                    e,
                    ..Default::default()
                },
                n,
                "snap",
                false,
            )?;
            let name = self.kname("k_prop");
            self.kernel(
                &name,
                Pc {
                    e,
                    ..Default::default()
                },
                n,
                "prop",
                false,
            )?;
            self.g.submit()?;
            self.drain()?;
            // B: the curves.
            let n = self.g.cnt[e as usize].min(self.tinfo[e as usize].lim) as u64;
            self.ensure_curves(n)?;
            self.g.fill(B_G, (G_NCUR * 4) as u64, 4, 0);
            let name = self.kname("k_root");
            self.kernel(
                &name,
                Pc {
                    e,
                    ..Default::default()
                },
                n,
                "root",
                false,
            )?;
            self.g.submit()?;
            let nc = self.g.g[G_NCUR] as usize;
            let th = Instant::now();
            let (terms, m) = self.curves(e, nc);
            self.host.0 += th.elapsed().as_secs_f64();
            let _ = parts.send((e, terms));
            if e == d {
                self.free_tab(e);
                break;
            }
            // C: the nodes and the leaves.
            let (w_leaves, batches) = if nc > 0 {
                self.apply(e, nc, &m)?
            } else {
                (0, 0)
            };
            drop(m);
            // D: the products along the tree.
            let n = self.g.cnt[e as usize].min(self.tinfo[e as usize].lim) as u64;
            self.ensure_src(n)?;
            self.g.fill(B_G, (G_NS * 4) as u64, 4, 0);
            let name = self.kname("k_tr_src");
            self.kernel(
                &name,
                Pc {
                    e,
                    ..Default::default()
                },
                n,
                "src",
                false,
            )?;
            self.scan("scan")?;
            self.g.submit()?;
            let w = self.g.g[G_WLO] as u64 | (self.g.g[G_WHI] as u64) << 32;
            let name = self.kname("k_tr_scatter");
            let mut w0 = 0;
            while w0 < w {
                let w1 = w.min(w0 + self.ovcap);
                let pc = Pc {
                    e,
                    w0,
                    w1,
                    ..Default::default()
                };
                self.kernel(&name, pc, w1 - w0, "scatter", false)?;
                self.g.submit()?;
                self.drain()?;
                w0 = w1;
            }
            self.free_tab(e);
            log::debug!(
                "gpu degree {e}: {nc} curves, {} nodes, {} powers ({} terms), {batches} leaf batches, {w_leaves} leaf products, {w} products, {:.3}s",
                self.npar.len(),
                self.powers.len(),
                self.pterms,
                t_deg.elapsed().as_secs_f64()
            );
        }
        Ok((parts_low, parts_high))
    }

    /// A new epoch for a scratch table; past 2^29 of them, the tables are zeroed and they
    /// start again.
    fn next_epoch(&mut self) -> u32 {
        self.epoch += 1;
        if self.epoch >= 1 << 29 {
            self.g.zero_tab(T_SA);
            self.g.zero_tab(T_SB);
            self.epoch = 1;
        }
        self.epoch
    }

    /// Makes room for `n` curves.
    fn ensure_curves(&mut self, n: u64) -> Res<()> {
        let n = n.max(1024);
        let nl = self.nl as u64;
        let nrow = (self.pw.rs.len() - self.pw.k).max(1) as u64;
        self.g.ensure(B_CKEY, 16 * n)?;
        self.g.ensure(B_CVAL, 8 * nl * n)?;
        self.g.ensure(B_CPAR, 4 * n)?;
        self.g.ensure_in(B_HOUT, 8 * (2 + nl) * n, Mem::Host)?;
        if n > self.ncap {
            self.ncap = n.next_power_of_two();
            self.g.ensure(B_CPI, 4 * nrow * self.ncap)?;
        }
        Ok(())
    }

    /// The `nc` curves of degree `e` from the host buffer: their terms of the output, sorted
    /// by key, and their exponents on the rows.
    #[allow(clippy::type_complexity)]
    fn curves(&self, e: u32, nc: usize) -> (Vec<(L::Key, R::Elem)>, Vec<i64>) {
        let nl = self.nl;
        let stride = 2 + nl;
        let raw = self.g.buf(B_HOUT).bytes();
        let words: &[u64] =
            unsafe { core::slice::from_raw_parts(raw.as_ptr() as *const u64, nc * stride) };
        let nt = self.pw.rs.len();
        let h11 = self.layout.dim();
        let mut terms: Vec<(L::Key, R::Elem)> = Vec::with_capacity(nc);
        let mut m = vec![0i64; nc * nt.max(1)];
        let (keys, layout, ring, rows, rs) = (
            &self.keys,
            self.layout,
            self.ring,
            self.pw.rows,
            &self.pw.rs,
        );
        words
            .par_chunks(stride)
            .zip(m.par_chunks_mut(nt.max(1)))
            .map_init(
                || vec![0; h11],
                |c, (w, mv)| {
                    let h = W::from_u128(w[0] as u128 | (w[1] as u128) << 64);
                    let key = keys.key(h, e);
                    layout.unpack(key, c);
                    for (x, &r) in mv.iter_mut().zip(rs) {
                        *x = super::super::super::dot(c, &rows[r]);
                    }
                    (key, ring.gpu_elem(&w[2..2 + nl]))
                },
            )
            .collect_into_vec(&mut terms);
        if nt == 0 {
            m.clear();
        }
        (terms, m)
    }

    /// C: the nodes and powers of the `nc` curves of degree `e`, whose exponents are `m`;
    /// their values in the nodes, and their leaves. Returns the products of the leaves and
    /// the batches.
    fn apply(&mut self, e: u32, nc: usize, m: &[i64]) -> Res<(u64, u64)> {
        let th = Instant::now();
        let (nt, k, d) = (self.pw.rs.len(), self.pw.k, self.d);
        let nrow = nt - k;
        let ncap = self.ncap as usize;
        // The nodes of the curves' prefixes, and the powers they need: those of the nodes
        // and of the curves' exponents on the other rows, indexed by row and exponent in
        // `dense` (row j covers the exponents from dense[j].0 on).
        let mut cpar = vec![0u32; nc];
        let mut need: Vec<(u32, i64)> = Vec::new();
        let first_node = self.npar.len();
        let first_pow = (nt + self.powers.len()) as u32;
        for (i, par_i) in cpar.iter_mut().enumerate() {
            let mv = &m[i * nt..(i + 1) * nt];
            let mut par = 0u32;
            for (j, &x) in mv.iter().enumerate().take(k) {
                if x == 0 {
                    continue;
                }
                let n = self.npar.len() as u32;
                let id = *self.nodes.entry((par, j as u32, x)).or_insert(n);
                if id == n {
                    self.npar.push(par);
                    let q = (nt + self.powers.len()) as u32;
                    let pi = *self.powers.entry((j as u32, x)).or_insert_with(|| {
                        need.push((j as u32, x));
                        q
                    });
                    self.npi.push(pi);
                }
                par = id;
            }
            *par_i = par;
        }
        // The exponents on the other rows: their range, then those without a power yet.
        let ranges: Vec<(i64, i64)> = (k..nt)
            .into_par_iter()
            .map(|j| {
                (0..nc).fold((i64::MAX, i64::MIN), |(lo, hi), i| {
                    let x = m[i * nt + j];
                    (lo.min(x), hi.max(x))
                })
            })
            .collect();
        for (r, &(lo, hi)) in ranges.iter().enumerate() {
            if lo > hi {
                continue;
            }
            let (dlo, dv) = &mut self.dense[k + r];
            if dv.is_empty() {
                *dlo = lo;
            }
            if lo < *dlo {
                let mut v = vec![NONE; (*dlo - lo) as usize];
                v.extend_from_slice(dv);
                *dv = v;
                *dlo = lo;
            }
            if hi - *dlo >= dv.len() as i64 {
                dv.resize((hi - *dlo + 1) as usize, NONE);
            }
        }
        let missing: Vec<Vec<i64>> = (k..nt)
            .into_par_iter()
            .map(|j| {
                let (dlo, dv) = &self.dense[j];
                let mut seen = vec![false; dv.len()];
                let mut miss = Vec::new();
                for i in 0..nc {
                    let x = m[i * nt + j];
                    let q = (x - dlo) as usize;
                    if x != 0 && dv[q] == NONE && !seen[q] {
                        seen[q] = true;
                        miss.push(x);
                    }
                }
                miss
            })
            .collect();
        for (r, miss) in missing.into_iter().enumerate() {
            let j = k + r;
            for x in miss {
                let q = (nt + self.powers.len()) as u32;
                let pi = *self.powers.entry((j as u32, x)).or_insert_with(|| {
                    need.push((j as u32, x));
                    q
                });
                let (dlo, dv) = &mut self.dense[j];
                dv[(x - *dlo) as usize] = pi;
            }
        }
        let mut cpi = vec![NONE; nrow * nc];
        if nc > 0 {
            cpi.par_chunks_mut(nc).enumerate().for_each(|(r, row)| {
                let (dlo, dv) = &self.dense[k + r];
                for (i, y) in row.iter_mut().enumerate() {
                    let x = m[i * nt + k + r];
                    if x != 0 {
                        *y = dv[(x - dlo) as usize];
                    }
                }
            });
        }
        self.host.0 += th.elapsed().as_secs_f64();
        // The powers, up to degree d - e, on the GPU, then into the pool.
        let tp = Instant::now();
        let nl = self.nl;
        let np = need.len();
        let top = d - e;
        if np > 0 {
            let prow: Vec<u32> = need.iter().map(|&(j, _)| j).collect();
            let mut pmm = vec![0u64; nl * np];
            for (i, &(_, m)) in need.iter().enumerate() {
                self.ring
                    .gpu_lanes(self.ring.int(m), &mut pmm[i * nl..(i + 1) * nl]);
            }
            let nh = np * (top as usize + 1);
            self.g.ensure(B_PROW, 4 * np as u64)?;
            self.g.ensure(B_PMM, 8 * (nl * np) as u64)?;
            self.g.ensure(B_HIST, 4 * nh as u64)?;
            self.g.ensure_in(B_HOUT, 4 * nh as u64, Mem::Host)?;
            loop {
                if self.tinfo[T_P as usize].cap != self.p_cap {
                    self.alloc_tab(T_P, self.p_cap)?;
                } else {
                    self.g.zero_tab(T_P);
                }
                self.ensure_src(self.tinfo[T_P as usize].lim as u64)?;
                self.g.upload(B_PROW, 0, bytes(&prow))?;
                self.g.upload(B_PMM, 0, bytes(&pmm))?;
                self.g.fill(B_G, (G_SFLAG * 4) as u64, 4, 0);
                let base = Pc {
                    n: np as u32,
                    c1: top,
                    ts2: T_P,
                    ..Default::default()
                };
                let lim = self.tinfo[T_P as usize].lim as u64;
                let name = self.kname("k_pw_init");
                self.kernel(&name, base, np as u64, "powers", false)?;
                for y in 0..=top {
                    let name = self.kname("k_pw_level");
                    self.kernel(&name, Pc { e: y, ..base }, lim, "powers", false)?;
                    if y < top {
                        self.scan("powers")?;
                        let name = self.kname("k_ch_scatter");
                        self.kernel(&name, base, MAXG * WG as u64, "powers", false)?;
                    }
                }
                self.g.fill(B_HIST, 0, 4 * nh as u64, 0);
                let name = self.kname("k_pw_hist");
                self.kernel(&name, base, lim, "powers", false)?;
                self.g.copy(B_HIST, B_HOUT, 4 * nh as u64);
                self.g.submit()?;
                if self.g.g[G_SFLAG] == 0 {
                    break;
                }
                self.p_cap *= 2;
            }
            // Where the terms of each power and degree go.
            let hist: Vec<u32> = self.g.buf(B_HOUT).bytes()[..4 * nh]
                .chunks_exact(4)
                .map(|b| u32::from_le_bytes(b.try_into().unwrap()))
                .collect();
            let mut cur = vec![0u32; nh];
            let mut pstart = Vec::with_capacity(np);
            let mut pcum = vec![0u32; np * (d as usize + 1)];
            let mut at = self.pterms;
            for i in 0..np {
                let lowest = (1..=top as usize).find(|&y| hist[i * (top as usize + 1) + y] > 0);
                self.pmin.push(lowest.map_or(u32::MAX, |y| y as u32));
                pstart.push(u32::try_from(at).map_err(|_| "too many power terms".to_string())?);
                let cum = &mut pcum[i * (d as usize + 1)..(i + 1) * (d as usize + 1)];
                for y in 1..=d as usize {
                    let c = if y <= top as usize {
                        hist[i * (top as usize + 1) + y]
                    } else {
                        0
                    };
                    if y <= top as usize {
                        cur[i * (top as usize + 1) + y] = at as u32;
                    }
                    at += c as u64;
                    cum[y] = cum[y - 1] + c;
                }
            }
            let nnew = at - self.pterms;
            let npool = (nt + self.powers.len()) as u64;
            self.g.ensure_keep(B_PKEY, 16 * at)?;
            self.g.ensure_keep(B_PDEG, 4 * at)?;
            self.g.ensure_keep(B_PVAL, 8 * nl as u64 * at)?;
            self.g.ensure_keep(B_PSTART, 4 * npool)?;
            self.g.ensure_keep(B_PCUM, 4 * npool * (d as u64 + 1))?;
            self.g.upload(B_HIST, 0, bytes(&cur))?;
            self.g
                .upload(B_PSTART, 4 * first_pow as u64, bytes(&pstart))?;
            self.g
                .upload(B_PCUM, 4 * first_pow as u64 * (d as u64 + 1), bytes(&pcum))?;
            self.pterms += nnew;
        }
        self.host.1 += tp.elapsed().as_secs_f64();
        // A curve's power on a row whose terms all lie above d - e has no products: leave it
        // out of the curve's leaf (cgv skips the step when no curve has products on it).
        if nc > 0 {
            let (pmin, top) = (&self.pmin, d - e);
            cpi.par_iter_mut().for_each(|y| {
                if *y != NONE && pmin[*y as usize - nt] > top {
                    *y = NONE;
                }
            });
        }
        // n_C in the nodes: room for them in the table of degree e first.
        let need_e =
            self.g.cnt[e as usize].min(self.tinfo[e as usize].lim) as u64 + (nc * k) as u64;
        if need_e as f64 > 0.8 * self.tinfo[e as usize].lim as f64 {
            self.grow(e, need_e)?;
        }
        let leaves = nrow > 0;
        if leaves {
            self.ensure_src(self.s_cap)?;
            if self.g.tab_buf(T_SA).is_none() {
                self.alloc_tab(T_SA, self.s_cap)?;
                self.alloc_tab(T_SB, self.s_cap)?;
            }
        }
        self.g.ensure_keep(B_NPAR, 4 * self.npar.len() as u64)?;
        self.g.ensure_keep(B_NPI, 4 * self.npar.len() as u64)?;
        if np > 0 {
            let name = self.kname("k_pw_put");
            self.kernel(
                &name,
                Pc {
                    c1: top,
                    ..Default::default()
                },
                self.tinfo[T_P as usize].lim as u64,
                "powers",
                false,
            )?;
        }
        let nn = self.npar.len();
        let from = first_node.min(self.nup);
        self.g
            .upload(B_NPAR, 4 * from as u64, bytes(&self.npar[from..nn]))?;
        self.g
            .upload(B_NPI, 4 * from as u64, bytes(&self.npi[from..nn]))?;
        self.nup = nn;
        self.g.upload(B_CPAR, 0, bytes(&cpar))?;
        for r in 0..nrow {
            self.g.upload(
                B_CPI,
                4 * (r * ncap) as u64,
                bytes(&cpi[r * nc..(r + 1) * nc]),
            )?;
        }
        if k > 0 {
            let name = self.kname("k_nodes");
            self.kernel(
                &name,
                Pc {
                    e,
                    n: nc as u32,
                    ..Default::default()
                },
                nc as u64,
                "nodes",
                false,
            )?;
        }
        if !leaves {
            self.g.submit()?;
            self.drain()?;
            return Ok((0, 0));
        }
        // The leaves, by batches of curves. Which rows each batch needs: prefix counts of the
        // curves with an exponent on each.
        let mut uses = vec![0u32; nrow * (nc + 1)];
        for r in 0..nrow {
            for i in 0..nc {
                uses[r * (nc + 1) + i + 1] =
                    uses[r * (nc + 1) + i] + (cpi[r * nc + i] != NONE) as u32;
            }
        }
        let (mut w_leaves, mut batches) = (0u64, 0u64);
        let mut c0 = 0usize;
        while c0 < nc {
            let c1 = nc.min(c0 + self.cb as usize);
            let any = (0..nrow).any(|r| uses[r * (nc + 1) + c1] > uses[r * (nc + 1) + c0]);
            if !any {
                c0 = c1;
                continue;
            }
            // A new epoch empties a scratch table (see [`TEnt`]).
            let ep = self.next_epoch();
            self.g.fill(B_CNT, 4 * T_SA as u64, 4, 0);
            self.g.fill(B_G, (G_SFLAG * 4) as u64, 4, 0);
            self.g.fill(B_G, (G_PEAK * 4) as u64, 4, 0);
            let base = Pc {
                e,
                c0: c0 as u32,
                c1: c1 as u32,
                ncap: ncap as u32,
                nrow: nrow as u32,
                ..Default::default()
            };
            let name = self.kname("k_ch_init");
            self.kernel(
                &name,
                Pc {
                    ts: T_SA,
                    ep,
                    ..base
                },
                (c1 - c0) as u64,
                "leaf init",
                false,
            )?;
            let (mut cur, mut oth) = (T_SA, T_SB);
            let lim = self.tinfo[T_SA as usize].lim as u64;
            for r in (0..nrow).rev() {
                if uses[r * (nc + 1) + c1] == uses[r * (nc + 1) + c0] {
                    continue;
                }
                let ep = self.next_epoch();
                let pc = Pc {
                    ts: cur,
                    ts2: oth,
                    r: r as u32,
                    ep,
                    ..base
                };
                let name = self.kname("k_ch_cnt");
                self.kernel(&name, pc, lim, "leaf cnt", false)?;
                self.scan("leaf scan")?;
                self.g.fill(B_CNT, 4 * oth as u64, 4, 0);
                let name = if self.nl > 3 {
                    "k_ch_copy_4"
                } else {
                    "k_ch_copy"
                };
                self.kernel(name, pc, lim, "leaf copy", true)?;
                let name = self.kname("k_ch_scatter");
                self.kernel(&name, pc, MAXG * WG as u64, "leaf scatter", true)?;
                core::mem::swap(&mut cur, &mut oth);
            }
            let name = self.kname("k_ch_emit");
            self.kernel(&name, Pc { ts: cur, ..base }, lim, "leaf emit", false)?;
            self.g.submit()?;
            if self.g.g[G_SFLAG] != 0 {
                // A table filled up: larger tables, or half the batch, and the batch again.
                if self.s_cap < self.s_max {
                    self.s_cap *= 2;
                    self.ensure_src(self.s_cap)?;
                    self.alloc_tab(T_SA, self.s_cap)?;
                    self.alloc_tab(T_SB, self.s_cap)?;
                    self.g.submit()?;
                } else if c1 - c0 > 1 {
                    self.cb = ((c1 - c0) / 2) as u64;
                } else {
                    return Err(Stop::Failed("the leaf of one curve does not fit".into()));
                }
                continue;
            }
            self.drain()?;
            batches += 1;
            // The next batch: as many curves as fill half of a table, at this one's peak.
            let peak = self.g.g[G_PEAK] as f64;
            if peak > 0.0 {
                let per = peak / (c1 - c0) as f64;
                self.cb = ((0.5 * lim as f64 / per) as u64).clamp(1, CB_MAX);
            }
            w_leaves += self.g.g[G_WLO] as u64 | (self.g.g[G_WHI] as u64) << 32;
            c0 = c1;
        }
        // What is still recorded (when every batch had nothing to do) goes now.
        if self.g.is_recording() {
            self.g.submit()?;
            self.drain()?;
        }
        Ok((w_leaves, batches))
    }
}

/// The pool's arrays: keys (two words each), degrees, values (in lanes), and per power its
/// start and its number of terms up to each degree.
type Pool = (Vec<u64>, Vec<u32>, Vec<u64>, Vec<u32>, Vec<u32>);

/// The rows with terms, those of the tree first, then the others by their number of terms,
/// most first, with their series in the layout of the pool, which they start: keys as two
/// words, degrees, and $\deg(u)\, \beta_u$ in lanes, in order of degree, and the number of
/// terms up to each degree.
struct Rows<'a, R: Ring, L: KeyLayout, W: LevelWord> {
    rows: &'a [Vec<i32>],
    rs: Vec<usize>,
    k: usize,
    d: u32,
    pool: Pool,
    /// The inverses of the integers up to the maximum degree, three lanes each.
    inv: Vec<u64>,
    marker: core::marker::PhantomData<(&'a R, &'a L, W)>,
}

impl<'a, R: Ring, L: KeyLayout, W: LevelWord> Rows<'a, R, L, W> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        ring: &'a R,
        layout: &'a L,
        level: &'a LevelLayout<W>,
        beta: &SparsePoly<L::Key, R::Elem>,
        rows: &'a [Vec<i32>],
        inv: &'a [R::Elem],
        max_deg: u32,
        tuning: &Tuning,
    ) -> Self {
        let h11 = layout.dim();
        let n_beta = beta.len_upto(max_deg);
        // The rows of the tree: two unless the tuning says otherwise, as cgv's GPU tree takes
        // (its products along the tree are cheaper than the leaves', where the CPU's would
        // take one when the second row has under a tenth of the first's terms); then the
        // others with terms.
        let depth = Some(tuning.tree_depth.unwrap_or(2));
        let tree = tree_rows(ring, beta, rows.len(), max_deg, depth);
        let mut counts = vec![0usize; rows.len()];
        for u in 0..n_beta {
            for (n, &v) in counts.iter_mut().zip(beta.values(u)) {
                if !ring.is_zero(v) {
                    *n += 1;
                }
            }
        }
        let mut rest: Vec<usize> = (0..rows.len())
            .filter(|&r| counts[r] > 0 && !tree.contains(&r))
            .collect();
        rest.sort_by_key(|&r| core::cmp::Reverse(counts[r]));
        let k = tree.len();
        let rs: Vec<usize> = tree.iter().copied().chain(rest).collect();
        log::debug!(
            "gpu tree: {k} of the {} rows with terms, terms {:?}",
            rs.len(),
            rs.iter().map(|&r| counts[r]).collect::<Vec<_>>()
        );
        let nl = ring.gpu_primes().map_or(0, |p| p.len());
        let (mut key, mut deg, mut val, mut start) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut cum = vec![0u32; rs.len() * (max_deg as usize + 1)];
        let mut c = vec![0; h11];
        let mut lanes = vec![0u64; nl];
        for (j, &r) in rs.iter().enumerate() {
            start.push(deg.len() as u32);
            let cj = &mut cum[j * (max_deg as usize + 1)..(j + 1) * (max_deg as usize + 1)];
            for u in 0..n_beta {
                let v = beta.values(u)[r];
                let e = beta.degs()[u];
                if ring.is_zero(v) || e == 0 || e > max_deg {
                    continue;
                }
                layout.unpack(beta.keys()[u], &mut c);
                let h = level.hash(&c).to_u128().unwrap();
                key.extend([h as u64, (h >> 64) as u64]);
                deg.push(e);
                ring.gpu_lanes(ring.mul(ring.int(e as i64), v), &mut lanes);
                val.extend_from_slice(&lanes);
                cj[e as usize] += 1;
            }
            for y in 1..cj.len() {
                cj[y] += cj[y - 1];
            }
        }
        Self {
            rows,
            rs,
            k,
            d: max_deg,
            pool: (key, deg, val, start, cum),
            inv: (0..=max_deg as usize)
                .flat_map(|y| {
                    let mut l = [0u64; 4];
                    ring.gpu_lanes(inv[y], &mut l[..nl]);
                    l
                })
                .collect(),
            marker: core::marker::PhantomData,
        }
    }
}

/// The extractions that ran on the GPU, for the tests.
#[cfg(test)]
static RUNS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

#[cfg(all(test, feature = "cli"))]
mod tests {
    use super::RUNS;
    use crate::io::Input;
    use crate::{compute, Computed, Verify};
    use std::sync::atomic::Ordering;

    /// The GV invariants of a benchmark model at a low degree, with the extraction on the GPU
    /// or not, and the tuning changed by `tune`.
    fn gv(
        model: &str,
        max_deg: u32,
        gpu: bool,
        tune: &dyn Fn(&mut crate::modular::Tuning),
    ) -> Vec<String> {
        let path = format!("{}/benches/data/{model}.yaml", env!("CARGO_MANIFEST_DIR"));
        let data = std::fs::read_to_string(path).unwrap();
        let mut input = Input::parse_all(&data, Some(max_deg)).unwrap().remove(0);
        input.set_max_deg(max_deg).unwrap();
        let mut options = input.options.clone();
        options.verify = Verify::Off;
        options.n_threads = Some(4);
        tune(&mut options.tuning);
        options.tuning.extraction.gpu = gpu;
        match compute(&input.problem, input.kind, &options).unwrap() {
            Computed::Gv(r) => r
                .entries
                .iter()
                .map(|x| format!("{:?} {}", x.curve, x.value))
                .collect(),
            Computed::Gw(_) => unreachable!(),
        }
    }

    /// The extraction on the GPU gives the CPU's invariants: with one to four primes
    /// per pass, level hashes of 64 and 128 bits, and trees of one to three rows. Skipped
    /// without a suitable device, unless `CYGV_GPU_REQUIRE=1`.
    #[test]
    fn test_gpu_matches_cpu() {
        crate::log_to_stderr(1);
        if let Err(why) = crate::gpu::get().unwrap().as_ref() {
            assert!(
                std::env::var("CYGV_GPU_REQUIRE").map_or(true, |v| v != "1"),
                "no GPU: {why}"
            );
            eprintln!("skipped: no GPU ({why})");
            return;
        }
        type Tune = Box<dyn Fn(&mut crate::modular::Tuning)>;
        let variants: Vec<(&str, Tune)> = vec![
            ("default", Box::new(|_| {})),
            ("1 lane", Box::new(|t| t.lanes = Some(1))),
            ("2 lanes", Box::new(|t| t.lanes = Some(2))),
            ("3 lanes", Box::new(|t| t.lanes = Some(3))),
            ("4 lanes", Box::new(|t| t.lanes = Some(4))),
            (
                "128-bit hashes",
                Box::new(|t| t.extraction.wide_levels = true),
            ),
            (
                "1 tree row",
                Box::new(|t| t.extraction.tree_depth = Some(1)),
            ),
            (
                "3 tree rows",
                Box::new(|t| t.extraction.tree_depth = Some(3)),
            ),
        ];
        for (model, deg) in [("h11_8", 12), ("h11_9", 13), ("h11_11", 12)] {
            for (name, tune) in &variants {
                let cpu = gv(model, deg, false, tune.as_ref());
                let before = RUNS.load(Ordering::Relaxed);
                let gpu = gv(model, deg, true, tune.as_ref());
                assert!(
                    RUNS.load(Ordering::Relaxed) > before,
                    "{model} {name}: not on the GPU"
                );
                assert!(!cpu.is_empty());
                assert_eq!(cpu, gpu, "{model} at degree {deg}, {name}");
            }
        }
    }
}
