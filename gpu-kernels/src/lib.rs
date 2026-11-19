//! The kernels of cygv's GPU tree extraction (see `src/modular/extraction/tree/gpu.rs`), a
//! port of cgv's `gtree.cuh` to rust-gpu.
//!
//! The tables live in a descriptor array of storage buffers (`ents`, with their insertion
//! orders in `ords`), one per degree and two scratch tables for the leaves, indexed by a table
//! id; each buffer stays below 4 GiB. Every kernel loops over its items with the stride of the
//! grid, so that the host can size the grids from bounds and read no counts in between.
//!
//! Lessons from the port (see the notes): a `RuntimeArray` indexed by a value that differs
//! between lanes lacks the NonUniform decoration, so such indices go through a waterfall over
//! `subgroup_broadcast_first`; the claim loop of `t_find` keeps its publishing stores inside
//! the loop, each lane leaving it from the bottom of an iteration.
#![cfg_attr(target_arch = "spirv", no_std)]
#![cfg_attr(target_arch = "spirv", feature(asm_experimental_arch))]
#![allow(clippy::too_many_arguments)]

#[path = "../../src/gpu/abi.rs"]
mod abi;
pub use abi::*;

#[cfg(target_arch = "spirv")]
use spirv_std::arch::{
    atomic_compare_exchange, atomic_exchange, atomic_i_add, atomic_load, atomic_store, atomic_u_max,
};
use spirv_std::glam::UVec3;
#[cfg(target_arch = "spirv")]
use spirv_std::memory::{Scope, Semantics};
#[cfg(target_arch = "spirv")]
use spirv_std::spirv;
#[cfg(target_arch = "spirv")]
use spirv_std::{RuntimeArray, TypedBuffer};

#[cfg(target_arch = "spirv")]
const DEV: u32 = Scope::Device as u32;
#[cfg(target_arch = "spirv")]
const ACQ: u32 =
    Semantics::ACQUIRE.bits() | Semantics::UNIFORM_MEMORY.bits() | Semantics::MAKE_VISIBLE.bits();
#[cfg(target_arch = "spirv")]
const REL: u32 =
    Semantics::RELEASE.bits() | Semantics::UNIFORM_MEMORY.bits() | Semantics::MAKE_AVAILABLE.bits();
#[cfg(target_arch = "spirv")]
const RLX: u32 = Semantics::NONE.bits();

const MASK: u32 = (1 << CH_CB) - 1;

#[repr(C)]
#[derive(Copy, Clone, Default)]
pub struct Wide {
    pub lo: u64,
    pub hi: u64,
}

/// The high word of a 64x64-bit product, through OpUMulExtended.
#[inline(always)]
pub fn mulhi(a: u64, b: u64) -> u64 {
    #[cfg(target_arch = "spirv")]
    {
        let mut r = Wide { lo: 0, hi: 0 };
        unsafe {
            core::arch::asm!(
                "%r = OpUMulExtended typeof*{out} {a} {b}",
                "OpStore {out} %r",
                a = in(reg) a,
                b = in(reg) b,
                out = in(reg) &mut r,
            );
        }
        r.hi
    }
    #[cfg(not(target_arch = "spirv"))]
    {
        ((a as u128 * b as u128) >> 64) as u64
    }
}

/// The Montgomery product, as cygv's `Field::mul`.
#[inline(always)]
pub fn mmul(a: u64, b: u64, p: u64, pinv: u64) -> u64 {
    let lo = a.wrapping_mul(b);
    let hi = mulhi(a, b);
    let m = lo.wrapping_mul(pinv);
    let mhi = mulhi(m, p);
    let u = hi.wrapping_add(mhi).wrapping_add((lo != 0) as u64);
    if u >= p {
        u - p
    } else {
        u
    }
}

#[inline(always)]
pub fn hash128(lo: u64, hi: u64) -> u64 {
    let mut x = lo ^ hi.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x ^= x >> 31;
    x = x.wrapping_mul(0xD6E8_FEB8_6659_FD93);
    x ^= x >> 32;
    x
}

/// The slot where (node, key) starts probing, in a table of `cap` slots.
#[inline(always)]
pub fn home(node: u32, klo: u64, khi: u64, cap: u64) -> u64 {
    let mut hk = hash128(klo, khi) ^ (node as u64).wrapping_mul(0xA24B_AED4_963E_E407);
    hk = hk.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    hk ^= hk >> 29;
    mulhi(hk, cap)
}

/// The sum of two keys, modulo 2^128, or 2^64 when `himask` is zero.
#[inline(always)]
pub fn add128(a_lo: u64, a_hi: u64, b_lo: u64, b_hi: u64, himask: u64) -> (u64, u64) {
    let lo = a_lo.wrapping_add(b_lo);
    let hi = a_hi.wrapping_add(b_hi).wrapping_add((lo < a_lo) as u64);
    (lo, hi & himask)
}

#[cfg(target_arch = "spirv")]
mod gpu {
    use super::*;

    /// Find or insert (node, key) in the table `e` of epoch `ep` with insertion order `o`; -1
    /// at the load limit (a new key is refused once the count reaches it), -2 after
    /// `MAX_PROBES` slots or `MAX_SPINS` looks at a slot being written (the caller raises
    /// `FATAL_PROBE`). Every lane leaves the loop from the bottom of an iteration, after its
    /// stores, so that a lane spinning on a slot being written never waits for stores sunk
    /// below the loop.
    #[inline(always)]
    pub fn t_find<const A: usize>(
        e: &mut [TEntN<A>],
        o: &mut [u32],
        info: &TabInfo,
        count: &mut u32,
        node: u32,
        klo: u64,
        khi: u64,
        ep: u32,
    ) -> i64 {
        let cap = info.cap;
        let ready = ep << 2 | 2;
        let busy = ep << 2 | 1;
        let mut h = home(node, klo, khi, cap);
        let mut probes = 0u64;
        let mut spins = 0u32;
        let mut res: i64 = -1;
        let mut go = true;
        while go {
            let x = unsafe { e.get_unchecked_mut(h as usize) };
            let st = unsafe { atomic_load::<u32, DEV, ACQ>(&x.state) };
            spins += 1;
            if spins > MAX_SPINS {
                res = -2;
                go = false;
            } else if st == ready {
                if x.node == node && x.klo == klo && x.khi == khi {
                    res = h as i64;
                    go = false;
                } else {
                    h = if h + 1 == cap { 0 } else { h + 1 };
                    probes += 1;
                    if probes >= cap {
                        go = false;
                    } else if probes >= MAX_PROBES {
                        res = -2;
                        go = false;
                    }
                }
            } else if st != busy && unsafe { atomic_load::<u32, DEV, RLX>(count) } >= info.lim {
                // full: no new keys
                go = false;
            } else if st != busy
                && unsafe { atomic_compare_exchange::<u32, DEV, RLX, RLX>(&mut x.state, busy, st) }
                    == st
            {
                let n = unsafe { atomic_i_add::<u32, DEV, RLX>(count, 1) };
                if n >= info.lim {
                    unsafe { atomic_exchange::<u32, DEV, RLX>(&mut x.state, st) };
                } else {
                    unsafe {
                        atomic_store::<u64, DEV, RLX>(&mut x.klo, klo);
                        atomic_store::<u64, DEV, RLX>(&mut x.khi, khi);
                        atomic_store::<u32, DEV, RLX>(&mut x.node, node);
                        atomic_store::<u64, DEV, RLX>(&mut x.acc[0], 0);
                        atomic_store::<u64, DEV, RLX>(&mut x.acc[1], 0);
                        atomic_store::<u64, DEV, RLX>(&mut x.acc[2], 0);
                        if A > 3 {
                            atomic_store::<u64, DEV, RLX>(&mut x.acc[3], 0);
                        }
                        atomic_store::<u32, DEV, REL>(&mut x.state, ready);
                        *o.get_unchecked_mut(n as usize) = h as u32;
                    }
                    res = h as i64;
                }
                go = false;
            }
            // else: being written, or a lost claim: look at the same slot again
        }
        res
    }

    /// acc += x, then 2^64 mod p for each time the sum passes 2^64 (one more add at most,
    /// in practice; bounded all the same).
    #[inline(always)]
    fn acc_add(a: &mut u64, x: u64, r64: u64) {
        let mut x = x;
        let mut go = true;
        let mut n = 0;
        while go {
            let old = unsafe { atomic_i_add::<u64, DEV, RLX>(a, x) };
            n += 1;
            if old.wrapping_add(x) >= old || n >= 64 {
                go = false;
            }
            x = r64;
        }
    }

    /// acc += v for each lane: the atomics back to back, then the corrections of those that
    /// passed 2^64 (by 2^64 mod p, until one does not).
    #[inline(always)]
    pub fn acc_addv<const NL: usize, const A: usize>(x: &mut TEntN<A>, v: &[u64; 4], c: &[u64]) {
        let o0 = unsafe { atomic_i_add::<u64, DEV, RLX>(&mut x.acc[0], v[0]) };
        let o1 = if NL > 1 {
            unsafe { atomic_i_add::<u64, DEV, RLX>(&mut x.acc[1], v[1]) }
        } else {
            0
        };
        let o2 = if NL > 2 {
            unsafe { atomic_i_add::<u64, DEV, RLX>(&mut x.acc[2], v[2]) }
        } else {
            0
        };
        let o3 = if NL > 3 {
            unsafe { atomic_i_add::<u64, DEV, RLX>(&mut x.acc[3], v[3]) }
        } else {
            0
        };
        if o0.wrapping_add(v[0]) < o0 {
            acc_add(&mut x.acc[0], c[C_R64], c[C_R64]);
        }
        if NL > 1 && o1.wrapping_add(v[1]) < o1 {
            acc_add(&mut x.acc[1], c[C_R64 + 1], c[C_R64 + 1]);
        }
        if NL > 2 && o2.wrapping_add(v[2]) < o2 {
            acc_add(&mut x.acc[2], c[C_R64 + 2], c[C_R64 + 2]);
        }
        if NL > 3 && o3.wrapping_add(v[3]) < o3 {
            acc_add(&mut x.acc[3], c[C_R64 + 3], c[C_R64 + 3]);
        }
    }

    /// The values of an entry, reduced.
    #[inline(always)]
    pub fn val<const NL: usize, const A: usize>(x: &TEntN<A>, c: &[u64]) -> [u64; 4] {
        let mut v = [0u64; 4];
        v[0] = x.acc[0] % c[C_P];
        if NL > 1 {
            v[1] = x.acc[1] % c[C_P + 1];
        }
        if NL > 2 {
            v[2] = x.acc[2] % c[C_P + 2];
        }
        if NL > 3 {
            v[3] = x.acc[3] % c[C_P + 3];
        }
        v
    }

    /// The raw accumulators of an entry (all four lanes, zero past `A`).
    #[inline(always)]
    pub fn accv<const A: usize>(x: &TEntN<A>) -> [u64; 4] {
        let mut v = [x.acc[0], x.acc[1], x.acc[2], 0];
        if A > 3 {
            v[3] = x.acc[3];
        }
        v
    }

    #[inline(always)]
    pub fn neg<const NL: usize>(v: &[u64; 4], c: &[u64]) -> [u64; 4] {
        let mut r = [0u64; 4];
        r[0] = if v[0] == 0 { 0 } else { c[C_P] - v[0] };
        if NL > 1 {
            r[1] = if v[1] == 0 { 0 } else { c[C_P + 1] - v[1] };
        }
        if NL > 2 {
            r[2] = if v[2] == 0 { 0 } else { c[C_P + 2] - v[2] };
        }
        if NL > 3 {
            r[3] = if v[3] == 0 { 0 } else { c[C_P + 3] - v[3] };
        }
        r
    }

    #[inline(always)]
    pub fn load<const NL: usize>(a: &[u64], i: usize) -> [u64; 4] {
        let mut v = [0u64; 4];
        unsafe {
            v[0] = *a.get_unchecked(i * NL);
            if NL > 1 {
                v[1] = *a.get_unchecked(i * NL + 1);
            }
            if NL > 2 {
                v[2] = *a.get_unchecked(i * NL + 2);
            }
            if NL > 3 {
                v[3] = *a.get_unchecked(i * NL + 3);
            }
        }
        v
    }

    #[inline(always)]
    pub fn store<const NL: usize>(a: &mut [u64], i: usize, v: &[u64; 4]) {
        unsafe {
            *a.get_unchecked_mut(i * NL) = v[0];
            if NL > 1 {
                *a.get_unchecked_mut(i * NL + 1) = v[1];
            }
            if NL > 2 {
                *a.get_unchecked_mut(i * NL + 2) = v[2];
            }
            if NL > 3 {
                *a.get_unchecked_mut(i * NL + 3) = v[3];
            }
        }
    }

    /// The products of sources `a` and power terms `b`, lane by lane.
    #[inline(always)]
    pub fn products<const NL: usize>(
        a: usize,
        b: usize,
        sval: &[u64],
        pval: &[u64],
        c: &[u64],
    ) -> [u64; 4] {
        let mut v = [0u64; 4];
        unsafe {
            v[0] = mmul(
                *sval.get_unchecked(a * NL),
                *pval.get_unchecked(b * NL),
                c[C_P],
                c[C_PINV],
            );
            if NL > 1 {
                v[1] = mmul(
                    *sval.get_unchecked(a * NL + 1),
                    *pval.get_unchecked(b * NL + 1),
                    c[C_P + 1],
                    c[C_PINV + 1],
                );
            }
            if NL > 2 {
                v[2] = mmul(
                    *sval.get_unchecked(a * NL + 2),
                    *pval.get_unchecked(b * NL + 2),
                    c[C_P + 2],
                    c[C_PINV + 2],
                );
            }
            if NL > 3 {
                v[3] = mmul(
                    *sval.get_unchecked(a * NL + 3),
                    *pval.get_unchecked(b * NL + 3),
                    c[C_P + 3],
                    c[C_PINV + 3],
                );
            }
        }
        v
    }

    #[inline(always)]
    pub fn nonzero<const NL: usize>(v: &[u64; 4]) -> bool {
        v[0] != 0 || (NL > 1 && v[1] != 0) || (NL > 2 && v[2] != 0) || (NL > 3 && v[3] != 0)
    }

    /// The first source s with sincl[s] > w.
    #[inline(always)]
    pub fn find_source(sincl: &[u64], n: u32, w: u64) -> u32 {
        let mut lo = 0u32;
        let mut hi = n;
        while lo < hi {
            let mid = (lo + hi) >> 1;
            if unsafe { *sincl.get_unchecked(mid as usize) } <= w {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        lo
    }

    #[inline(always)]
    pub fn ov_push(
        g: &mut [u32],
        ov: &mut [u64],
        c: &[u64],
        deg: u32,
        node: u32,
        klo: u64,
        khi: u64,
        v: &[u64; 4],
    ) {
        let o = unsafe { atomic_i_add::<u32, DEV, RLX>(&mut g[G_OVN], 1) };
        if o as u64 >= c[C_OVCAP] {
            g[G_FATAL] = FATAL_OVERFLOW;
        } else {
            let b = o as usize * OV_W;
            unsafe {
                *ov.get_unchecked_mut(b) = klo;
                *ov.get_unchecked_mut(b + 1) = khi;
                *ov.get_unchecked_mut(b + 2) = node as u64 | (deg as u64) << 32;
                *ov.get_unchecked_mut(b + 3) = v[0];
                *ov.get_unchecked_mut(b + 4) = v[1];
                *ov.get_unchecked_mut(b + 5) = v[2];
                *ov.get_unchecked_mut(b + 6) = v[3];
                atomic_i_add::<u32, DEV, RLX>(&mut g[G_OVD + deg as usize], 1);
            }
        }
    }

    /// Adds v to (node, key) in table `t`, which must be the same for the whole subgroup, or
    /// pushes it to the overflow buffer if the table is full.
    #[inline(always)]
    pub fn t_add_in<const NL: usize, const A: usize>(
        ents: &mut RuntimeArray<TypedBuffer<[TEntN<A>]>>,
        ords: &mut RuntimeArray<TypedBuffer<[u32]>>,
        tinfo: &[TabInfo],
        cnt: &mut [u32],
        g: &mut [u32],
        ov: &mut [u64],
        c: &[u64],
        t: u32,
        node: u32,
        klo: u64,
        khi: u64,
        v: &[u64; 4],
    ) {
        let e: &mut [TEntN<A>] = unsafe { ents.index_mut(t as usize) };
        let o: &mut [u32] = unsafe { ords.index_mut(t as usize) };
        let info = unsafe { tinfo.get_unchecked(t as usize) };
        let count = unsafe { cnt.get_unchecked_mut(t as usize) };
        let h = t_find(e, o, info, count, node, klo, khi, 0);
        if h == -2 {
            g[G_FATAL] = FATAL_PROBE;
        } else if h < 0 {
            ov_push(g, ov, c, t, node, klo, khi, v);
        } else {
            acc_addv::<NL, A>(unsafe { e.get_unchecked_mut(h as usize) }, v, c);
        }
    }

    /// `t_add_in` for a degree that is the same for every lane (from the push constants); the
    /// top degree is a sink, whose terms all go to the root.
    #[inline(always)]
    pub fn t_add_u<const NL: usize, const A: usize>(
        ents: &mut RuntimeArray<TypedBuffer<[TEntN<A>]>>,
        ords: &mut RuntimeArray<TypedBuffer<[u32]>>,
        tinfo: &[TabInfo],
        cnt: &mut [u32],
        g: &mut [u32],
        ov: &mut [u64],
        c: &[u64],
        dmax: u32,
        deg: u32,
        node: u32,
        klo: u64,
        khi: u64,
        v: &[u64; 4],
    ) {
        if nonzero::<NL>(v) {
            let node = if deg == dmax { 0 } else { node };
            t_add_in::<NL, A>(ents, ords, tinfo, cnt, g, ov, c, deg, node, klo, khi, v);
        }
    }

    /// `t_add_u` for a degree that differs between lanes: one degree at a time, made uniform
    /// by a broadcast (lanes that could wait on each other insert into the same table, so they
    /// are in the same pass).
    #[inline(always)]
    pub fn t_add_w<const NL: usize, const A: usize>(
        ents: &mut RuntimeArray<TypedBuffer<[TEntN<A>]>>,
        ords: &mut RuntimeArray<TypedBuffer<[u32]>>,
        tinfo: &[TabInfo],
        cnt: &mut [u32],
        g: &mut [u32],
        ov: &mut [u64],
        c: &[u64],
        dmax: u32,
        deg: u32,
        node: u32,
        klo: u64,
        khi: u64,
        v: &[u64; 4],
    ) {
        let mut pending = nonzero::<NL>(v);
        let mut passes = 0u32;
        while pending {
            // Each pass serves at least one lane, so this ends within the subgroup's size.
            passes += 1;
            if passes > 256 {
                g[G_FATAL] = FATAL_PROBE;
                pending = false;
            }
            let t0 = spirv_std::arch::subgroup_broadcast_first(deg);
            if pending && deg == t0 {
                let node = if t0 == dmax { 0 } else { node };
                t_add_in::<NL, A>(ents, ords, tinfo, cnt, g, ov, c, t0, node, klo, khi, v);
                pending = false;
            }
        }
    }

    /// The entries of table `t` so far.
    #[inline(always)]
    pub fn tab_n(cnt: &[u32], tinfo: &[TabInfo], t: u32) -> u32 {
        let n = cnt[t as usize];
        let lim = tinfo[t as usize].lim;
        if n < lim {
            n
        } else {
            lim
        }
    }

    /// The entry at position i of the insertion order of table t.
    #[inline(always)]
    pub fn entry_at<const A: usize>(
        ents: &mut RuntimeArray<TypedBuffer<[TEntN<A>]>>,
        ords: &mut RuntimeArray<TypedBuffer<[u32]>>,
        t: u32,
        i: u32,
    ) -> TEntN<A> {
        let o: &mut [u32] = unsafe { ords.index_mut(t as usize) };
        let slot = unsafe { *o.get_unchecked(i as usize) };
        let e: &mut [TEntN<A>] = unsafe { ents.index_mut(t as usize) };
        unsafe { *e.get_unchecked(slot as usize) }
    }
}
#[cfg(target_arch = "spirv")]
use gpu::*;

/// Declares the body of a kernel, generic in the number of lanes, over all bindings; `entry!`
/// declares its entry points.
macro_rules! body {
    ($name:ident, |$w:ident, $st:ident, $pc:ident, $ents:ident, $ords:ident, $tinfo:ident, $cnt:ident, $c:ident, $g:ident,
      $ov:ident, $ovsrc:ident, $pkey:ident, $pdeg:ident, $pval:ident, $pstart:ident, $pcum:ident, $scnt:ident,
      $sincl:ident, $skey:ident, $spar:ident, $spi:ident, $sval:ident, $ckey:ident, $cval:ident, $cpar:ident,
      $cpi:ident, $npar:ident, $npi:ident, $hout:ident, $bsum:ident, $prow:ident, $pmm:ident, $hist:ident| $b:block) => {
        #[cfg(target_arch = "spirv")]
        #[inline(always)]
        #[allow(unused_variables, unused_mut)]
        fn $name<const NL: usize, const A: usize>(
            $w: u32,
            $st: u32,
            $pc: &Pc,
            $ents: &mut RuntimeArray<TypedBuffer<[TEntN<A>]>>,
            $ords: &mut RuntimeArray<TypedBuffer<[u32]>>,
            $tinfo: &[TabInfo],
            $cnt: &mut [u32],
            $c: &[u64],
            $g: &mut [u32],
            $ov: &mut [u64],
            $ovsrc: &[u64],
            $pkey: &mut [u64],
            $pdeg: &mut [u32],
            $pval: &mut [u64],
            $pstart: &[u32],
            $pcum: &[u32],
            $scnt: &mut [u64],
            $sincl: &mut [u64],
            $skey: &mut [u64],
            $spar: &mut [u32],
            $spi: &mut [u32],
            $sval: &mut [u64],
            $ckey: &mut [u64],
            $cval: &mut [u64],
            $cpar: &[u32],
            $cpi: &[u32],
            $npar: &[u32],
            $npi: &[u32],
            $hout: &mut [u64],
            $bsum: &mut [u64],
            $prow: &[u32],
            $pmm: &[u64],
            $hist: &mut [u32],
        ) $b
    };
}

macro_rules! entry {
    ($name:ident, $nl:literal, $a:literal, $body:ident) => {
        #[cfg(target_arch = "spirv")]
        #[spirv(compute(threads(64)))]
        pub fn $name(
            #[spirv(workgroup_id)] wg: UVec3,
            #[spirv(local_invocation_id)] lid: UVec3,
            #[spirv(num_workgroups)] nwg: UVec3,
            #[spirv(push_constant)] pc: &Pc,
            #[spirv(descriptor_set = 0, binding = 0, storage_buffer)] ents: &mut RuntimeArray<
                TypedBuffer<[TEntN<$a>]>,
            >,
            #[spirv(descriptor_set = 0, binding = 1, storage_buffer)] ords: &mut RuntimeArray<
                TypedBuffer<[u32]>,
            >,
            #[spirv(descriptor_set = 0, binding = 2, storage_buffer)] tinfo: &[TabInfo],
            #[spirv(descriptor_set = 0, binding = 3, storage_buffer)] cnt: &mut [u32],
            #[spirv(descriptor_set = 0, binding = 4, storage_buffer)] c: &[u64],
            #[spirv(descriptor_set = 0, binding = 5, storage_buffer)] g: &mut [u32],
            #[spirv(descriptor_set = 0, binding = 6, storage_buffer)] ov: &mut [u64],
            #[spirv(descriptor_set = 0, binding = 7, storage_buffer)] ovsrc: &[u64],
            #[spirv(descriptor_set = 0, binding = 8, storage_buffer)] pkey: &mut [u64],
            #[spirv(descriptor_set = 0, binding = 9, storage_buffer)] pdeg: &mut [u32],
            #[spirv(descriptor_set = 0, binding = 10, storage_buffer)] pval: &mut [u64],
            #[spirv(descriptor_set = 0, binding = 11, storage_buffer)] pstart: &[u32],
            #[spirv(descriptor_set = 0, binding = 12, storage_buffer)] pcum: &[u32],
            #[spirv(descriptor_set = 0, binding = 13, storage_buffer)] scnt: &mut [u64],
            #[spirv(descriptor_set = 0, binding = 14, storage_buffer)] sincl: &mut [u64],
            #[spirv(descriptor_set = 0, binding = 15, storage_buffer)] skey: &mut [u64],
            #[spirv(descriptor_set = 0, binding = 16, storage_buffer)] spar: &mut [u32],
            #[spirv(descriptor_set = 0, binding = 17, storage_buffer)] spi: &mut [u32],
            #[spirv(descriptor_set = 0, binding = 18, storage_buffer)] sval: &mut [u64],
            #[spirv(descriptor_set = 0, binding = 19, storage_buffer)] ckey: &mut [u64],
            #[spirv(descriptor_set = 0, binding = 20, storage_buffer)] cval: &mut [u64],
            #[spirv(descriptor_set = 0, binding = 21, storage_buffer)] cpar: &[u32],
            #[spirv(descriptor_set = 0, binding = 22, storage_buffer)] cpi: &[u32],
            #[spirv(descriptor_set = 0, binding = 23, storage_buffer)] npar: &[u32],
            #[spirv(descriptor_set = 0, binding = 24, storage_buffer)] npi: &[u32],
            #[spirv(descriptor_set = 0, binding = 25, storage_buffer)] hout: &mut [u64],
            #[spirv(descriptor_set = 0, binding = 26, storage_buffer)] bsum: &mut [u64],
            #[spirv(descriptor_set = 0, binding = 27, storage_buffer)] prow: &[u32],
            #[spirv(descriptor_set = 0, binding = 28, storage_buffer)] pmm: &[u64],
            #[spirv(descriptor_set = 0, binding = 29, storage_buffer)] hist: &mut [u32],
        ) {
            let w = wg.x * WG + lid.x;
            let st = nwg.x * WG;
            $body::<$nl, $a>(
                w, st, pc, ents, ords, tinfo, cnt, c, g, ov, ovsrc, pkey, pdeg, pval, pstart, pcum,
                scnt, sincl, skey, spar, spi, sval, ckey, cval, cpar, cpi, npar, npi, hout, bsum,
                prow, pmm, hist,
            );
        }
    };
}

/// The entry points of a kernel for 1, 2 and 3 lanes.
/// The entry points of a kernel for 1, 2, 3 and 4 primes (the last with entries of four
/// accumulators).
macro_rules! entries {
    ($a:ident, $b:ident, $c:ident, $d:ident, $body:ident) => {
        entry!($a, 1, 3, $body);
        entry!($b, 2, 3, $body);
        entry!($c, 3, 3, $body);
        entry!($d, 4, 4, $body);
    };
}

// Insert the items of `ovsrc` (n of them): the overflow, or the series at the start.
body!(reins_body, |w,
                   st,
                   pc,
                   ents,
                   ords,
                   tinfo,
                   cnt,
                   c,
                   g,
                   ov,
                   ovsrc,
                   pkey,
                   pdeg,
                   pval,
                   pstart,
                   pcum,
                   scnt,
                   sincl,
                   skey,
                   spar,
                   spi,
                   sval,
                   ckey,
                   cval,
                   cpar,
                   cpi,
                   npar,
                   npi,
                   hout,
                   bsum,
                   prow,
                   pmm,
                   hist| {
    let mut i = w;
    while i < pc.n {
        let b = i as usize * OV_W;
        let (klo, khi, node_deg) = (ovsrc[b], ovsrc[b + 1], ovsrc[b + 2]);
        let v = [ovsrc[b + 3], ovsrc[b + 4], ovsrc[b + 5], ovsrc[b + 6]];
        t_add_w::<NL, A>(
            ents,
            ords,
            tinfo,
            cnt,
            g,
            ov,
            c,
            pc.d,
            (node_deg >> 32) as u32,
            node_deg as u32,
            klo,
            khi,
            &v,
        );
        i += st;
    }
});

// Move the entries of the old table (ts, of capacity w1) into the new one (ts2).
body!(rehash_body, |w,
                    st,
                    pc,
                    ents,
                    ords,
                    tinfo,
                    cnt,
                    c,
                    g,
                    ov,
                    ovsrc,
                    pkey,
                    pdeg,
                    pval,
                    pstart,
                    pcum,
                    scnt,
                    sincl,
                    skey,
                    spar,
                    spi,
                    sval,
                    ckey,
                    cval,
                    cpar,
                    cpi,
                    npar,
                    npi,
                    hout,
                    bsum,
                    prow,
                    pmm,
                    hist| {
    let mut i = w as u64;
    while i < pc.w1 {
        let old: &mut [TEntN<A>] = unsafe { ents.index_mut(pc.ts as usize) };
        let x = unsafe { *old.get_unchecked(i as usize) };
        if x.state == 2 {
            let e: &mut [TEntN<A>] = unsafe { ents.index_mut(pc.ts2 as usize) };
            let o: &mut [u32] = unsafe { ords.index_mut(pc.ts2 as usize) };
            let h = t_find(
                e,
                o,
                &tinfo[pc.ts2 as usize],
                &mut cnt[pc.ts2 as usize],
                x.node,
                x.klo,
                x.khi,
                0,
            );
            if h < 0 {
                g[G_FATAL] = FATAL_REHASH;
            } else {
                let y = unsafe { e.get_unchecked_mut(h as usize) };
                y.acc = x.acc;
            }
        }
        i += st as u64;
    }
});

// A: the nodes' pending terms of degree e, copied before anything is added to them.
body!(snap_body, |w,
                  st,
                  pc,
                  ents,
                  ords,
                  tinfo,
                  cnt,
                  c,
                  g,
                  ov,
                  ovsrc,
                  pkey,
                  pdeg,
                  pval,
                  pstart,
                  pcum,
                  scnt,
                  sincl,
                  skey,
                  spar,
                  spi,
                  sval,
                  ckey,
                  cval,
                  cpar,
                  cpi,
                  npar,
                  npi,
                  hout,
                  bsum,
                  prow,
                  pmm,
                  hist| {
    let n = tab_n(cnt, tinfo, pc.e);
    let mut i = w;
    while i < n {
        let x = entry_at(ents, ords, pc.e, i);
        if x.node != 0 {
            let v = val::<NL, A>(&x, c);
            if nonzero::<NL>(&v) {
                let o = unsafe { atomic_i_add::<u32, DEV, RLX>(&mut g[G_NSNAP], 1) } as usize;
                skey[2 * o] = x.klo;
                skey[2 * o + 1] = x.khi;
                spar[o] = x.node;
                store::<NL>(sval, o, &v);
            }
        }
        i += st;
    }
});

// ... added to every ancestor, the root included.
body!(prop_body, |w,
                  st,
                  pc,
                  ents,
                  ords,
                  tinfo,
                  cnt,
                  c,
                  g,
                  ov,
                  ovsrc,
                  pkey,
                  pdeg,
                  pval,
                  pstart,
                  pcum,
                  scnt,
                  sincl,
                  skey,
                  spar,
                  spi,
                  sval,
                  ckey,
                  cval,
                  cpar,
                  cpi,
                  npar,
                  npi,
                  hout,
                  bsum,
                  prow,
                  pmm,
                  hist| {
    let n = g[G_NSNAP];
    let mut i = w;
    while i < n {
        let o = i as usize;
        let (klo, khi) = (skey[2 * o], skey[2 * o + 1]);
        let v = load::<NL>(sval, o);
        let mut node = spar[o];
        let mut go = true;
        while go {
            node = npar[node as usize];
            t_add_u::<NL, A>(
                ents, ords, tinfo, cnt, g, ov, c, pc.d, pc.e, node, klo, khi, &v,
            );
            go = node != 0;
        }
        i += st;
    }
});

// B: the curves of degree e, n_C = -root[C], to the host and to the curve arrays.
body!(root_body, |w,
                  st,
                  pc,
                  ents,
                  ords,
                  tinfo,
                  cnt,
                  c,
                  g,
                  ov,
                  ovsrc,
                  pkey,
                  pdeg,
                  pval,
                  pstart,
                  pcum,
                  scnt,
                  sincl,
                  skey,
                  spar,
                  spi,
                  sval,
                  ckey,
                  cval,
                  cpar,
                  cpi,
                  npar,
                  npi,
                  hout,
                  bsum,
                  prow,
                  pmm,
                  hist| {
    let n = tab_n(cnt, tinfo, pc.e);
    let mut i = w;
    while i < n {
        let x = entry_at(ents, ords, pc.e, i);
        if x.node == 0 {
            let v = neg::<NL>(&val::<NL, A>(&x, c), c);
            if nonzero::<NL>(&v) {
                let o = unsafe { atomic_i_add::<u32, DEV, RLX>(&mut g[G_NCUR], 1) } as usize;
                ckey[2 * o] = x.klo;
                ckey[2 * o + 1] = x.khi;
                store::<NL>(cval, o, &v);
                let b = o * (2 + NL);
                hout[b] = x.klo;
                hout[b + 1] = x.khi;
                hout[b + 2] = v[0];
                if NL > 1 {
                    hout[b + 3] = v[1];
                }
                if NL > 2 {
                    hout[b + 4] = v[2];
                }
                if NL > 3 {
                    hout[b + 5] = v[3];
                }
            }
        }
        i += st;
    }
});

// C: each curve's n_C in every node above it but the root.
body!(nodes_body, |w,
                   st,
                   pc,
                   ents,
                   ords,
                   tinfo,
                   cnt,
                   c,
                   g,
                   ov,
                   ovsrc,
                   pkey,
                   pdeg,
                   pval,
                   pstart,
                   pcum,
                   scnt,
                   sincl,
                   skey,
                   spar,
                   spi,
                   sval,
                   ckey,
                   cval,
                   cpar,
                   cpi,
                   npar,
                   npi,
                   hout,
                   bsum,
                   prow,
                   pmm,
                   hist| {
    let mut i = w;
    while i < pc.n {
        let o = i as usize;
        let (klo, khi) = (ckey[2 * o], ckey[2 * o + 1]);
        let v = load::<NL>(cval, o);
        let mut node = cpar[o];
        while node != 0 {
            t_add_u::<NL, A>(
                ents, ords, tinfo, cnt, g, ov, c, pc.d, pc.e, node, klo, khi, &v,
            );
            node = npar[node as usize];
        }
        i += st;
    }
});

// The leaves: each curve of the batch [c0, c1) with an exponent on a leaf row starts its chain
// in the scratch table ts, keyed by (curve in the batch | degree << CH_CB, class).
body!(chinit_body, |w,
                    st,
                    pc,
                    ents,
                    ords,
                    tinfo,
                    cnt,
                    c,
                    g,
                    ov,
                    ovsrc,
                    pkey,
                    pdeg,
                    pval,
                    pstart,
                    pcum,
                    scnt,
                    sincl,
                    skey,
                    spar,
                    spi,
                    sval,
                    ckey,
                    cval,
                    cpar,
                    cpi,
                    npar,
                    npi,
                    hout,
                    bsum,
                    prow,
                    pmm,
                    hist| {
    let mut i = pc.c0 + w;
    while i < pc.c1 {
        let mut any = false;
        let mut r = 0;
        while r < pc.nrow {
            any = any || cpi[(r * pc.ncap + i) as usize] != NONE;
            r += 1;
        }
        if any {
            let o = i as usize;
            let e: &mut [TEntN<A>] = unsafe { ents.index_mut(pc.ts as usize) };
            let ord: &mut [u32] = unsafe { ords.index_mut(pc.ts as usize) };
            let h = t_find(
                e,
                ord,
                &tinfo[pc.ts as usize],
                &mut cnt[pc.ts as usize],
                (i - pc.c0) | pc.e << CH_CB,
                ckey[2 * o],
                ckey[2 * o + 1],
                pc.ep,
            );
            if h == -2 {
                g[G_FATAL] = FATAL_PROBE;
            }
            if h < 0 {
                g[G_SFLAG] = 1;
            } else {
                let y = unsafe { e.get_unchecked_mut(h as usize) };
                let v = load::<NL>(cval, o);
                y.acc[0] = v[0];
                y.acc[1] = v[1];
                y.acc[2] = v[2];
                if A > 3 {
                    y.acc[3] = v[3];
                }
            }
        }
        i += st;
    }
});

// A step of the chains: each term of table ts is a source for the terms of the power of its
// curve on leaf row r, up to the top degree.
body!(chcnt_body, |w,
                   st,
                   pc,
                   ents,
                   ords,
                   tinfo,
                   cnt,
                   c,
                   g,
                   ov,
                   ovsrc,
                   pkey,
                   pdeg,
                   pval,
                   pstart,
                   pcum,
                   scnt,
                   sincl,
                   skey,
                   spar,
                   spi,
                   sval,
                   ckey,
                   cval,
                   cpar,
                   cpi,
                   npar,
                   npi,
                   hout,
                   bsum,
                   prow,
                   pmm,
                   hist| {
    let n = tab_n(cnt, tinfo, pc.ts);
    if w == 0 {
        g[G_NS] = n;
        unsafe {
            atomic_u_max::<u32, DEV, RLX>(&mut g[G_PEAK], n);
            let o = atomic_i_add::<u32, DEV, RLX>(&mut g[G_SUMN], n);
            if o.wrapping_add(n) < o {
                atomic_i_add::<u32, DEV, RLX>(&mut g[G_SUMNHI], 1);
            }
        }
    }
    if g[G_SFLAG] == 0 {
        let mut i = w;
        while i < n {
            let x = entry_at(ents, ords, pc.ts, i);
            let cv = pc.c0 + (x.node & MASK);
            let gd = x.node >> CH_CB;
            let pi = cpi[(pc.r * pc.ncap + cv) as usize];
            let mut k = 0u64;
            if pi != NONE {
                k = pcum[(pi * (pc.d + 1) + (pc.d - gd)) as usize] as u64;
                if k != 0 {
                    let o = i as usize;
                    skey[2 * o] = x.klo;
                    skey[2 * o + 1] = x.khi;
                    spar[o] = x.node;
                    spi[o] = pi;
                    store::<NL>(sval, o, &val::<NL, A>(&x, c));
                }
            }
            scnt[i as usize] = k;
            i += st;
        }
    }
});

// ts2 = ts times the powers: the terms of ts first...
body!(chcopy_body, |w,
                    st,
                    pc,
                    ents,
                    ords,
                    tinfo,
                    cnt,
                    c,
                    g,
                    ov,
                    ovsrc,
                    pkey,
                    pdeg,
                    pval,
                    pstart,
                    pcum,
                    scnt,
                    sincl,
                    skey,
                    spar,
                    spi,
                    sval,
                    ckey,
                    cval,
                    cpar,
                    cpi,
                    npar,
                    npi,
                    hout,
                    bsum,
                    prow,
                    pmm,
                    hist| {
    if g[G_SFLAG] == 0 {
        let n = tab_n(cnt, tinfo, pc.ts);
        let mut i = w;
        while i < n {
            let x = entry_at(ents, ords, pc.ts, i);
            let e: &mut [TEntN<A>] = unsafe { ents.index_mut(pc.ts2 as usize) };
            let o: &mut [u32] = unsafe { ords.index_mut(pc.ts2 as usize) };
            let h = t_find(
                e,
                o,
                &tinfo[pc.ts2 as usize],
                &mut cnt[pc.ts2 as usize],
                x.node,
                x.klo,
                x.khi,
                pc.ep,
            );
            if h == -2 {
                g[G_FATAL] = FATAL_PROBE;
            }
            if h < 0 {
                g[G_SFLAG] = 1;
            } else {
                let y = unsafe { e.get_unchecked_mut(h as usize) };
                y.acc = x.acc;
            }
            i += st;
        }
    }
});

// ... then the products.
body!(chscat_body, |w,
                    st,
                    pc,
                    ents,
                    ords,
                    tinfo,
                    cnt,
                    c,
                    g,
                    ov,
                    ovsrc,
                    pkey,
                    pdeg,
                    pval,
                    pstart,
                    pcum,
                    scnt,
                    sincl,
                    skey,
                    spar,
                    spi,
                    sval,
                    ckey,
                    cval,
                    cpar,
                    cpi,
                    npar,
                    npi,
                    hout,
                    bsum,
                    prow,
                    pmm,
                    hist| {
    let n = g[G_NS];
    if g[G_SFLAG] == 0 && n != 0 {
        let wt = sincl[n as usize - 1];
        let himask = c[C_HIMASK];
        let mut q = w as u64;
        while q < wt {
            let s = find_source(sincl, n, q) as usize;
            let t = q - (sincl[s] - scnt[s]);
            let idx = pstart[spi[s] as usize] as usize + t as usize;
            let v = products::<NL>(s, idx, sval, pval, c);
            if nonzero::<NL>(&v) {
                let (klo, khi) = add128(
                    skey[2 * s],
                    skey[2 * s + 1],
                    pkey[2 * idx],
                    pkey[2 * idx + 1],
                    himask,
                );
                let e: &mut [TEntN<A>] = unsafe { ents.index_mut(pc.ts2 as usize) };
                let o: &mut [u32] = unsafe { ords.index_mut(pc.ts2 as usize) };
                let h = t_find(
                    e,
                    o,
                    &tinfo[pc.ts2 as usize],
                    &mut cnt[pc.ts2 as usize],
                    spar[s] + (pdeg[idx] << CH_CB),
                    klo,
                    khi,
                    pc.ep,
                );
                if h == -2 {
                    g[G_FATAL] = FATAL_PROBE;
                }
                if h < 0 {
                    g[G_SFLAG] = 1;
                } else {
                    acc_addv::<NL, A>(unsafe { e.get_unchecked_mut(h as usize) }, &v, c);
                }
            }
            q += st as u64;
        }
    }
});

// The leaves' terms above degree e go to the curves' deepest nodes.
body!(chemit_body, |w,
                    st,
                    pc,
                    ents,
                    ords,
                    tinfo,
                    cnt,
                    c,
                    g,
                    ov,
                    ovsrc,
                    pkey,
                    pdeg,
                    pval,
                    pstart,
                    pcum,
                    scnt,
                    sincl,
                    skey,
                    spar,
                    spi,
                    sval,
                    ckey,
                    cval,
                    cpar,
                    cpi,
                    npar,
                    npi,
                    hout,
                    bsum,
                    prow,
                    pmm,
                    hist| {
    if g[G_SFLAG] == 0 {
        let n = tab_n(cnt, tinfo, pc.ts);
        if w == 0 {
            unsafe { atomic_u_max::<u32, DEV, RLX>(&mut g[G_PEAK], n) };
        }
        let mut i = w;
        while i < n {
            let x = entry_at(ents, ords, pc.ts, i);
            let gd = x.node >> CH_CB;
            if gd > pc.e {
                let v = val::<NL, A>(&x, c);
                let node = cpar[(pc.c0 + (x.node & MASK)) as usize];
                t_add_w::<NL, A>(
                    ents, ords, tinfo, cnt, g, ov, c, pc.d, gd, node, x.klo, x.khi, &v,
                );
            }
            i += st;
        }
    }
});

// D: the sources, the nodes' terms of degree e, listed with the counts of their products.
body!(trsrc_body, |w,
                   st,
                   pc,
                   ents,
                   ords,
                   tinfo,
                   cnt,
                   c,
                   g,
                   ov,
                   ovsrc,
                   pkey,
                   pdeg,
                   pval,
                   pstart,
                   pcum,
                   scnt,
                   sincl,
                   skey,
                   spar,
                   spi,
                   sval,
                   ckey,
                   cval,
                   cpar,
                   cpi,
                   npar,
                   npi,
                   hout,
                   bsum,
                   prow,
                   pmm,
                   hist| {
    let n = tab_n(cnt, tinfo, pc.e);
    let mut i = w;
    while i < n {
        let x = entry_at(ents, ords, pc.e, i);
        if x.node != 0 {
            let v = val::<NL, A>(&x, c);
            if nonzero::<NL>(&v) {
                let pi = npi[x.node as usize];
                let k = pcum[(pi * (pc.d + 1) + (pc.d - pc.e)) as usize];
                if k != 0 {
                    let o = unsafe { atomic_i_add::<u32, DEV, RLX>(&mut g[G_NS], 1) } as usize;
                    skey[2 * o] = x.klo;
                    skey[2 * o + 1] = x.khi;
                    spar[o] = npar[x.node as usize];
                    spi[o] = pi;
                    store::<NL>(sval, o, &v);
                    scnt[o] = k as u64;
                }
            }
        }
        i += st;
    }
});

// ... times the terms of their powers, into their parents' tables of the degrees above.
body!(trscat_body, |w,
                    st,
                    pc,
                    ents,
                    ords,
                    tinfo,
                    cnt,
                    c,
                    g,
                    ov,
                    ovsrc,
                    pkey,
                    pdeg,
                    pval,
                    pstart,
                    pcum,
                    scnt,
                    sincl,
                    skey,
                    spar,
                    spi,
                    sval,
                    ckey,
                    cval,
                    cpar,
                    cpi,
                    npar,
                    npi,
                    hout,
                    bsum,
                    prow,
                    pmm,
                    hist| {
    let n = g[G_NS];
    let himask = c[C_HIMASK];
    let mut q = pc.w0 + w as u64;
    while q < pc.w1 {
        let s = find_source(sincl, n, q) as usize;
        let t = q - (sincl[s] - scnt[s]);
        let idx = pstart[spi[s] as usize] as usize + t as usize;
        let v = products::<NL>(s, idx, sval, pval, c);
        let (klo, khi) = add128(
            skey[2 * s],
            skey[2 * s + 1],
            pkey[2 * idx],
            pkey[2 * idx + 1],
            himask,
        );
        t_add_w::<NL, A>(
            ents,
            ords,
            tinfo,
            cnt,
            g,
            ov,
            c,
            pc.d,
            pc.e + pdeg[idx],
            spar[s],
            klo,
            khi,
            &v,
        );
        q += st as u64;
    }
});

// The powers E^m = exp(m beta) of several rows and exponents at once (power i in pc.n of them)
// up to degree T = pc.c1, by the Euler recurrence level by level, in the table T_P keyed by
// (power | degree << CH_CB, class): deg(t) f_t = sum_{u + v = t} deg(u) m beta_u f_v. The rows
// are the first powers of the pool, with values deg(u) beta_u.
body!(pwinit_body, |w,
                    st,
                    pc,
                    ents,
                    ords,
                    tinfo,
                    cnt,
                    c,
                    g,
                    ov,
                    ovsrc,
                    pkey,
                    pdeg,
                    pval,
                    pstart,
                    pcum,
                    scnt,
                    sincl,
                    skey,
                    spar,
                    spi,
                    sval,
                    ckey,
                    cval,
                    cpar,
                    cpi,
                    npar,
                    npi,
                    hout,
                    bsum,
                    prow,
                    pmm,
                    hist| {
    let mut i = w;
    while i < pc.n {
        let e: &mut [TEntN<A>] = unsafe { ents.index_mut(T_P as usize) };
        let o: &mut [u32] = unsafe { ords.index_mut(T_P as usize) };
        let h = t_find(
            e,
            o,
            &tinfo[T_P as usize],
            &mut cnt[T_P as usize],
            i,
            0,
            0,
            0,
        );
        if h == -2 {
            g[G_FATAL] = FATAL_PROBE;
        }
        if h < 0 {
            g[G_SFLAG] = 1;
        } else {
            let y = unsafe { e.get_unchecked_mut(h as usize) };
            y.acc[0] = c[C_R64];
            y.acc[1] = c[C_R64 + 1];
            y.acc[2] = c[C_R64 + 2];
            if A > 3 {
                y.acc[3] = c[C_R64 + 3];
            }
        }
        i += st;
    }
});

// Level y = pc.e: its terms are final once divided by y; those below T are sources, times m,
// for the terms of the row up to degree T - y.
body!(pwlevel_body, |w,
                     st,
                     pc,
                     ents,
                     ords,
                     tinfo,
                     cnt,
                     c,
                     g,
                     ov,
                     ovsrc,
                     pkey,
                     pdeg,
                     pval,
                     pstart,
                     pcum,
                     scnt,
                     sincl,
                     skey,
                     spar,
                     spi,
                     sval,
                     ckey,
                     cval,
                     cpar,
                     cpi,
                     npar,
                     npi,
                     hout,
                     bsum,
                     prow,
                     pmm,
                     hist| {
    let n = tab_n(cnt, tinfo, T_P);
    if w == 0 {
        g[G_NS] = n;
    }
    if g[G_SFLAG] == 0 {
        let y = pc.e;
        let mut i = w;
        while i < n {
            let o: &mut [u32] = unsafe { ords.index_mut(T_P as usize) };
            let slot = unsafe { *o.get_unchecked(i as usize) };
            let e: &mut [TEntN<A>] = unsafe { ents.index_mut(T_P as usize) };
            let x = unsafe { e.get_unchecked_mut(slot as usize) };
            let mut k = 0u64;
            if x.node >> CH_CB == y {
                let mut v = val::<NL, A>(x, c);
                if y > 0 {
                    let b = C_INV + 4 * y as usize;
                    v[0] = mmul(v[0], c[b], c[C_P], c[C_PINV]);
                    if NL > 1 {
                        v[1] = mmul(v[1], c[b + 1], c[C_P + 1], c[C_PINV + 1]);
                    }
                    if NL > 2 {
                        v[2] = mmul(v[2], c[b + 2], c[C_P + 2], c[C_PINV + 2]);
                    }
                    if NL > 3 {
                        v[3] = mmul(v[3], c[b + 3], c[C_P + 3], c[C_PINV + 3]);
                    }
                }
                x.acc[0] = v[0];
                x.acc[1] = v[1];
                x.acc[2] = v[2];
                if A > 3 {
                    x.acc[3] = v[3];
                }
                if y < pc.c1 && nonzero::<NL>(&v) {
                    let pid = (x.node & MASK) as usize;
                    let r = prow[pid];
                    k = pcum[(r * (pc.d + 1) + (pc.c1 - y)) as usize] as u64;
                    if k != 0 {
                        let s = i as usize;
                        skey[2 * s] = x.klo;
                        skey[2 * s + 1] = x.khi;
                        spar[s] = x.node;
                        spi[s] = r;
                        let m = load::<NL>(pmm, pid);
                        let mut u = [0u64; 4];
                        u[0] = mmul(v[0], m[0], c[C_P], c[C_PINV]);
                        if NL > 1 {
                            u[1] = mmul(v[1], m[1], c[C_P + 1], c[C_PINV + 1]);
                        }
                        if NL > 2 {
                            u[2] = mmul(v[2], m[2], c[C_P + 2], c[C_PINV + 2]);
                        }
                        if NL > 3 {
                            u[3] = mmul(v[3], m[3], c[C_P + 3], c[C_PINV + 3]);
                        }
                        store::<NL>(sval, s, &u);
                    }
                }
            }
            scnt[i as usize] = k;
            i += st;
        }
    }
});

// The terms of positive degree of each power, counted by power and degree (T = pc.c1)...
body!(pwhist_body, |w,
                    st,
                    pc,
                    ents,
                    ords,
                    tinfo,
                    cnt,
                    c,
                    g,
                    ov,
                    ovsrc,
                    pkey,
                    pdeg,
                    pval,
                    pstart,
                    pcum,
                    scnt,
                    sincl,
                    skey,
                    spar,
                    spi,
                    sval,
                    ckey,
                    cval,
                    cpar,
                    cpi,
                    npar,
                    npi,
                    hout,
                    bsum,
                    prow,
                    pmm,
                    hist| {
    let n = tab_n(cnt, tinfo, T_P);
    let mut i = w;
    while i < n {
        let x = entry_at(ents, ords, T_P, i);
        let gd = x.node >> CH_CB;
        if gd >= 1 && nonzero::<NL>(&accv(&x)) {
            let b = ((x.node & MASK) * (pc.c1 + 1) + gd) as usize;
            unsafe { atomic_i_add::<u32, DEV, RLX>(&mut hist[b], 1) };
        }
        i += st;
    }
});

// ... and put into the pool at the cursors.
body!(pwput_body, |w,
                   st,
                   pc,
                   ents,
                   ords,
                   tinfo,
                   cnt,
                   c,
                   g,
                   ov,
                   ovsrc,
                   pkey,
                   pdeg,
                   pval,
                   pstart,
                   pcum,
                   scnt,
                   sincl,
                   skey,
                   spar,
                   spi,
                   sval,
                   ckey,
                   cval,
                   cpar,
                   cpi,
                   npar,
                   npi,
                   hout,
                   bsum,
                   prow,
                   pmm,
                   hist| {
    let n = tab_n(cnt, tinfo, T_P);
    let mut i = w;
    while i < n {
        let x = entry_at(ents, ords, T_P, i);
        let gd = x.node >> CH_CB;
        if gd >= 1 && nonzero::<NL>(&accv(&x)) {
            let b = ((x.node & MASK) * (pc.c1 + 1) + gd) as usize;
            let o = unsafe { atomic_i_add::<u32, DEV, RLX>(&mut hist[b], 1) } as usize;
            pkey[2 * o] = x.klo;
            pkey[2 * o + 1] = x.khi;
            pdeg[o] = gd;
            store::<NL>(pval, o, &accv(&x));
        }
        i += st;
    }
});

entries!(k_reins_1, k_reins_2, k_reins_3, k_reins_4, reins_body);
entries!(
    k_pw_init_1,
    k_pw_init_2,
    k_pw_init_3,
    k_pw_init_4,
    pwinit_body
);
entries!(
    k_pw_level_1,
    k_pw_level_2,
    k_pw_level_3,
    k_pw_level_4,
    pwlevel_body
);
entries!(
    k_pw_hist_1,
    k_pw_hist_2,
    k_pw_hist_3,
    k_pw_hist_4,
    pwhist_body
);
entries!(k_pw_put_1, k_pw_put_2, k_pw_put_3, k_pw_put_4, pwput_body);
entry!(k_rehash, 3, 3, rehash_body);
entry!(k_rehash_4, 4, 4, rehash_body);
entries!(k_snap_1, k_snap_2, k_snap_3, k_snap_4, snap_body);
entries!(k_prop_1, k_prop_2, k_prop_3, k_prop_4, prop_body);
entries!(k_root_1, k_root_2, k_root_3, k_root_4, root_body);
entries!(k_nodes_1, k_nodes_2, k_nodes_3, k_nodes_4, nodes_body);
entries!(
    k_ch_init_1,
    k_ch_init_2,
    k_ch_init_3,
    k_ch_init_4,
    chinit_body
);
entries!(k_ch_cnt_1, k_ch_cnt_2, k_ch_cnt_3, k_ch_cnt_4, chcnt_body);
entry!(k_ch_copy, 3, 3, chcopy_body);
entry!(k_ch_copy_4, 4, 4, chcopy_body);
entries!(
    k_ch_scatter_1,
    k_ch_scatter_2,
    k_ch_scatter_3,
    k_ch_scatter_4,
    chscat_body
);
entries!(
    k_ch_emit_1,
    k_ch_emit_2,
    k_ch_emit_3,
    k_ch_emit_4,
    chemit_body
);
entries!(k_tr_src_1, k_tr_src_2, k_tr_src_3, k_tr_src_4, trsrc_body);
entries!(
    k_tr_scatter_1,
    k_tr_scatter_2,
    k_tr_scatter_3,
    k_tr_scatter_4,
    trscat_body
);

/// The scans of the counts of the sources (`g[G_NS]` of them) into `sincl`, in three passes
/// over `SCAN_WG` workgroups, each of a contiguous range: 0 sums the ranges into `bsum`, 1 (one
/// workgroup) turns those into exclusive prefix sums and writes the total into `g`, and 2 scans
/// each range from its prefix. The scans within a workgroup go through shared memory, which
/// needs no subgroup arithmetic.
#[cfg(target_arch = "spirv")]
#[spirv(compute(threads(64)))]
pub fn k_scan(
    #[spirv(workgroup_id)] wg: UVec3,
    #[spirv(local_invocation_id)] lid: UVec3,
    #[spirv(push_constant)] pc: &Pc,
    #[spirv(descriptor_set = 0, binding = 5, storage_buffer)] g: &mut [u32],
    #[spirv(descriptor_set = 0, binding = 13, storage_buffer)] scnt: &[u64],
    #[spirv(descriptor_set = 0, binding = 14, storage_buffer)] sincl: &mut [u64],
    #[spirv(descriptor_set = 0, binding = 26, storage_buffer)] bsum: &mut [u64],
    #[spirv(workgroup)] sh: &mut [u64; 64],
) {
    use spirv_std::arch::workgroup_memory_barrier_with_group_sync as sync;
    let n = g[G_NS];
    let l = lid.x as usize;
    let b = wg.x;
    let chunk = (n.div_ceil(SCAN_WG) + WG - 1) / WG * WG;
    let lo = b * chunk;
    let hi = if lo + chunk < n { lo + chunk } else { n };
    if pc.pass == 0 {
        let mut s = 0u64;
        let mut i = lo + lid.x;
        while i < hi {
            s += scnt[i as usize];
            i += WG;
        }
        sh[l] = s;
        sync();
        let mut off = 32;
        while off > 0 {
            if l < off {
                sh[l] += sh[l + off];
            }
            sync();
            off >>= 1;
        }
        if l == 0 {
            bsum[b as usize] = sh[0];
        }
    } else if pc.pass == 1 {
        // 4 block sums per thread
        let k = (SCAN_WG / WG) as usize;
        let mut x = [0u64; 4];
        let mut s = 0u64;
        let mut j = 0;
        while j < k {
            x[j] = bsum[l * k + j];
            s += x[j];
            j += 1;
        }
        sh[l] = s;
        sync();
        let mut off = 1;
        while off < 64 {
            let y = if l >= off { sh[l - off] } else { 0 };
            sync();
            sh[l] += y;
            sync();
            off <<= 1;
        }
        let mut pre = sh[l] - s;
        j = 0;
        while j < k {
            bsum[l * k + j] = pre;
            pre += x[j];
            j += 1;
        }
        if l == 63 {
            let w = sh[63];
            g[G_WLO] = w as u32;
            g[G_WHI] = (w >> 32) as u32;
            // (a scan after a failed step reads stale counts: not products)
            if g[G_SFLAG] == 0 {
                let s = (g[G_SUMWLO] as u64 | (g[G_SUMWHI] as u64) << 32) + w;
                g[G_SUMWLO] = s as u32;
                g[G_SUMWHI] = (s >> 32) as u32;
            }
        }
    } else {
        let mut carry = bsum[b as usize];
        let mut base = lo;
        while base < hi {
            let i = base + lid.x;
            let x = if i < hi { scnt[i as usize] } else { 0 };
            sh[l] = x;
            sync();
            let mut off = 1;
            while off < 64 {
                let y = if l >= off { sh[l - off] } else { 0 };
                sync();
                sh[l] += y;
                sync();
                off <<= 1;
            }
            if i < hi {
                sincl[i as usize] = carry + sh[l];
            }
            carry += sh[63];
            sync();
            base += WG;
        }
    }
}
