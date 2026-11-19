//! The layout the GPU kernels and the host share: the table entries, the push constants, the
//! bindings and the indices into the buffers of flags and constants.
//!
//! This file is compiled into both the crate and the kernel crate (`gpu-kernels/`, which
//! includes it by path), so it only uses `core`.

/// The bits of a scratch table's node that hold the curve within its batch; the degree of the
/// term is above them.
pub const CH_CB: u32 = 20;
/// The tables of the descriptor arrays: the degree tables `0..=MAX_D`, then the two scratch
/// tables of the leaves and the slot an old table moves to while it is rehashed.
pub const MAXT: u32 = 64;
pub const MAX_D: u32 = 59;
/// The table of the powers being computed.
pub const T_P: u32 = 60;
pub const T_SA: u32 = 61;
pub const T_SB: u32 = 62;
pub const T_TMP: u32 = 63;
/// No power: the curve's exponent on the row is zero.
pub const NONE: u32 = u32::MAX;
/// The most items the overflow buffer holds, fewer when the device's buffers are smaller
/// (the kernels read the capacity from `c[C_OVCAP]`).
pub const OVCAP: u32 = 1 << 22;
/// u64 words per overflow item: key lo, key hi, node | degree << 32, then four values.
pub const OV_W: usize = 7;
/// The workgroup size of every kernel.
pub const WG: u32 = 64;
/// The workgroups of the scans.
pub const SCAN_WG: u32 = 256;

/// The most slots a lookup probes, and the most times a lane looks again at a slot being
/// written or retries an atomic correction, before it gives up and raises `G_FATAL`: a bug
/// then fails fast instead of keeping the GPU busy for minutes (and the display with it).
pub const MAX_PROBES: u64 = 1 << 12;
pub const MAX_SPINS: u32 = 1 << 20;
/// `G_FATAL` codes: the overflow buffer is full; a rehash lost an entry; a lookup gave up.
pub const FATAL_OVERFLOW: u32 = 1;
pub const FATAL_REHASH: u32 = 2;
pub const FATAL_PROBE: u32 = 3;

/// The words of the buffer of flags and counters (`g`).
pub const G_OVN: usize = 0;
pub const G_FATAL: usize = 1;
pub const G_SFLAG: usize = 2;
pub const G_NSNAP: usize = 3;
pub const G_NCUR: usize = 4;
/// The number of sources of the products.
pub const G_NS: usize = 5;
/// The number of products (low and high word), written by the scan.
pub const G_WLO: usize = 6;
pub const G_WHI: usize = 7;
/// The most entries a scratch table had in a batch of leaves.
pub const G_PEAK: usize = 8;
/// Statistics: the sum of the sources' counts over the steps of the leaves, and of the
/// products of the scans (low and high word).
pub const G_SUMN: usize = 9;
pub const G_SUMWLO: usize = 10;
pub const G_SUMWHI: usize = 11;
pub const G_SUMNHI: usize = 12;
/// The overflow items by degree, `MAXT` words.
pub const G_OVD: usize = 16;
pub const G_LEN: usize = G_OVD + MAXT as usize;

/// The words of the buffer of constants (`c`): the primes, $-p^{-1} \bmod 2^{64}$ and
/// $2^{64} \bmod p$, four of each, then the mask of the high word of the keys (zero for keys
/// of 64 bits).
pub const C_P: usize = 0;
pub const C_PINV: usize = 4;
pub const C_R64: usize = 8;
pub const C_HIMASK: usize = 12;
/// The capacity of the overflow buffer.
pub const C_OVCAP: usize = 13;
/// The inverses of the integers up to `MAX_D`, four lanes each.
pub const C_INV: usize = 16;
pub const C_LEN: usize = C_INV + 4 * (MAX_D as usize + 1);

/// A table entry: the key (a level hash of up to 128 bits), the node, the state of the slot
/// and the accumulators, raw sums congruent to the value modulo each prime: `A` of them, 3 for up to three primes (48 bytes) and 4 for four (56). The
/// state is `epoch << 2 | 1` while the slot is being written and `epoch << 2 | 2` once it is
/// ready, and a slot of another epoch is empty: the degree tables have epoch 0 (an all-zero
/// table is empty), and the scratch tables a new one each time they are reused, which
/// empties them without touching them.
#[repr(C)]
#[derive(Copy, Clone)]
pub struct TEntN<const A: usize> {
    pub klo: u64,
    pub khi: u64,
    pub node: u32,
    pub state: u32,
    pub acc: [u64; A],
}

/// The entries for up to three primes, and for four.
pub type TEnt = TEntN<3>;
pub type TEnt4 = TEntN<4>;

/// The capacity of a table and the count at which it is full.
#[repr(C)]
#[derive(Copy, Clone, Default)]
pub struct TabInfo {
    pub cap: u64,
    pub lim: u32,
    pub pad: u32,
}

/// The push constants.
#[repr(C)]
#[derive(Copy, Clone, Default)]
pub struct Pc {
    pub w0: u64,
    pub w1: u64,
    pub n: u32,
    /// The degree.
    pub e: u32,
    /// The first curve of the batch.
    pub c0: u32,
    pub c1: u32,
    /// The index of the leaf row.
    pub r: u32,
    /// The maximum degree.
    pub d: u32,
    pub ts: u32,
    pub ts2: u32,
    /// The capacity of the curve arrays, the stride of `cpi`.
    pub ncap: u32,
    /// The number of leaf rows.
    pub nrow: u32,
    /// The scan's pass.
    pub pass: u32,
    /// The epoch of the scratch table written to: its slots of another epoch are empty.
    pub ep: u32,
}

/// The bindings of descriptor set 0: two arrays of `MAXT` buffers, then single buffers.
pub const B_ENTS: u32 = 0;
pub const B_ORDS: u32 = 1;
pub const B_TINFO: u32 = 2;
pub const B_CNT: u32 = 3;
pub const B_C: u32 = 4;
pub const B_G: u32 = 5;
pub const B_OV: u32 = 6;
pub const B_OVSRC: u32 = 7;
pub const B_PKEY: u32 = 8;
pub const B_PDEG: u32 = 9;
pub const B_PVAL: u32 = 10;
pub const B_PSTART: u32 = 11;
pub const B_PCUM: u32 = 12;
pub const B_SCNT: u32 = 13;
pub const B_SINCL: u32 = 14;
pub const B_SKEY: u32 = 15;
pub const B_SPAR: u32 = 16;
pub const B_SPI: u32 = 17;
pub const B_SVAL: u32 = 18;
pub const B_CKEY: u32 = 19;
pub const B_CVAL: u32 = 20;
pub const B_CPAR: u32 = 21;
pub const B_CPI: u32 = 22;
pub const B_NPAR: u32 = 23;
pub const B_NPI: u32 = 24;
pub const B_HOUT: u32 = 25;
pub const B_BSUM: u32 = 26;
/// The powers being computed: the row and the exponent (in lanes) of each.
pub const B_PROW: u32 = 27;
pub const B_PMM: u32 = 28;
/// Their terms by power and degree, then the cursors where they go in the pool.
pub const B_HIST: u32 = 29;
pub const NB: u32 = 30;
