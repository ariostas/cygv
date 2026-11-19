# The GPU extraction

With the cargo feature `gpu`, the extraction stage of the modular pipeline (the coefficients of
the instanton series, curve by curve along the tree of the charge rows) can run on a GPU through
Vulkan. It is a port of the HIP tree extraction of cgv (`gtree.cuh`) with the kernels written in
Rust ([rust-gpu](https://github.com/Rust-GPU/rust-gpu)) and the host on
[ash](https://crates.io/crates/ash). The GV and GW invariants are the same as on the CPU; any
case it does not cover, and any failure, runs on the CPU instead.

This guide covers the requirements, how to run and test it, what to expect, and what to try when
something goes wrong.

## Requirements

- A Vulkan 1.2 driver with `shaderInt64`, `shaderBufferInt64Atomics`, `vulkanMemoryModel` with
  `vulkanMemoryModelDeviceScope`, `runtimeDescriptorArray`, subgroup ballots in compute shaders,
  at least 158 storage buffers per stage, and storage buffers of at least 64 MB. Desktop GPUs have
  all of them:
  - NVIDIA: the proprietary driver, any recent branch (525 or later is known to have
    Vulkan 1.3 with these features). Check with `vulkaninfo --summary`.
  - AMD: Mesa's RADV (tested: RX 7900 GRE, Mesa 26.1) or AMDVLK.
  - Intel: Mesa's ANV on Xe and Arc (64-bit atomics are needed; older iGPUs lack them).
- The Vulkan loader (`libvulkan.so.1`) where the dynamic linker finds it. Nothing else: the
  kernels are compiled to SPIR-V ahead of time and embedded in the crate.
- Device memory: the tables take about as much as the CPU extraction's peak memory, a few GB for
  the larger benchmark models (h11_10 at degree 24 peaks near 7 GB on the GPU).

The device is checked when the extraction first runs; a missing feature is logged with its name
and the extraction runs on the CPU.

What it covers: threefolds (series of one component), keys of up to 128 bits (level hashes of 64
or 128 bits), one to four primes per pass, degrees up to 59, without target points or the
certifier's bound pass. n-folds, wider keys, targets and the certifier stay on the CPU.

## Building and running

```bash
cargo build --release --features gpu
target/release/cygv -f benches/data/h11_9.yaml -d 28 -j 16 --verify off --gpu -v
```

`--gpu` (or `CYGV_GPU=1`) turns it on for every document; in Rust, set
`options.tuning.extraction.gpu = true`. Building needs only a stable Rust toolchain.

### Did it run on the GPU?

Run with `-v`. These lines (from the AMD card) say it did:

```
[     0.07s] gpu: device 0, AMD Radeon RX 7900 GRE (RADV NAVI31) (radv Mesa 26.1.8, Vulkan 1.4), subgroups of 32
[     5.40s] gpu extraction in 2.53s; host: curves 0.12s, powers 0.08s; ...; GPU 1.85s in 617 submits (...): scatter 0.50s/227 leaf emit 0.30s/195 ...
```

The first names the device, its driver and Vulkan version; the second comes once per pass and
gives the GPU time of each phase (from timestamp queries). A fallback is a warning instead:

```
[     0.03s] gpu: no suitable device (device 0 (...): missing shaderBufferInt64Atomics); extracting on the CPU
```

Without `-v` nothing is printed either way.

## Testing

The unit test runs the extraction on the GPU and on the CPU for three models at low degree, with
one to four primes per pass, 64- and 128-bit level hashes and trees of one to three rows, and
compares the invariants. Without a device it is skipped; `CYGV_GPU_REQUIRE=1` makes that a
failure:

```bash
CYGV_GPU_REQUIRE=1 cargo test --release --features gpu --lib gpu
```

`gpu::tests::test_kernels_up_to_date`, in the same run, checks that the embedded SPIR-V was built
from the kernel sources as they are.

Comparing the command line's output with and without `--gpu` checks larger cases; the files must
be identical:

```bash
for d in 16 22 28; do
  target/release/cygv -f benches/data/h11_9.yaml -d $d -j 16 --verify off -o cpu_$d.yaml
  target/release/cygv -f benches/data/h11_9.yaml -d $d -j 16 --verify off --gpu -v -o gpu_$d.yaml
  cmp cpu_$d.yaml gpu_$d.yaml && echo "degree $d: same"
done
```

The four large cases checked on the AMD card: h11_8 at degree 30, h11_9 at 28, h11_10 at 24 and
h11_11 at 28 (and every point of the table below).

## Benchmarks

```bash
for md in h11_9:28 h11_8:30 h11_10:24 h11_11:28; do
  m=${md%:*}; d=${md#*:}
  /usr/bin/time -f "cpu %e s" target/release/cygv -f benches/data/$m.yaml -d $d -j 16 --verify off -o /dev/null
  /usr/bin/time -f "gpu %e s" target/release/cygv -f benches/data/$m.yaml -d $d -j 16 --verify off --gpu -o /dev/null
done
```

With `-vv`, the extraction of the last pass is the time between its `extraction of` and
`multicover` lines; the rest (cone data, the probe pass, period, instanton, multicover, lift and
output) is the CPU's either way.

Reference, AMD Radeon RX 7900 GRE (RADV) and Ryzen 9700X, 16 threads, release build, best of two:
wall time / extraction time in seconds, and cgv's HIP tree extraction on the same card.

| model, degree | CPU | `--gpu` | cgv HIP |
|---|---|---|---|
| h11_9 24 | 1.56 / 0.87 | 1.12 / 0.42 | 0.89 / 0.42 |
| h11_9 28 | 9.59 / 7.07 | 5.00 / 2.53 | 4.10 / 2.50 |
| h11_9 32 | 65.5 / 55.7 | 26.1 / 16.8 | 19.0 / 13.7 |
| h11_8 30 | 16.8 / 13.4 | 9.12 / 5.82 | 8.25 / 7.18 |
| h11_10 24 | 39.0 / 32.1 | 18.0 / 11.6 | 14.8 / 10.2 |
| h11_11 28 | 17.0 / 13.0 | 9.19 / 5.25 | 5.78 / 4.43 |

The remaining difference to cgv's totals is mostly in the stages outside the extraction.

## Environment variables

| variable | effect |
|---|---|
| `CYGV_GPU=1` | as `--gpu` (command line only) |
| `CYGV_GPU_DEVICE` | the device, by its index in the Vulkan device list or a part of its name (case-insensitive). By default the first discrete GPU, then integrated or virtual ones; CPU implementations (lavapipe, llvmpipe, SwiftShader) only when named here |
| `CYGV_GPU_SUBGROUP32=0` | do not request subgroups of 32 lanes for the leaf kernels (they are requested only where the device supports subgroup size control) |
| `CYGV_GPU_TIMEOUT` | seconds one submit may take before the extraction gives up and runs on the CPU (default 60) |
| `CYGV_GPU_REQUIRE=1` | the unit test fails instead of skipping without a device |
| `VK_ICD_FILENAMES`, `VK_LOADER_DEBUG=error,warn` | the Vulkan loader's: pick a driver, show why one does not load |

## When something goes wrong

- **It falls back to the CPU.** The warning says why: a missing feature, no device (is the loader
  found? `vulkaninfo --summary`), or a CPU device that was not named.
- **Several devices.** Pick one with `CYGV_GPU_DEVICE=1` or `CYGV_GPU_DEVICE=nvidia`.
- **Wrong or slow results with subgroup size control.** Try `CYGV_GPU_SUBGROUP32=0`.
- **A run stops with a timeout, or "a lookup probed or waited too long".** That is a bug in the
  kernels or the driver, stopped by the bounds on every loop; the CPU finishes the run. Please
  report it with the `-vv` log. On a GPU that also drives the display, a stuck kernel can freeze
  the desktop until the driver resets the GPU: test new drivers on small cases first
  (`benches/data/h11_8.yaml` at degree 12).
- **Out of device memory.** Allocation failures fall back to the CPU; lower the degree, or use the
  CPU's `--low-memory`.
- **Without a GPU**, Mesa's lavapipe (a CPU implementation of Vulkan) runs everything, slowly:
  `VK_ICD_FILENAMES=/path/to/lvp_icd.x86_64.json CYGV_GPU_DEVICE=llvmpipe`. It is a portability
  check: the unit test passes there too.

## Rebuilding the kernels

The kernels are in `gpu-kernels/`, a crate of their own outside the workspace, and the compiled
SPIR-V is checked in as `src/gpu/kernels.spv`. After changing `gpu-kernels/src/lib.rs` or
`src/gpu/abi.rs` (the layout shared with the host):

```bash
cargo install cargo-gpu --version 0.11.0 --locked
gpu-kernels/build.sh
```

cargo-gpu installs the toolchain rust-gpu 0.11 needs (`nightly-2026-08-15`, with
`rustc_codegen_spirv`) on first use. The script passes each SPIR-V capability with a flag of its
own (`Int64`, `Int64Atomics`, `VulkanMemoryModel`, `VulkanMemoryModelDeviceScope`,
`RuntimeDescriptorArray`, `GroupNonUniform`, `GroupNonUniformBallot`), copies the result to
`src/gpu/kernels.spv` and records the hashes of the sources and of the result in
`src/gpu/kernels.sha256`, which `test_kernels_up_to_date` checks. The build is reproducible: a
clean rebuild gives the same bytes.
