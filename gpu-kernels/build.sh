#!/usr/bin/env bash
# Compiles the kernels to ../src/gpu/kernels.spv with rust-gpu 0.11 through cargo-gpu 0.11.0
# (`cargo install cargo-gpu --version 0.11.0 --locked`), which installs the nightly toolchain
# and rustc_codegen_spirv it needs (nightly-2026-08-15) on first use. Each SPIR-V capability
# needs a flag of its own. CARGO_GPU may point to the cargo-gpu executable.
#
# It also records the SHA-256 of the kernel sources and of the result in
# ../src/gpu/kernels.sha256, which `gpu::tests::test_kernels_up_to_date` (feature `gpu`)
# checks, so that a change to the kernels or to the shared layout without a rebuild fails the
# tests.
set -euo pipefail
cd "$(dirname "$0")"
CARGO_GPU=${CARGO_GPU:-cargo-gpu}
"$CARGO_GPU" build --shader-crate . --output-dir spv --auto-install-rust-toolchain \
  --capabilities Int64 --capabilities Int64Atomics --capabilities VulkanMemoryModel \
  --capabilities VulkanMemoryModelDeviceScope --capabilities RuntimeDescriptorArray \
  --capabilities GroupNonUniform --capabilities GroupNonUniformBallot \
  --extensions SPV_EXT_descriptor_indexing "$@"
cp spv/cygv_gpu_kernels.spv ../src/gpu/kernels.spv
cd ..
sha256sum gpu-kernels/src/lib.rs src/gpu/abi.rs gpu-kernels/Cargo.toml gpu-kernels/Cargo.lock \
  src/gpu/kernels.spv > src/gpu/kernels.sha256
