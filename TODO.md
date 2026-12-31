# TODO: feature parity with SZ3 3.1.7

Handoff notes from a comparison on 2026-12-31 of this crate with upstream
[SZ3 commit `c49fd17`](https://github.com/szcompressor/SZ3/tree/c49fd17f2d908835c41000c1286c510046c0480e).
The crate covers **part** of SZ3. Paths starting with `include/` or `tools/`
are in the upstream repository.

## Verified state

Run `cargo test` and `interop/run.sh`. The second builds upstream and exchanges
streams both ways (about 25 s; needs network, g++ with OpenMP, libzstd headers).

- C++ to Rust: 218 of 324 streams decode byte-identically to upstream. The other
  106 are rejected with an error. No wrong output and no panics.
- Rust to C++: all 8 streams decode within the absolute error bound.
- `interop/run.sh` fails on wrong output, a panic or an exceeded bound. It only
  *lists* rejected streams, so check the table after adding a feature.
- Not tested: hdf5plugin (whose bundled SZ3 adds the lossless path for zero
  bounds), integer streams, and 4D second-order regression.

## Coverage

| Upstream feature | Decode | Encode |
|---|---|---|
| 1-4 dimensions, `f32`/`f64` | yes | yes |
| Linear interpolation | yes | yes (block size 32, axis order 0 only) |
| Cubic interpolation, other axis orders and block sizes | yes | no |
| Lorenzo, 1st and 2nd order | yes | no |
| Regression, 1st and 2nd order | no | no |
| `ALGO_INTERP_LORENZO` (default, automatic selection) | yes | no |
| Integer types, 8-64 bit | no | no |
| OpenMP streams | no | no |
| Configurable quantization bin count | yes | no (65536) |
| Error bounds `ABS`, `REL` | n/a | yes |
| Error bounds `PSNR`, `NORM`, `ABS_AND_REL`, `ABS_OR_REL` | n/a | no |

`Layout::new` also rejects arrays over about 4 GiB.

## Tasks, in suggested order

### 1. Decode everything the main API writes

- [ ] **First-order regression.** Highest priority: upstream enables it by
  default in `ALGO_LORENZO_REG`, and 22 of 24 such test streams are rejected.
  There are two separate formats:
  - 3D without `regression2`: `include/SZ3/frontend/SZFastFrontend.hpp`,
    `include/SZ3/predictor/MetaRegressionPredictor.hpp` and
    `include/SZ3/utils/MetaDef.hpp`. When `reg_count` is nonzero, the
    coefficients sit between the block indicators and the quantizer.
  - All other cases: `include/SZ3/frontend/SZGeneralFrontend.hpp`,
    `include/SZ3/predictor/RegressionPredictor.hpp` and `ComposedPredictor.hpp`.
- [ ] **Second-order regression:** `PolyRegressionPredictor.hpp` and
  `PolyRegressionCoeffAux.hpp`. In `src/lib.rs`, `lorenzo()` sets
  `fast = l.rank == 3`, but upstream uses the general format in 3D when
  `regression2` is set (`flags[3]`). Such streams now fail with the misleading
  error "invalid predictor rank".
- [ ] **OpenMP streams:** `include/SZ3/api/impl/SZImplOMP.hpp`. The payload is an
  `i32` thread count, one saved config per thread, one `u64` size per thread,
  then the sub-streams (without config trailers). Thread `t` of `n` covers
  `t*d0/n .. (t+1)*d0/n` along the first axis. Decoding can be serial.
- [ ] **Integer types.** Add `ScalarType` variants. Values currently pass through
  `f64`, which cannot represent every 64-bit integer, and C++ integer division
  and truncation in the predictors must be matched. Extend `interop/gen.cpp`.

### 2. Error-bound modes

- [ ] Port `calAbsErrorBound` from `include/SZ3/utils/Statistic.hpp`:
  - `PSNR`: `range * 10^(-(psnr + 10*log10(1 - 2/3 * 0.99)) / 20)`
  - `NORM`: `sqrt(3 / count) * norm`
  - `ABS_AND_REL`: `min(abs, rel * range)`
  - `ABS_OR_REL`: `max(abs, rel * range)`

### 3. Encoder

- [ ] Expose cubic interpolation, axis order, block size and bin count.
  `Layout::interpolate` already implements the traversal for both directions.
- [ ] Lorenzo encoding, then regression encoding.
- [ ] Automatic selection: `SZ_compress_Interp_lorenzo` in
  `include/SZ3/api/impl/SZInterp.hpp`, with `utils/Extraction.hpp` (sampling)
  and `utils/QuantOptimizatioin.hpp` (sic). This should bring compression ratios
  closer to upstream; ratios have not been measured.
- [ ] OpenMP-format encoding, if wanted.

### 4. Tools and interfaces, if a drop-in replacement is wanted

- [ ] `sz3` command line, INI config files and distortion statistics (`tools/sz3`)
- [ ] C API (`tools/sz3c`)
- [ ] Python wrapper (`tools/pysz`)
- [ ] HDF5 filter (`tools/H5Z-SZ3`)
- [ ] `mdz`, the molecular dynamics compressor (`tools/mdz`)
- [ ] Modular C++ parts the main API does not use: arithmetic and run-length
  encoders, truncation compressor, wavelet and transpose preprocessors

### 5. Documentation and tests

- [ ] List the missing error-bound modes and tools in the README Status section.
- [ ] Add small upstream-written streams as fixtures: `cargo test` currently
  checks Rust only against itself.

## Pitfalls

- Match floating-point rounding: `f32` data is rounded after each operation via
  `Layout::round`, and the order of additions matters.
- Keep rejecting unsupported or malformed streams with an error. The crate uses
  `#![forbid(unsafe_code)]` and checks sizes before allocating.
