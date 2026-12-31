# sz3-pure-rs

A pure Rust translation of part of [SZ3](https://github.com/szcompressor/SZ3),
a compressor for scientific arrays. You can set an absolute error bound,
specify a fraction of the array’s value range, or store the values losslessly.

**Early translation. Verify the results on your own data before discarding the originals.**

* 2026-12-31 — Initial translation of serial SZ3 3.1.7 for `f32` and `f64`.
  Extracted from [hdf5-pure-rust](https://github.com/henriksson-lab/hdf5-pure-rs)
  so the codec can be used independently of HDF5.

## About this LLM-mediated translation

* See [how we approach translations](https://github.com/henriksson-lab/rustification)
  and the [rewrites.bio manifesto](https://rewrites.bio/).
* See the [original SZ3 project](https://github.com/szcompressor/SZ3) for
  documentation on the algorithms and the full set of features.
* This translation is independent of the original authors. Please report
  translation bugs on the [Rust issue tracker](https://github.com/henriksson-lab/sz3-pure-rs/issues).
* Results can differ from upstream. For research, cite the original authors
  and record the exact Git commit of the Rust translation.

## Which SZ3 this follows

The translation follows [SZ3 3.1.7, commit `c49fd17`](https://github.com/szcompressor/SZ3/tree/c49fd17f2d908835c41000c1286c510046c0480e)
as bundled with [hdf5plugin 7.1.0, commit `00a289d`](https://github.com/silx-kit/hdf5plugin/tree/00a289d333d1f3f48f37ea3fc2bda4cc9c193d0c/lib/SZ3).
The bundled version adds a lossless Zstandard path for zero error bounds.
For these streams, use a reader that supports the hdf5plugin extension.
This also applies to relative compression of constant arrays.

## Status

* Supports row-major arrays with one to four dimensions, little-endian
  `f32` or `f64` elements and 64-bit little-endian stream lengths.
* Writes linear interpolation and lossless streams. The decoder also reads
  cubic interpolation and Lorenzo prediction.
* Integer data, regression predictors and parallel streams remain unsupported.

In local HDF5 interoperability tests, the decoded bytes matched h5py with
hdf5plugin on 140 arrays. The plugin also read Rust-written absolute,
relative and lossless examples.

## Installation

```toml
[dependencies]
sz3-pure-rs = { git = "https://github.com/henriksson-lab/sz3-pure-rs.git" }
```

The only direct dependency is [zstd-pure-rs](https://crates.io/crates/zstd-pure-rs).

## Library usage

The layout specifies the expected shape and type. This example checks
the absolute error of each reconstructed value.

```rust
use sz3_pure_rs::{Layout, ScalarType, Sz3Mode};

fn main() -> Result<(), sz3_pure_rs::Error> {
    let layout = Layout::new(&[8, 16], ScalarType::F32)?;
    let values: Vec<_> = (0..layout.count()).map(|i| (i as f32).sin()).collect();
    let bytes: Vec<_> = values.iter().flat_map(|x| x.to_le_bytes()).collect();
    let stream = layout.compress(&bytes, Sz3Mode::Absolute(0.001))?;
    let decoded = layout.decompress(&stream)?;

    assert_eq!(decoded.len(), bytes.len());
    for (original, chunk) in values.iter().zip(decoded.chunks_exact(4)) {
        let restored = f32::from_le_bytes(chunk.try_into().unwrap());
        assert!((f64::from(*original) - f64::from(restored)).abs() <= 0.001);
    }
    Ok(())
}
```

Run `cargo test` to check the codec and this example.

## License

See [LICENSE-SZ3](LICENSE-SZ3) for the original SZ3 license and attribution.

This product includes software produced by UChicago Argonne, LLC under Contract No. DE-AC02-06CH11357 with the Department of Energy.

## Citing

Please cite [the original SZ3 software](https://github.com/szcompressor/SZ3)
first. For reproducibility, include the [Rust repository URL](https://github.com/henriksson-lab/sz3-pure-rs)
and the commit hash returned by `git rev-parse HEAD` in your checkout.

If space permits, we also appreciate a citation to the translation paper.

> Johan Henriksson. Static analysis-guided agentic AI translation enables Rust as a full stack bioinformatics language. [arXiv:2608.13029](https://doi.org/10.48550/arXiv.2608.13029), 2026.
