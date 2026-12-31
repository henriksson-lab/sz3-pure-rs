#![doc = include_str!("../README.md")]
#![forbid(unsafe_code)]
// Rust adaptation of SZ3 3.1.7 by the hdf5-pure-rust contributors.
// See LICENSE-SZ3 for attribution and redistribution terms.
mod huffman;
mod predict;
use zstd_pure_rs::prelude::{
    ZSTD_compress, ZSTD_compressBound, ZSTD_decompress, ZSTD_getErrorName, ZSTD_isError,
};

#[derive(Debug)]
pub enum Error {
    InvalidFormat(String),
    Unsupported(String),
}
impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidFormat(msg) | Self::Unsupported(msg) => f.write_str(msg),
        }
    }
}
impl std::error::Error for Error {}
pub type Result<T> = std::result::Result<T, Error>;

/// Little-endian representation of each array element.
#[derive(Clone, Copy, Debug)]
pub enum ScalarType {
    F32,
    F64,
}

/// Compression settings for one array.
#[derive(Clone, Copy, Debug)]
pub enum Sz3Mode {
    /// Maximum absolute error per value.
    Absolute(f64),
    /// Fraction of each chunk's value range.
    Relative(f64),
    Lossless,
}
fn bad(reason: &str) -> Error {
    Error::InvalidFormat(format!("SZ3: {reason}"))
}
fn unsupported(reason: &str) -> Error {
    Error::Unsupported(format!("SZ3: {reason}"))
}

struct Input<'a>(&'a [u8]);
impl<'a> Input<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let (head, tail) = self
            .0
            .split_at_checked(n)
            .ok_or_else(|| bad("truncated stream"))?;
        self.0 = tail;
        Ok(head)
    }
    fn array<const N: usize>(&mut self) -> Result<[u8; N]> {
        Ok(self.take(N)?.try_into().unwrap())
    }
    fn byte(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    fn usize(&mut self) -> Result<usize> {
        usize::try_from(u64::from_le_bytes(self.array()?)).map_err(|_| bad("length overflow"))
    }
    fn i32(&mut self) -> Result<i32> {
        Ok(i32::from_le_bytes(self.array()?))
    }
    fn double(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(self.array()?))
    }
    fn value(&mut self, width: usize) -> Result<f64> {
        if width == 4 {
            Ok(f32::from_le_bytes(self.array()?) as f64)
        } else {
            self.double()
        }
    }
}

/// Validated shape and element type for a row-major array.
#[derive(Clone, Debug)]
pub struct Layout {
    rank: usize,
    shape: [usize; 4],
    pitch: [usize; 4],
    width: usize,
    count: usize,
}
impl Layout {
    /// Validate a shape with one to four nonempty dimensions.
    pub fn new(dims: &[usize], ty: ScalarType) -> Result<Self> {
        let rank = dims.len();
        if !(1..=4).contains(&rank) {
            return Err(bad("expected one to four dimensions"));
        }
        let width = match ty {
            ScalarType::F32 => 4,
            ScalarType::F64 => 8,
        };
        let mut shape = [1; 4];
        shape[..rank].copy_from_slice(dims);
        let mut pitch = [0; 4];
        let mut count = 1usize;
        for i in (0..rank).rev() {
            pitch[i] = count;
            count = count
                .checked_mul(shape[i])
                .ok_or_else(|| bad("chunk size overflow"))?;
        }
        if count == 0 || count > u32::MAX as usize / width {
            return Err(bad("invalid element count"));
        }
        Ok(Self {
            rank,
            shape,
            pitch,
            width,
            count,
        })
    }

    /// Number of elements.
    pub fn count(&self) -> usize {
        self.count
    }
    /// Exact length of the uncompressed array in bytes.
    pub fn byte_len(&self) -> usize {
        self.count * self.width
    }
    fn round(&self, x: f64) -> f64 {
        if self.width == 4 {
            x as f32 as f64
        } else {
            x
        }
    }
    fn push(&self, out: &mut Vec<u8>, v: f64) {
        if self.width == 4 {
            out.extend((v as f32).to_le_bytes())
        } else {
            out.extend(v.to_le_bytes())
        }
    }
    fn check_dims(&self, src: &mut Input) -> Result<()> {
        for &d in &self.shape[..self.rank] {
            if src.usize()? != d {
                return Err(bad("chunk shape mismatch"));
            }
        }
        Ok(())
    }
    fn dims(&self, out: &mut Vec<u8>) {
        for &d in &self.shape[..self.rank] {
            out.extend((d as u64).to_le_bytes())
        }
    }
    fn buffer(&self) -> Result<Vec<f64>> {
        let mut data = Vec::new();
        data.try_reserve_exact(self.count)
            .map_err(|_| bad("output too large"))?;
        data.resize(self.count, 0.);
        Ok(data)
    }
}

struct Quantizer<'a> {
    bound: f64,
    radius: i32,
    unpred: Input<'a>,
    symbols: std::vec::IntoIter<i32>,
}
impl<'a> Quantizer<'a> {
    fn read(layout: &Layout, src: &mut Input<'a>) -> Result<Self> {
        if src.byte()? != 2 {
            return Err(unsupported("quantizer type"));
        }
        let bound = src.double()?;
        let radius = src.i32()?;
        let n = src.usize()?;
        if n > layout.count || radius <= 0 || !bound.is_finite() || bound <= 0. {
            return Err(bad("invalid quantizer"));
        }
        let unpred = Input(src.take(n * layout.width)?);
        let symbols = huffman::decode(src, layout.count)?.into_iter();
        Ok(Self {
            bound,
            radius,
            unpred,
            symbols,
        })
    }
    fn recover(
        &mut self,
        layout: &Layout,
        pred: f64,
        ratio: f64,
        mean: Option<f64>,
    ) -> Result<f64> {
        let mut code = self.symbols.next().ok_or_else(|| bad("missing residual"))?;
        if code == 0 {
            return self.unpred.value(layout.width);
        }
        if let Some(value) = mean {
            if code == self.radius {
                return Ok(value);
            }
            if code > self.radius {
                code -= 1
            }
        }
        if code < 0 {
            return Err(bad("negative residual code"));
        }
        Ok(layout.round(pred + 2. * f64::from(code - self.radius) * (self.bound * ratio)))
    }
    fn finish(self) -> Result<()> {
        if self.symbols.len() != 0 || !self.unpred.0.is_empty() {
            return Err(bad("unused residuals"));
        }
        Ok(())
    }
}

fn lorenzo(l: &Layout, src: &mut Input, flags: &[u8], data: &mut [f64]) -> Result<()> {
    let fast = l.rank == 3;
    if !fast {
        l.check_dims(src)?
    }
    let block = src.i32()?;
    if block <= 0 {
        return Err(bad("invalid block size"));
    }
    let block = block as usize;
    let count = l.shape.iter().map(|n| n.div_ceil(block)).product::<usize>();
    let (dims, mean, selectors) = if fast {
        let dims = src.i32()?;
        if !(1..=3).contains(&dims) {
            return Err(bad("invalid predictor rank"));
        }
        src.take(36 + 8)?; // remainder of meta_params and precision
        let use_mean = src.byte()? != 0;
        let mean = src.value(l.width)?;
        if src.usize()? != 0 {
            return Err(unsupported("regression coefficients"));
        }
        (
            dims as usize,
            use_mean.then_some(mean),
            huffman::decode(src, count)?,
        )
    } else {
        if flags[2..] != [0, 0] {
            return Err(unsupported("regression coefficients"));
        }
        let predictors = flags[0] as usize + flags[1] as usize;
        src.take(predictors)?;
        let indices = if predictors == 2 {
            if src.usize()? != count {
                return Err(bad("predictor count"));
            }
            huffman::decode(src, count)?
        } else if predictors == 1 {
            vec![flags[1] as i32; count]
        } else {
            return Err(bad("unknown predictors"));
        };
        (l.rank, None, indices)
    };
    let mut q = Quantizer::read(l, src)?;
    l.lorenzo(data, block, dims, &selectors, |pred| {
        q.recover(l, pred, 1., mean)
    })?;
    q.finish()
}

impl Layout {
    /// Decode a serial SZ3 stream and verify its dimensions against this layout.
    pub fn decompress(&self, data: &[u8]) -> Result<Vec<u8>> {
        let l = self;
        let size = self.byte_len();
        let mut stream = Input(data);
        let len = stream.usize()?;
        let tail = stream
            .0
            .len()
            .checked_sub(4)
            .ok_or_else(|| bad("missing configuration"))?;
        let config_size = u32::from_le_bytes(stream.0[tail..].try_into().unwrap()) as usize;
        let start = tail
            .checked_sub(config_size)
            .ok_or_else(|| bad("short configuration"))?;
        let mut conf = Input(&stream.0[start..tail]);
        if conf.byte()? as usize != l.rank {
            return Err(bad("invalid configuration rank"));
        }
        l.check_dims(&mut conf)?;
        if conf.usize()? != l.count {
            return Err(bad("element count mismatch"));
        }
        let algorithm = conf.byte()?;
        conf.byte()?;
        let bound = conf.double()?;
        if !bound.is_finite() || bound < 0. {
            return Err(bad("invalid error bound"));
        }
        conf.double()?;
        let flags = conf.take(4)?;
        if conf.0.len() != 25 || conf.0[24] != 0 {
            return Err(unsupported("configuration version or parallel stream"));
        }
        if len > size.saturating_mul(16).saturating_add(4096) {
            return Err(bad("oversize intermediate stream"));
        }

        let mut raw = Vec::new();
        raw.try_reserve_exact(len)
            .map_err(|_| bad("intermediate allocation failed"))?;
        raw.resize(len, 0);
        let written = ZSTD_decompress(&mut raw, &stream.0[..start]);
        if ZSTD_isError(written) {
            return Err(bad(ZSTD_getErrorName(written)));
        }
        if written != len {
            return Err(bad("intermediate size mismatch"));
        }
        if bound == 0. {
            if size != len {
                return Err(bad("lossless length"));
            }
            return Ok(raw);
        }
        let mut src = Input(&raw);
        let mut values = l.buffer()?;
        match algorithm {
            2 => {
                l.check_dims(&mut src)?;
                let block = src.i32()?;
                let method = src.i32()?;
                let order = src.i32()?;
                if block <= 0 || !matches!(method, 0 | 1) {
                    return Err(bad("invalid interpolation settings"));
                }
                let mut q = Quantizer::read(l, &mut src)?;
                l.interpolate(
                    &mut values,
                    block as usize,
                    method == 1,
                    order as usize,
                    |_, pred, ratio| q.recover(l, pred, ratio, None),
                )?;
                q.finish()?;
            }
            0 => lorenzo(l, &mut src, flags, &mut values)?,
            _ => return Err(unsupported("compression algorithm")),
        }
        let mut out = Vec::with_capacity(size);
        for x in values {
            l.push(&mut out, x)
        }
        Ok(out)
    }

    /// Compress little-endian array bytes into one serial SZ3 stream.
    pub fn compress(&self, data: &[u8], mode: Sz3Mode) -> Result<Vec<u8>> {
        let l = self;
        if data.len() != self.byte_len() {
            return Err(bad("array size mismatch"));
        }
        let mut source = Input(data);
        let mut values = l.buffer()?;
        for v in &mut values {
            *v = source.value(l.width)?
        }
        let bound = match mode {
            Sz3Mode::Lossless => 0.,
            Sz3Mode::Absolute(v) => v,
            Sz3Mode::Relative(v) => {
                if v < 0. || !v.is_finite() {
                    return Err(bad("invalid relative bound"));
                }
                let lo = values.iter().copied().fold(f64::INFINITY, f64::min);
                let hi = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                (hi - lo) * v
            }
        };
        if bound < 0. || !bound.is_finite() {
            return Err(bad("invalid bound"));
        }
        let mut raw = Vec::new();
        if bound == 0. {
            raw.extend(data)
        } else {
            // Use the linear predictor and verify the rounded reconstruction at
            // every point. Outliers and non-finite values are kept verbatim.
            let mut restored = l.buffer()?;
            let mut residuals = Vec::with_capacity(l.count);
            let mut unpredictable = Vec::new();
            l.interpolate(&mut restored, 32, false, 0, |i, pred, ratio| {
                let x = values[i];
                let eb = bound * ratio;
                let delta = ((x - pred) / (2. * eb)).round();
                let y = l.round(pred + delta * 2. * eb);
                if delta.abs() < 32768. && (x - y).abs() <= eb {
                    residuals.push(delta as i32 + 32768);
                    Ok(y)
                } else {
                    residuals.push(0);
                    unpredictable.extend_from_slice(&data[i * l.width..(i + 1) * l.width]);
                    Ok(x)
                }
            })?;
            l.dims(&mut raw);
            raw.extend(32i32.to_le_bytes());
            raw.extend([0; 8]); // linear, forward axis order
            raw.push(2);
            raw.extend(bound.to_le_bytes());
            raw.extend(32768i32.to_le_bytes());
            raw.extend(((unpredictable.len() / l.width) as u64).to_le_bytes());
            raw.extend(unpredictable);
            huffman::encode(&residuals, &mut raw);
        }
        let mut out = (raw.len() as u64).to_le_bytes().to_vec();

        let capacity = ZSTD_compressBound(raw.len());
        out.try_reserve_exact(capacity)
            .map_err(|_| bad("compression allocation failed"))?;
        out.resize(8 + capacity, 0);
        let written = ZSTD_compress(&mut out[8..], &raw, 3);
        if ZSTD_isError(written) {
            return Err(bad(ZSTD_getErrorName(written)));
        }
        out.truncate(8 + written);
        let start = out.len();
        out.push(l.rank as u8);
        l.dims(&mut out);
        out.extend((l.count as u64).to_le_bytes());
        out.extend([2, 0]); // interpolation, absolute bound
        out.extend(bound.to_le_bytes());
        out.extend(0f64.to_le_bytes());
        out.extend([1, 0, 0, 0, 0, 0]);
        out.extend(32i32.to_le_bytes());
        out.extend([1, 1]);
        for setting in [65536, 16, 16, l.rank as i32] {
            out.extend(setting.to_le_bytes());
        }
        out.push(0);
        out.extend(((out.len() - start) as u32).to_le_bytes());
        Ok(out)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn round_trip() {
        for mode in [
            Sz3Mode::Absolute(0.001),
            Sz3Mode::Relative(0.0005),
            Sz3Mode::Lossless,
        ] {
            let layout = Layout::new(&[3, 7, 9], ScalarType::F64).unwrap();
            let values: Vec<_> = (0..layout.count()).map(|i| (i as f64).cos()).collect();
            let raw: Vec<_> = values.iter().flat_map(|v| v.to_le_bytes()).collect();
            let stream = layout.compress(&raw, mode).unwrap();
            let decoded = layout.decompress(&stream).unwrap();
            if matches!(mode, Sz3Mode::Lossless) {
                assert_eq!(decoded, raw)
            }
            for (v, b) in values.iter().zip(decoded.chunks_exact(8)) {
                assert!((v - f64::from_le_bytes(b.try_into().unwrap())).abs() <= 0.001)
            }
            assert!(layout.decompress(&stream[..stream.len() / 2]).is_err());
            assert!(Layout::new(&[189], ScalarType::F64)
                .unwrap()
                .decompress(&stream)
                .is_err());
        }
    }
    #[test]
    fn short_constant_arrays() {
        for count in [1, 8, 1024] {
            let layout = Layout::new(&[count], ScalarType::F32).unwrap();
            let raw = vec![0; layout.byte_len()];
            let stream = layout.compress(&raw, Sz3Mode::Absolute(0.01)).unwrap();
            assert_eq!(layout.decompress(&stream).unwrap(), raw);
        }
    }
}
