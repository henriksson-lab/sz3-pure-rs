//! SZ3 3.1 integer Huffman streams. Child indices use the narrowest of
//! 8, 16 or 32 bits for the tree. Each table is stored separately.
use super::{bad, Input, Result};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

fn width(nodes: usize) -> usize {
    if nodes <= 256 {
        1
    } else if nodes <= 65536 {
        2
    } else {
        4
    }
}

pub(super) fn decode(src: &mut Input<'_>, count: usize) -> Result<Vec<i32>> {
    let base = src.i32()?;
    let n = u32::from_be_bytes(src.array()?) as usize;
    src.take(4)?; // encoder alphabet capacity
    let w = width(n);
    if n == 0 || n % 2 == 0 || n > count.saturating_mul(2) || src.byte()? != 0 {
        return Err(bad("invalid Huffman tree"));
    }
    let links = src.take(
        n.checked_mul(2 * w)
            .ok_or_else(|| bad("tree size overflow"))?,
    )?;
    let symbols = src.take(n.checked_mul(4).ok_or_else(|| bad("tree size overflow"))?)?;
    let leaves = src.take(n)?;
    let len = src.usize()?;
    let bits = src.take(len)?;
    let mut result = Vec::new();
    result
        .try_reserve_exact(count)
        .map_err(|_| bad("symbol count"))?;
    let mut bit = 0;
    for _ in 0..count {
        let mut node = 0;
        while leaves[node] == 0 {
            let byte = bits.get(bit / 8).ok_or_else(|| bad("short Huffman code"))?;
            let side = ((byte >> (7 - bit % 8)) & 1) as usize;
            bit += 1;
            let at = (side * n + node) * w;
            let mut idx = [0; 4];
            idx[..w].copy_from_slice(&links[at..at + w]);
            let next = u32::from_le_bytes(idx) as usize;
            if next <= node || next >= n {
                return Err(bad("invalid Huffman link"));
            }
            node = next;
        }
        let v = i32::from_le_bytes(symbols[node * 4..node * 4 + 4].try_into().unwrap());
        result.push(base.checked_add(v).ok_or_else(|| bad("symbol overflow"))?);
    }
    Ok(result)
}

pub(super) fn encode(values: &[i32], out: &mut Vec<u8>) {
    let mut frequencies = BTreeMap::new();
    for &v in values {
        *frequencies.entry(v).or_insert(0usize) += 1;
    }
    let mut nodes = Vec::new();
    let mut queue = BinaryHeap::new();
    for (symbol, count) in frequencies {
        queue.push(Reverse((count, nodes.len())));
        nodes.push((symbol, None));
    }
    while queue.len() > 1 {
        let Reverse((a, left)) = queue.pop().unwrap();
        let Reverse((b, right)) = queue.pop().unwrap();
        queue.push(Reverse((a + b, nodes.len())));
        nodes.push((0, Some((left, right))));
    }
    // Reverse construction order so every parent precedes its children.
    let n = nodes.len();
    let w = width(n);
    out.extend(0i32.to_le_bytes());
    out.extend((n as u32).to_be_bytes());
    out.extend(32768u32.to_be_bytes());
    out.push(0);
    let mut codes = BTreeMap::new();
    let mut paths = vec![Vec::<u8>::new(); n];
    let mut links = vec![0; 2 * w * n];
    for (i, &(symbol, children)) in nodes.iter().rev().enumerate() {
        if let Some((a, b)) = children {
            for (side, child) in [a, b].into_iter().enumerate() {
                let at = (side * n + i) * w;
                let index = n - 1 - child;
                links[at..at + w].copy_from_slice(&index.to_le_bytes()[..w]);
                paths[index] = paths[i].clone();
                paths[index].push(side as u8);
            }
        } else {
            codes.insert(symbol, std::mem::take(&mut paths[i]));
        }
    }
    out.extend(links);
    for &(symbol, _) in nodes.iter().rev() {
        out.extend(symbol.to_le_bytes());
    }
    out.extend(
        nodes
            .iter()
            .rev()
            .map(|(_, children)| u8::from(children.is_none())),
    );
    let pos = out.len();
    out.extend([0; 8]);
    let mut bit = 0;
    for v in values {
        for b in &codes[v] {
            if bit % 8 == 0 {
                out.push(0)
            }
            out[pos + 8 + bit / 8] |= b << (7 - bit % 8);
            bit += 1;
        }
    }
    let bytes = (out.len() - pos - 8) as u64;
    out[pos..pos + 8].copy_from_slice(&bytes.to_le_bytes());
}
