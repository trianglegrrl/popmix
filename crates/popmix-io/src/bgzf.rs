//! BGZF, decompressed in parallel.
//!
//! From the SAM/BAM format specification (section 4.1, "The BGZF
//! compression format"): a BGZF file is a series of gzip members of at most
//! 64 KiB, each holding its own compressed size in a `BC` extra subfield
//! and ending with the CRC-32 and length of its data. The members are
//! independent, so a batch of them is read in turn and decompressed on the
//! thread pool, and their data handed on in file order. bgzip and htslib
//! write .vcf.gz and .vcf.bgz files this way.

use std::io::{self, Read};

use flate2::read::DeflateDecoder;
use flate2::Crc;
use rayon::prelude::*;

/// Members decompressed together (up to 16 MiB of data).
const BATCH: usize = 256;
/// The fixed part of a gzip member's header: ID1 ID2 CM FLG MTIME(4) XFL OS
/// XLEN(2).
const FIXED: usize = 12;

/// Whether `head` (a file's first bytes) starts a BGZF member: gzip,
/// deflate, with an extra field holding the `BC` subfield.
pub(crate) fn is_bgzf(head: &[u8]) -> bool {
    if head.len() < FIXED || head[..4] != [0x1f, 0x8b, 8, 4] {
        return false;
    }
    let xlen = usize::from(u16::from_le_bytes([head[10], head[11]]));
    match head.get(FIXED..FIXED + xlen) {
        Some(extra) => bsize(extra).is_some(),
        None => false,
    }
}

/// The member size less one, from the `BC` subfield of an extra field.
fn bsize(mut extra: &[u8]) -> Option<usize> {
    while extra.len() >= 4 {
        let len = usize::from(u16::from_le_bytes([extra[2], extra[3]]));
        let data = extra.get(4..4 + len)?;
        if extra[..2] == *b"BC" && len == 2 {
            return Some(usize::from(u16::from_le_bytes([data[0], data[1]])));
        }
        extra = &extra[4 + len..];
    }
    None
}

fn invalid(what: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, what.into())
}

/// Reads the data of a BGZF stream, decompressing it in batches of members
/// on the thread pool.
pub(crate) struct BgzfReader<R> {
    inner: R,
    out: Vec<u8>,
    pos: usize,
    /// Members read so far, for errors.
    members: usize,
}

impl<R: Read> BgzfReader<R> {
    pub(crate) fn new(inner: R) -> Self {
        BgzfReader {
            inner,
            out: Vec::new(),
            pos: 0,
            members: 0,
        }
    }

    /// The next member's bytes, whole, or None at the end of the stream.
    fn next_member(&mut self) -> io::Result<Option<Vec<u8>>> {
        let mut fixed = [0u8; FIXED];
        let mut got = 0;
        while got < FIXED {
            match self.inner.read(&mut fixed[got..])? {
                0 if got == 0 => return Ok(None),
                0 => return Err(invalid(self.truncated())),
                n => got += n,
            }
        }
        if fixed[..4] != [0x1f, 0x8b, 8, 4] {
            return Err(invalid(format!(
                "BGZF block {} is not a gzip member with an extra field",
                self.members + 1
            )));
        }
        let xlen = usize::from(u16::from_le_bytes([fixed[10], fixed[11]]));
        let mut member = fixed.to_vec();
        member.resize(FIXED + xlen, 0);
        self.read_into(&mut member[FIXED..])?;
        let size = bsize(&member[FIXED..]).ok_or_else(|| {
            invalid(format!(
                "BGZF block {} has no BC size subfield (a gzip file that is not BGZF?)",
                self.members + 1
            ))
        })? + 1;
        if size < FIXED + xlen + 8 {
            return Err(invalid(format!(
                "BGZF block {} is smaller than its header",
                self.members + 1
            )));
        }
        let header = member.len();
        member.resize(size, 0);
        self.read_into(&mut member[header..])?;
        self.members += 1;
        Ok(Some(member))
    }

    fn read_into(&mut self, buf: &mut [u8]) -> io::Result<()> {
        let message = self.truncated();
        self.inner.read_exact(buf).map_err(|e| match e.kind() {
            io::ErrorKind::UnexpectedEof => invalid(message),
            _ => e,
        })
    }

    fn truncated(&self) -> String {
        format!("the file ends inside BGZF block {}", self.members + 1)
    }

    /// Read and decompress the next batch of members into `out`; false at
    /// the end of the stream.
    fn refill(&mut self) -> io::Result<bool> {
        let mut batch = Vec::with_capacity(BATCH);
        while batch.len() < BATCH {
            match self.next_member()? {
                Some(m) => batch.push((self.members, m)),
                None => break,
            }
        }
        if batch.is_empty() {
            return Ok(false);
        }
        let data: Vec<Vec<u8>> = batch
            .par_iter()
            .map(|(number, m)| inflate(*number, m))
            .collect::<io::Result<_>>()?;
        self.out.clear();
        self.pos = 0;
        for d in data {
            self.out.extend_from_slice(&d);
        }
        Ok(true)
    }
}

/// The data of BGZF member `number` (1-based), checked against its CRC-32
/// and length.
fn inflate(number: usize, member: &[u8]) -> io::Result<Vec<u8>> {
    let xlen = usize::from(u16::from_le_bytes([member[10], member[11]]));
    let (body, tail) = member.split_at(member.len() - 8);
    let crc = u32::from_le_bytes([tail[0], tail[1], tail[2], tail[3]]);
    let isize = u32::from_le_bytes([tail[4], tail[5], tail[6], tail[7]]);
    let mut data = Vec::with_capacity(isize as usize);
    DeflateDecoder::new(&body[FIXED + xlen..])
        .read_to_end(&mut data)
        .map_err(|e| invalid(format!("BGZF block {number}: {e}")))?;
    let mut check = Crc::new();
    check.update(&data);
    if data.len() != isize as usize || check.sum() != crc {
        return Err(invalid(format!(
            "BGZF block {number} fails its CRC-32 or length check (a damaged file?)"
        )));
    }
    Ok(data)
}

impl<R: Read> Read for BgzfReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        while self.pos == self.out.len() {
            if !self.refill()? {
                return Ok(0);
            }
        }
        let n = buf.len().min(self.out.len() - self.pos);
        buf[..n].copy_from_slice(&self.out[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

#[cfg(test)]
pub(crate) mod tests;
