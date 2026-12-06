use super::*;
use flate2::write::{DeflateEncoder, GzEncoder};
use flate2::Compression;
use std::io::Write;

/// `data` as BGZF, in members of at most `chunk` bytes, with bgzip's empty
/// end-of-file member.
pub(crate) fn bgzf(data: &[u8], chunk: usize) -> Vec<u8> {
    let mut out = Vec::new();
    let mut member = |piece: &[u8]| {
        let mut enc = DeflateEncoder::new(Vec::new(), Compression::default());
        enc.write_all(piece).unwrap();
        let cdata = enc.finish().unwrap();
        let size = u16::try_from(FIXED + 6 + cdata.len() + 8 - 1).unwrap();
        out.extend_from_slice(&[
            0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0,
        ]);
        out.extend_from_slice(&size.to_le_bytes());
        out.extend_from_slice(&cdata);
        let mut crc = Crc::new();
        crc.update(piece);
        out.extend_from_slice(&crc.sum().to_le_bytes());
        out.extend_from_slice(&u32::try_from(piece.len()).unwrap().to_le_bytes());
    };
    for piece in data.chunks(chunk) {
        member(piece);
    }
    member(&[]);
    out
}

fn text(n: usize) -> Vec<u8> {
    (0..n)
        .flat_map(|i| format!("line {i}\n").into_bytes())
        .collect()
}

fn read_all(bytes: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    BgzfReader::new(bytes).read_to_end(&mut out)?;
    Ok(out)
}

#[test]
fn members_across_several_batches_read_back_in_order() {
    let data = text(100_000);
    let file = bgzf(&data, 1000);
    assert!(data.len() / 1000 > 2 * BATCH);
    assert_eq!(read_all(&file).unwrap(), data);
}

#[test]
fn bgzf_is_told_from_plain_gzip_and_text() {
    assert!(is_bgzf(&bgzf(b"x", 10)));
    let mut gz = GzEncoder::new(Vec::new(), Compression::default());
    gz.write_all(b"x").unwrap();
    assert!(!is_bgzf(&gz.finish().unwrap()));
    assert!(!is_bgzf(b"##fileformat=VCFv4.2\n"));
}

#[test]
fn a_truncated_file_is_refused() {
    let file = bgzf(&text(1000), 500);
    let err = read_all(&file[..file.len() - 40]).unwrap_err();
    assert!(err.to_string().contains("ends inside BGZF block"), "{err}");
}

#[test]
fn a_damaged_member_is_refused() {
    let mut file = bgzf(&text(1000), 500);
    // the first member's CRC-32: its size, then 8 bytes back from there
    let size = usize::from(u16::from_le_bytes([file[16], file[17]])) + 1;
    file[size - 8] ^= 0xff;
    let err = read_all(&file).unwrap_err();
    assert!(
        err.to_string().contains("BGZF block 1 fails its CRC-32"),
        "{err}"
    );
}

#[test]
fn a_plain_gzip_member_after_bgzf_is_refused() {
    let mut file = bgzf(b"abc", 10);
    let mut gz = GzEncoder::new(Vec::new(), Compression::default());
    gz.write_all(b"def").unwrap();
    file.extend(gz.finish().unwrap());
    let err = read_all(&file).unwrap_err();
    assert!(err.to_string().contains("BGZF block 3"), "{err}");
}

/// bgzip's end-of-file member, as the SAM/BAM specification (section
/// 4.1.2) gives it.
const SPEC_EOF: [u8; 28] = [
    0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0,
    0, 0,
];

fn written(data: &[u8], batch: usize, pieces: usize) -> Vec<u8> {
    let mut w = BgzfWriter::with_batch(Vec::new(), batch);
    for piece in data.chunks(data.len().div_ceil(pieces).max(1)) {
        w.write_all(piece).unwrap();
    }
    w.finish().unwrap()
}

#[test]
fn what_is_written_over_several_batches_reads_back() {
    let data = text(200_000);
    assert!(data.len() > 3 * 4 * BLOCK_DATA);
    assert_eq!(read_all(&written(&data, 4, 7)).unwrap(), data);
}

#[test]
fn what_is_written_is_bgzf_ending_with_the_eof_member() {
    let file = written(&text(20_000), 4, 3);
    assert!(is_bgzf(&file));
    assert_eq!(file[file.len() - 28..], SPEC_EOF);
}

#[test]
fn what_is_written_reads_as_plain_gzip() {
    let data = text(50_000);
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(&written(&data, 2, 5)[..])
        .read_to_end(&mut out)
        .unwrap();
    assert_eq!(out, data);
}

#[test]
fn nothing_written_is_the_eof_member_alone() {
    assert_eq!(written(&[], 4, 1), SPEC_EOF);
}
