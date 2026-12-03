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
