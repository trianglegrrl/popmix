//! A VCF's file and header: which paths name a VCF (.vcf, .vcf.gz,
//! .vcf.bgz), the text opened by its contents (gzip or BGZF, else plain),
//! and the samples of its `#CHROM` line, read without the data lines.
//!
//! From the VCF v4.2 specification: a header line `#CHROM ... INFO` with no
//! FORMAT and sample columns is a sites-only VCF, which holds no genotypes.

use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use popmix_core::{Ploidy, PopmixError, PopulationId, Result, Sample};

/// The endings of a VCF's file name (lower-cased), most specific first.
pub const VCF_EXTENSIONS: [&str; 3] = [".vcf.gz", ".vcf.bgz", ".vcf"];

/// Whether `path` is named as a VCF, in any case.
pub fn is_vcf_name(path: &Path) -> bool {
    let name = path.as_os_str().to_string_lossy().to_lowercase();
    VCF_EXTENSIONS.iter().any(|e| name.ends_with(e))
}

/// The text of a VCF, by its contents whatever its name: BGZF (the usual
/// .vcf.gz and .vcf.bgz) decompressed on the thread pool, other gzip
/// member by member, anything else as it is.
pub(crate) fn open_vcf_text(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    let mut file = File::open(path).map_err(|e| PopmixError::io(e, path))?;
    let mut head = Vec::with_capacity(64);
    (&mut file)
        .take(64)
        .read_to_end(&mut head)
        .map_err(|e| PopmixError::io(e, path))?;
    let file = File::open(path).map_err(|e| PopmixError::io(e, path))?;
    let file = BufReader::with_capacity(1 << 20, file);
    Ok(if crate::bgzf::is_bgzf(&head) {
        Box::new(BufReader::with_capacity(
            1 << 20,
            crate::bgzf::BgzfReader::new(file),
        ))
    } else if head.starts_with(&[0x1f, 0x8b]) {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(file)))
    } else {
        Box::new(file)
    })
}

/// Read the header of the VCF at `path` from `reader`, through its
/// `#CHROM` line: its samples (each its own population), and the number of
/// lines read.
pub(crate) fn read_header(reader: &mut dyn BufRead, path: &Path) -> Result<(Vec<Sample>, usize)> {
    let mut number = 0;
    let mut line = Vec::new();
    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|e| PopmixError::io(e, path))?;
        if n == 0 {
            return Err(PopmixError::parse(
                path,
                number,
                "no #CHROM header line, so no samples (is this a VCF?)",
            ));
        }
        number += 1;
        let text = String::from_utf8_lossy(&line);
        let text = text.trim_end_matches(['\n', '\r']);
        // a byte-order mark before the first line
        let text = if number == 1 {
            text.trim_start_matches('\u{feff}')
        } else {
            text
        };
        if text.starts_with("##") || text.is_empty() {
            continue;
        }
        if !text.starts_with("#CHROM") {
            return Err(PopmixError::parse(
                path,
                number,
                "a data line before the #CHROM header line (is this a VCF?)",
            ));
        }
        let fields: Vec<&str> = text.split('\t').collect();
        if fields.len() < 10 {
            return Err(PopmixError::parse(
                path,
                number,
                "the #CHROM line has no FORMAT and sample columns: a sites-only VCF, \
                 with no genotypes to read",
            ));
        }
        let mut seen = crate::sample_ids::Seen::default();
        for (k, name) in fields[9..].iter().enumerate() {
            seen.note(path, number, name, k + 1, "sample column")?;
        }
        let samples = fields[9..]
            .iter()
            .map(|name| {
                Sample::with_ploidy(
                    (*name).to_string(),
                    PopulationId::new((*name).to_string()),
                    Ploidy::Diploid,
                )
            })
            .collect();
        return Ok((samples, number));
    }
}

/// The samples of the VCF at `path`, from its header alone.
pub fn read_vcf_samples(path: impl AsRef<Path>) -> Result<Vec<Sample>> {
    let path = path.as_ref();
    let mut reader = open_vcf_text(path)?;
    Ok(read_header(&mut *reader, path)?.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vcf_names_are_known_in_any_case() {
        for name in ["a.vcf", "a.VCF.GZ", "dir/a.vcf.bgz"] {
            assert!(is_vcf_name(Path::new(name)), "{name}");
        }
        for name in ["a.bcf", "a.vcf.tbi", "a.bed"] {
            assert!(!is_vcf_name(Path::new(name)), "{name}");
        }
    }

    #[test]
    fn a_header_with_no_samples_is_a_sites_only_vcf() {
        let text = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let err = read_header(&mut &text[..], Path::new("x.vcf")).unwrap_err();
        assert!(err.to_string().contains("sites-only VCF"), "{err}");
    }

    #[test]
    fn a_vcf_reads_the_same_plain_gzipped_and_in_bgzf_by_any_name() {
        use std::io::Write;
        let fixture = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/fixtures/small_vcf.vcf"
        );
        let text = std::fs::read(fixture).unwrap();
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        gz.write_all(&text).unwrap();
        let dir = tempfile::tempdir().unwrap();
        let files = [
            ("plain.vcf", text.clone()),
            ("gzip.vcf.gz", gz.finish().unwrap()),
            ("bgzf.vcf.bgz", crate::bgzf::tests::bgzf(&text, 100)),
            ("bgzf_named_plain.vcf", crate::bgzf::tests::bgzf(&text, 100)),
        ];
        let want = crate::VcfReader::new(fixture).unwrap().read_all().unwrap();
        for (name, bytes) in files {
            let path = dir.path().join(name);
            std::fs::write(&path, bytes).unwrap();
            let got = crate::VcfReader::new(&path).unwrap().read_all().unwrap();
            assert_eq!(got.data(), want.data(), "{name}");
            assert_eq!(got.snps(), want.snps(), "{name}");
        }
    }

    #[test]
    fn a_file_with_no_chrom_line_is_refused() {
        let err = read_header(&mut &b"##x\n"[..], Path::new("x.vcf")).unwrap_err();
        assert!(err.to_string().contains("no #CHROM header line"), "{err}");
    }
}
