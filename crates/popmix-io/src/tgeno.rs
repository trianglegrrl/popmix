//! TGENO: the packed genotypes of PACKEDANCESTRYMAP stored individual by
//! individual (AdmixTools `transpose_packed`; AADR from v66 on).
//!
//! Layout, determined black-box from files AdmixTools 8 convertf writes:
//! - Header: 48 bytes, "TGENO {n_samples} {n_snps} {ind_hash} {snp_hash}"
//!   padded with zeros; the hashes are those of the packed format
//!   ([`crate::packedancestrymap::header_hash`]).
//! - Then one record per individual, in .ind order, of ceil(n_snps / 4)
//!   bytes: 2 bits per SNP, first SNP in the high bits; 0, 1 and 2 copies of
//!   the .snp file's first allele, 3 missing.
//!
//! An individual's genotypes are contiguous, so reading a few individuals
//! reads only their records.

use std::fs::File;
use std::path::Path;

use memmap2::Mmap;
use ndarray::Array2;

use popmix_core::error::{PopmixError, Result};
use popmix_core::genotype_matrix::GenotypeMatrix;
use popmix_core::genotypes::{Sample, Snp};

/// Length of the header, whatever the record length.
pub const HEADER_LEN: usize = 48;

/// SNPs a thread transposes at a time in [`TgenoReader::read`].
const SNP_CHUNK: usize = 4096;
/// Samples whose genotypes [`TgenoReader::read`] writes to a row at a time:
/// a cache line.
const SAMPLE_TILE: usize = 64;

/// Does this .geno file start with the TGENO magic word?
pub fn is_tgeno_format(geno_path: impl AsRef<Path>) -> Result<bool> {
    let geno_path = geno_path.as_ref();
    use std::io::Read;
    let mut file = File::open(geno_path).map_err(|e| PopmixError::io(e, geno_path))?;
    let mut magic = [0u8; 5];
    match file.read_exact(&mut magic) {
        Ok(()) => Ok(&magic == b"TGENO"),
        Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => Ok(false),
        Err(e) => Err(PopmixError::io(e, geno_path)),
    }
}

/// Reader for a TGENO dataset (.geno, .snp, .ind).
pub struct TgenoReader {
    samples: Vec<Sample>,
    snps: Vec<Snp>,
    record_len: usize,
    geno: Mmap,
    path: std::path::PathBuf,
}

impl TgenoReader {
    /// Open a TGENO dataset by prefix: the .ind and .snp files are those of
    /// EIGENSTRAT. The header's counts and the file size are checked.
    pub fn new(prefix: impl AsRef<Path>) -> Result<Self> {
        let prefix = prefix.as_ref();
        let samples = crate::eigenstrat::read_ind_file(crate::with_suffix(prefix, ".ind"))?;
        let snps = crate::eigenstrat::read_snp_file(crate::with_suffix(prefix, ".snp"))?;
        let geno_path = crate::with_suffix(prefix, ".geno");
        if !is_tgeno_format(&geno_path)? {
            return Err(PopmixError::InvalidFileFormat {
                path: geno_path,
                details: "not TGENO: the file does not start with TGENO".to_string(),
            });
        }
        crate::packedancestrymap::check_header_counts(
            &geno_path,
            "TGENO",
            samples.len(),
            snps.len(),
        )?;
        let file = File::open(&geno_path).map_err(|e| PopmixError::io(e, &geno_path))?;
        // SAFETY: the map is only read; like every reader of these files,
        // popmix assumes no other process truncates the file while it is open.
        let geno = unsafe { Mmap::map(&file) }.map_err(|e| PopmixError::io(e, &geno_path))?;
        let record_len = snps.len().div_ceil(4);
        let expected = HEADER_LEN + samples.len() * record_len;
        if geno.len() != expected {
            return Err(PopmixError::UnexpectedFileSize {
                path: geno_path,
                expected: expected as u64,
                actual: geno.len() as u64,
            });
        }
        Ok(TgenoReader {
            samples,
            snps,
            record_len,
            geno,
            path: geno_path,
        })
    }

    pub fn samples(&self) -> &[Sample] {
        &self.samples
    }

    pub fn snps(&self) -> &[Snp] {
        &self.snps
    }

    /// The genotypes of the samples at `indices` (in that order), for every
    /// SNP; only their records are read.
    pub fn read_samples(&self, indices: &[usize]) -> Result<GenotypeMatrix> {
        self.read(indices, 0..self.snps.len())
    }

    /// Every sample's genotypes for a range of SNPs.
    pub fn read_snp_range(&self, range: std::ops::Range<usize>) -> Result<GenotypeMatrix> {
        let all: Vec<usize> = (0..self.samples.len()).collect();
        self.read(&all, range)
    }

    /// The samples at `indices` (in that order) and the SNPs in `snps`.
    pub fn read(&self, indices: &[usize], snps: std::ops::Range<usize>) -> Result<GenotypeMatrix> {
        crate::check_snp_range(&snps, self.snps.len())?;
        if let Some(&bad) = indices.iter().find(|&&i| i >= self.samples.len()) {
            return Err(PopmixError::out_of_range("sample", bad, self.samples.len()));
        }
        use rayon::prelude::*;
        let n = indices.len();
        let mut data = Array2::<u8>::zeros((snps.len(), n));
        let records: Vec<&[u8]> = indices.iter().map(|&s| self.record(s)).collect();
        // The file is sample by sample and the matrix SNP by SNP: written a
        // sample at a time, each genotype lands a row (n bytes) past the
        // last, a cache miss apiece (AADR: 28e9 of them, 15 minutes). In
        // chunks of SNPs on each thread, and tiles of samples within, each
        // row is written a cache line at a time from a few records read in
        // order.
        let first = snps.start;
        data.as_slice_mut()
            .expect("a new array is in standard layout")
            .par_chunks_mut(SNP_CHUNK * n.max(1))
            .enumerate()
            .for_each(|(chunk, rows)| {
                for tile in (0..n).step_by(SAMPLE_TILE) {
                    let cols = &records[tile..(tile + SAMPLE_TILE).min(n)];
                    for (r, row) in rows.chunks_mut(n).enumerate() {
                        let snp = first + chunk * SNP_CHUNK + r;
                        let (byte, shift) = (snp / 4, 6 - 2 * (snp % 4));
                        for (out, record) in row[tile..].iter_mut().zip(cols) {
                            *out = (record[byte] >> shift) & 0b11;
                        }
                    }
                }
            });
        let samples = indices.iter().map(|&i| self.samples[i].clone()).collect();
        GenotypeMatrix::new(data, samples, self.snps[snps].to_vec())
    }

    /// The .geno file.
    pub fn geno_path(&self) -> &Path {
        &self.path
    }

    /// The length of a sample's record: ceil(n_snps / 4) bytes.
    pub fn record_len(&self) -> usize {
        self.record_len
    }

    /// Let the kernel drop the mapped pages of the records before `sample`,
    /// so that records read once, in order, do not stay resident (TASKS.md
    /// P4); a page read again comes back from the file. A no-op off Unix.
    pub fn release_before(&self, sample: usize) {
        #[cfg(unix)]
        {
            let end = (HEADER_LEN + sample * self.record_len).min(self.geno.len());
            // SAFETY: a read-only file mapping: dropped pages are read again
            // from the file, which popmix assumes unchanged while it is open
            let _ = unsafe {
                self.geno
                    .unchecked_advise_range(memmap2::UncheckedAdvice::DontNeed, 0, end)
            };
        }
        #[cfg(not(unix))]
        let _ = sample;
    }

    /// The packed record of `sample`: 2 bits per SNP, first SNP in the high
    /// bits.
    pub fn record(&self, sample: usize) -> &[u8] {
        let start = HEADER_LEN + sample * self.record_len;
        &self.geno[start..start + self.record_len]
    }

    /// Set the ploidy of the samples in `selected`: pseudo-haploid if none of
    /// the first `n_snps_check` SNPs is heterozygous (as
    /// [`GenotypeMatrix::detect_ploidy`]). Each sample's record is read in
    /// order, on its own thread, up to its first heterozygous call; other
    /// samples' ploidy is left as it is.
    pub fn detect_ploidy(&self, samples: &mut [Sample], selected: &[usize], n_snps_check: usize) {
        use popmix_core::genotypes::Ploidy;
        use rayon::prelude::*;
        let n_check = n_snps_check.min(self.snps.len());
        let is_het = |byte: u8, slot: usize| (byte >> (6 - 2 * slot)) & 0b11 == 1;
        let found: Vec<bool> = selected
            .par_iter()
            .map(|&s| {
                let record = self.record(s);
                let full = n_check / 4;
                record[..full].iter().any(|&b| (0..4).any(|k| is_het(b, k)))
                    || (0..n_check % 4).any(|k| is_het(record[full], k))
            })
            .collect();
        for (&s, het) in selected.iter().zip(found) {
            samples[s].ploidy = if het {
                Ploidy::Diploid
            } else {
                Ploidy::Pseudohaploid
            };
        }
    }

    /// Every sample's genotypes.
    pub fn read_all(&self) -> Result<GenotypeMatrix> {
        let all: Vec<usize> = (0..self.samples.len()).collect();
        self.read_samples(&all)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FIXTURE: &str = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/fixtures/small_tgeno"
    );
    const SAME_AS_TEXT: &str = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/fixtures/small_eigenstrat"
    );

    #[test]
    fn reads_what_convertf_wrote() {
        // tests/fixtures/small_tgeno.geno is AdmixTools 8 convertf's TGENO of
        // small_eigenstrat
        assert!(is_tgeno_format(format!("{FIXTURE}.geno")).unwrap());
        let tgeno = TgenoReader::new(FIXTURE).unwrap().read_all().unwrap();
        let text = crate::eigenstrat::EigenstratReader::new(SAME_AS_TEXT)
            .unwrap()
            .read_all()
            .unwrap();
        assert_eq!((tgeno.n_snps(), tgeno.n_samples()), (5, 3));
        for snp in 0..5 {
            for sample in 0..3 {
                assert_eq!(
                    tgeno.get(snp, sample),
                    text.get(snp, sample),
                    "{snp} {sample}"
                );
            }
        }
    }

    #[test]
    fn reads_a_subset_in_the_order_asked() {
        let reader = TgenoReader::new(FIXTURE).unwrap();
        let all = reader.read_all().unwrap();
        let two = reader.read_samples(&[2, 0]).unwrap();
        assert_eq!(two.samples()[0].id, "IND3");
        for snp in 0..5 {
            assert_eq!(two.get(snp, 0), all.get(snp, 2));
            assert_eq!(two.get(snp, 1), all.get(snp, 0));
        }
        assert!(reader.read_samples(&[3]).is_err());
        let range = reader.read_snp_range(1..4).unwrap();
        assert_eq!(range.snps()[0].id, "rs2");
        for (row, snp) in (1..4).enumerate() {
            assert_eq!(range.get(row, 1), all.get(snp, 1));
        }
        assert!(reader.read_snp_range(2..9).is_err());
    }

    #[test]
    fn written_files_are_byte_for_byte_convertf_s() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("t");
        let matrix = TgenoReader::new(FIXTURE).unwrap().read_all().unwrap();
        crate::writers::write_tgeno(&prefix, &matrix).unwrap();
        let ours = std::fs::read(prefix.with_extension("geno")).unwrap();
        let theirs = std::fs::read(format!("{FIXTURE}.geno")).unwrap();
        // the records are identical; the header differs only in spacing
        assert_eq!(ours[HEADER_LEN..], theirs[HEADER_LEN..]);
        let fields = |b: &[u8]| -> Vec<String> {
            String::from_utf8_lossy(&b[..HEADER_LEN])
                .trim_end_matches('\0')
                .split_whitespace()
                .map(String::from)
                .collect()
        };
        assert_eq!(fields(&ours), fields(&theirs));
        let back = TgenoReader::new(&prefix).unwrap().read_all().unwrap();
        for snp in 0..5 {
            for sample in 0..3 {
                assert_eq!(back.get(snp, sample), matrix.get(snp, sample));
            }
        }
    }

    /// A TGENO file of 150 samples and SNP_CHUNK + 1003 SNPs (more than a
    /// tile of samples and a chunk of SNPs, neither a multiple), genotypes
    /// 0-3 from a fixed sequence.
    fn large_tgeno(dir: &Path) -> (std::path::PathBuf, GenotypeMatrix) {
        let (n, m) = (150, SNP_CHUNK + 1003);
        let mut state = 7u64;
        let data = Array2::from_shape_fn((m, n), |_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 62) as u8
        });
        let samples = (0..n).map(|i| Sample::new(format!("s{i}"), "P")).collect();
        let snps = (0..m)
            .map(|j| {
                Snp::new(
                    format!("rs{j}"),
                    popmix_core::genotypes::Chromosome::Autosome(1),
                    j as u32 + 1,
                    j as f64 * 1e-6,
                    'A',
                    'G',
                )
            })
            .collect();
        let matrix = GenotypeMatrix::new(data, samples, snps).unwrap();
        let prefix = dir.join("large");
        crate::writers::write_tgeno(&prefix, &matrix).unwrap();
        (prefix, matrix)
    }

    #[test]
    fn a_file_past_a_tile_and_a_chunk_reads_back_exactly() {
        let dir = tempfile::tempdir().unwrap();
        let (prefix, matrix) = large_tgeno(dir.path());
        let back = TgenoReader::new(&prefix).unwrap().read_all().unwrap();
        assert_eq!(back.n_snps(), matrix.n_snps());
        let differing = (0..matrix.n_snps())
            .flat_map(|j| (0..matrix.n_samples()).map(move |i| (j, i)))
            .filter(|&(j, i)| back.get(j, i) != matrix.get(j, i))
            .count();
        assert_eq!(differing, 0);
    }

    #[test]
    fn a_subset_past_a_tile_and_a_chunk_reads_back_exactly() {
        let dir = tempfile::tempdir().unwrap();
        let (prefix, matrix) = large_tgeno(dir.path());
        let samples: Vec<usize> = (0..150).rev().step_by(2).collect();
        let snps = 3..SNP_CHUNK + 1001;
        let back = TgenoReader::new(&prefix)
            .unwrap()
            .read(&samples, snps.clone())
            .unwrap();
        let differing = snps
            .clone()
            .enumerate()
            .flat_map(|(row, j)| {
                samples
                    .iter()
                    .enumerate()
                    .map(move |(col, &i)| (row, col, j, i))
            })
            .filter(|&(row, col, j, i)| back.get(row, col) != matrix.get(j, i))
            .count();
        assert_eq!(differing, 0);
    }

    /// Samples whose only heterozygous call is at `het` (None: none), the
    /// rest homozygous or missing, over SNP_CHUNK + 1003 SNPs.
    fn ploidy_tgeno(dir: &Path, het: &[Option<usize>]) -> std::path::PathBuf {
        let m = SNP_CHUNK + 1003;
        let data = Array2::from_shape_fn((m, het.len()), |(j, i)| match het[i] {
            Some(h) if h == j => 1,
            _ => [0, 2, 3][(i + j) % 3],
        });
        let samples = (0..het.len())
            .map(|i| Sample::new(format!("s{i}"), if i == 0 { "Other" } else { "P" }))
            .collect();
        let snps = (0..m)
            .map(|j| {
                Snp::new(
                    format!("rs{j}"),
                    popmix_core::genotypes::Chromosome::Autosome(1),
                    j as u32 + 1,
                    j as f64 * 1e-6,
                    'A',
                    'G',
                )
            })
            .collect();
        let prefix = dir.join("ploidy");
        crate::writers::write_tgeno(&prefix, &GenotypeMatrix::new(data, samples, snps).unwrap())
            .unwrap();
        prefix
    }

    #[test]
    fn ploidy_is_found_from_each_samples_record() {
        use popmix_core::genotypes::Ploidy::{Diploid, Pseudohaploid};
        let dir = tempfile::tempdir().unwrap();
        let m = SNP_CHUNK + 1003;
        // sample 0 is not selected; 1 has no heterozygous call; 2 one at the
        // last SNP (in the record's last, partial byte); 3 at SNP 999; 4 at
        // SNP 1000
        let het = [None, None, Some(m - 1), Some(999), Some(1000)];
        let reader = TgenoReader::new(ploidy_tgeno(dir.path(), &het)).unwrap();
        let ploidy = |n_check: usize| {
            let mut samples = reader.samples().to_vec();
            reader.detect_ploidy(&mut samples, &[1, 2, 3, 4], n_check);
            samples.iter().map(|s| s.ploidy).collect::<Vec<_>>()
        };
        let untouched = reader.samples()[0].ploidy;
        assert_eq!(
            ploidy(m),
            [untouched, Pseudohaploid, Diploid, Diploid, Diploid]
        );
        assert_eq!(
            ploidy(1000),
            [
                untouched,
                Pseudohaploid,
                Pseudohaploid,
                Diploid,
                Pseudohaploid
            ]
        );
    }

    #[test]
    fn a_packed_file_is_not_tgeno() {
        let packed = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/fixtures/small_eigenstrat.geno"
        );
        assert!(!is_tgeno_format(packed).unwrap());
    }

    #[test]
    fn header_counts_and_size_are_checked() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("t");
        for ext in ["geno", "snp", "ind"] {
            std::fs::copy(format!("{FIXTURE}.{ext}"), prefix.with_extension(ext)).unwrap();
        }
        let ind = prefix.with_extension("ind");
        let lines: Vec<String> = std::fs::read_to_string(&ind)
            .unwrap()
            .lines()
            .map(String::from)
            .collect();
        std::fs::write(&ind, lines[1..].join("\n") + "\n").unwrap();
        let err = TgenoReader::new(&prefix).err().unwrap().to_string();
        assert!(err.contains("header gives 3 samples"), "{err}");

        std::fs::write(&ind, lines.join("\n") + "\n").unwrap();
        let geno = prefix.with_extension("geno");
        let mut bytes = std::fs::read(&geno).unwrap();
        bytes.pop();
        std::fs::write(&geno, bytes).unwrap();
        assert!(TgenoReader::new(&prefix).is_err());
    }
}
