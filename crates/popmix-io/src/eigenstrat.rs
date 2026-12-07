//! EIGENSTRAT text format (.geno, .snp, .ind) reader.
//!
//! EIGENSTRAT is a text-based format where:
//! - `.geno`: Genotypes as single digits (0, 1, 2, 9 for missing), one SNP per line
//! - `.snp`: SNP metadata (one line per SNP)
//! - `.ind`: Sample metadata (one line per sample)

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use ndarray::Array2;

use popmix_core::{
    Chromosome, Genotype, GenotypeMatrix, Ploidy, PopmixError, PopulationId, Result, Sample, Sex,
    Snp,
};

/// Reader for EIGENSTRAT text format files.
pub struct EigenstratReader {
    prefix: String,
    samples: Vec<Sample>,
    snps: Vec<Snp>,
}

impl EigenstratReader {
    /// Open an EIGENSTRAT dataset by prefix.
    pub fn new(prefix: impl AsRef<Path>) -> Result<Self> {
        let prefix = prefix.as_ref().to_string_lossy().to_string();

        // Read .ind file (samples)
        let ind_path = format!("{prefix}.ind");
        let samples = read_ind_file(&ind_path)?;

        // Read .snp file (SNPs)
        let snp_path = format!("{prefix}.snp");
        let snps = read_snp_file(&snp_path)?;

        // Verify .geno file exists
        let geno_path = format!("{prefix}.geno");
        if !Path::new(&geno_path).exists() {
            return Err(PopmixError::FileNotFound {
                path: geno_path.into(),
            });
        }
        if crate::tgeno::is_tgeno_format(&geno_path)?
            || crate::packedancestrymap::is_packed_format(&geno_path)?
        {
            return Err(PopmixError::parse(
                &geno_path,
                1,
                "a packed .geno (PACKEDANCESTRYMAP or TGENO), not EIGENSTRAT text; \
                 read_genotypes detects the format",
            ));
        }

        Ok(EigenstratReader {
            prefix,
            samples,
            snps,
        })
    }

    /// Get the number of samples.
    pub fn num_samples(&self) -> usize {
        self.samples.len()
    }

    /// Get the number of SNPs.
    pub fn num_snps(&self) -> usize {
        self.snps.len()
    }

    /// Get sample metadata.
    pub fn samples(&self) -> &[Sample] {
        &self.samples
    }

    /// Get SNP metadata.
    pub fn snps(&self) -> &[Snp] {
        &self.snps
    }

    /// Get the file prefix.
    pub fn prefix(&self) -> &str {
        &self.prefix
    }

    /// Read all genotypes into a GenotypeMatrix.
    ///
    /// This reads the entire .geno file and converts to a matrix.
    /// For very large files, consider using `read_snp_range` instead.
    pub fn read_all(&self) -> Result<GenotypeMatrix> {
        self.read_snp_range(0..self.snps.len())
    }

    /// Read genotypes for a range of SNPs.
    ///
    /// Returns a GenotypeMatrix with only the specified SNPs.
    pub fn read_snp_range(&self, range: std::ops::Range<usize>) -> Result<GenotypeMatrix> {
        crate::check_snp_range(&range, self.snps.len())?;
        let geno_path = format!("{}.geno", self.prefix);
        let file = File::open(&geno_path).map_err(|e| PopmixError::io(e, &geno_path))?;
        let reader = BufReader::new(file);

        let n_samples = self.samples.len();
        let n_snps = range.len();

        // Allocate output matrix
        let mut data = Array2::zeros((n_snps, n_samples));

        // Read through the file
        let mut out_idx = 0;
        let to_the_end = range.end == self.snps.len();
        for (line_num, line_result) in reader.lines().enumerate() {
            // Skip lines before range
            if line_num < range.start {
                continue;
            }
            // Stop after range; a range that ends at the last SNP checks
            // that the .geno holds no more (convertf refuses that file too)
            if line_num >= range.end {
                if !to_the_end {
                    break;
                }
                let line = line_result.map_err(|e| PopmixError::io(e, &geno_path))?;
                if line.trim().is_empty() {
                    continue;
                }
                return Err(PopmixError::parse(
                    &geno_path,
                    line_num + 1,
                    format!(
                        "the .geno has more lines than the {} SNPs in the .snp",
                        self.snps.len()
                    ),
                ));
            }

            let line = line_result.map_err(|e| PopmixError::io(e, &geno_path))?;
            let line = line.trim();

            // Verify line length matches expected samples (using bytes since we're ASCII)
            let line_bytes = line.as_bytes();
            if line_bytes.len() != n_samples {
                return Err(PopmixError::parse(
                    &geno_path,
                    line_num + 1,
                    format!(
                        "Expected {} genotypes (one per sample in the .ind), got {}",
                        n_samples,
                        line_bytes.len()
                    ),
                ));
            }

            // Parse genotypes
            for (sample_idx, &byte) in line_bytes.iter().enumerate() {
                data[[out_idx, sample_idx]] = geno_char(&geno_path, line_num + 1, byte)? as u8;
            }

            out_idx += 1;
        }

        // Verify we read the expected number of SNPs
        if out_idx != n_snps {
            // the file ended: no line to point at, so its length is given
            return Err(PopmixError::data(format!(
                "{geno_path}: the .geno has {} lines, fewer than the {} SNPs in the .snp",
                range.start + out_idx,
                self.snps.len()
            )));
        }

        // Subset SNP metadata
        let snps: Vec<Snp> = range.map(|i| self.snps[i].clone()).collect();

        GenotypeMatrix::new(data, self.samples.clone(), snps)
    }

    /// Read genotypes for a single SNP.
    pub fn read_snp(&self, snp_idx: usize) -> Result<Vec<Genotype>> {
        let geno_path = format!("{}.geno", self.prefix);
        let file = File::open(&geno_path).map_err(|e| PopmixError::io(e, &geno_path))?;
        let reader = BufReader::new(file);

        let n_samples = self.samples.len();
        if snp_idx >= self.snps.len() {
            return Err(PopmixError::out_of_range("SNP", snp_idx, self.snps.len()));
        }

        // Skip to the requested line
        for (line_num, line_result) in reader.lines().enumerate() {
            if line_num != snp_idx {
                continue;
            }

            let line = line_result.map_err(|e| PopmixError::io(e, &geno_path))?;
            let line = line.trim();

            let line_bytes = line.as_bytes();
            if line_bytes.len() != n_samples {
                return Err(PopmixError::parse(
                    &geno_path,
                    line_num + 1,
                    format!(
                        "Expected {} genotypes (one per sample in the .ind), got {}",
                        n_samples,
                        line_bytes.len()
                    ),
                ));
            }

            return line_bytes
                .iter()
                .map(|&b| geno_char(&geno_path, line_num + 1, b))
                .collect();
        }

        Err(PopmixError::data(format!(
            "{geno_path}: the .geno has no line for SNP {} of the {} in the .snp",
            snp_idx + 1,
            self.snps.len()
        )))
    }

    /// Detect ploidy for each sample based on heterozygosity.
    ///
    /// Reads the first `n_snps_check` SNPs to determine if each sample
    /// has any heterozygous calls.
    pub fn detect_ploidy(&mut self, n_snps_check: usize) -> Result<()> {
        let n_samples = self.samples.len();
        let n_check = n_snps_check.min(self.snps.len());

        let geno_path = format!("{}.geno", self.prefix);
        let file = File::open(&geno_path).map_err(|e| PopmixError::io(e, &geno_path))?;
        let reader = BufReader::new(file);

        let mut has_het = vec![false; n_samples];

        for (line_num, line_result) in reader.lines().enumerate() {
            if line_num >= n_check {
                break;
            }

            let line = line_result.map_err(|e| PopmixError::io(e, &geno_path))?;
            let line = line.trim();

            for (sample_idx, byte) in line.bytes().enumerate() {
                if sample_idx >= n_samples {
                    break;
                }
                if Genotype::from_eigenstrat_char(byte) == Some(Genotype::Het) {
                    has_het[sample_idx] = true;
                }
            }
        }

        // Update ploidy
        for (sample_idx, sample) in self.samples.iter_mut().enumerate() {
            sample.ploidy = if has_het[sample_idx] {
                Ploidy::Diploid
            } else {
                Ploidy::Pseudohaploid
            };
        }

        Ok(())
    }
}

/// One character of a text .geno: 0, 1, 2 or 9 (missing). Any other is an
/// error naming the line: convertf refuses other digits, and reads a letter
/// as missing for the whole SNP, so no reading of it is safe.
pub(crate) fn geno_char(path: &str, line: usize, byte: u8) -> Result<Genotype> {
    Genotype::from_eigenstrat_char(byte).ok_or_else(|| {
        PopmixError::parse(
            path,
            line,
            format!(
                "invalid genotype {:?} (a .geno holds 0, 1, 2 or 9)",
                byte as char
            ),
        )
    })
}

/// Read a .ind file (EIGENSTRAT sample metadata).
///
/// Format: SAMPLE_ID SEX POPULATION (whitespace-separated)
pub fn read_ind_file(path: impl AsRef<Path>) -> Result<Vec<Sample>> {
    let path = path.as_ref();
    let content = crate::read_text(path)?;

    let mut samples = Vec::new();
    let mut seen = crate::sample_ids::Seen::default();

    for (line_num, line) in content.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }

        let fields: Vec<&str> = line.split_whitespace().collect();
        if fields.len() < 3 {
            return Err(PopmixError::parse(
                path,
                line_num + 1,
                format!("Expected at least 3 fields, got {}", fields.len()),
            ));
        }

        let id = fields[0].to_string();
        seen.note(path, line_num + 1, &id, line_num + 1, "line")?;
        let population = PopulationId::new(fields[2]);

        samples.push(
            Sample::with_ploidy(id, population, Ploidy::Diploid).with_sex(Sex::from_ind(fields[1])),
        );
    }

    Ok(samples)
}

/// Read a .snp file (EIGENSTRAT SNP metadata).
///
/// Format: SNP_ID CHR CM BP A1 A2 (whitespace-separated)
/// Note: Column order differs from PLINK .bim (SNP_ID is first, CHR is second)
pub fn read_snp_file(path: impl AsRef<Path>) -> Result<Vec<Snp>> {
    let path = path.as_ref();
    let content = crate::read_text(path)?;
    crate::parse_lines(&content, |line_num, line| {
        parse_snp_line(path, line_num, line)
    })
}

/// One line of a .snp file (`line_num` from 0).
fn parse_snp_line(path: &Path, line_num: usize, line: &str) -> Result<Snp> {
    let fields = crate::six_fields(path, line_num, line)?;
    let id = fields[0].to_string();
    let chromosome = Chromosome::parse(fields[1]);
    // SNP files store genetic position in Morgans - keep in Morgans to match DATES
    let position_morgans = crate::parse_genetic_position(fields[2], path, line_num + 1)?;
    let position_bp = fields[3].parse::<u32>().map_err(|_| {
        PopmixError::parse(
            path,
            line_num + 1,
            format!("Invalid BP position: {}", fields[3]),
        )
    })?;

    let allele_ref = fields[4].chars().next().unwrap_or('N');
    let allele_alt = fields[5].chars().next().unwrap_or('N');

    Ok(Snp::new(
        id,
        chromosome,
        position_bp,
        position_morgans,
        allele_ref,
        allele_alt,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_ind_line() {
        // Test that the module compiles and basic types work
        let sample = Sample::new("test", PopulationId::new("Pop1"));
        assert_eq!(sample.id, "test");
    }

    #[test]
    fn test_genotype_from_eigenstrat() {
        assert_eq!(Genotype::from_eigenstrat_char(b'0'), Some(Genotype::HomRef));
        assert_eq!(Genotype::from_eigenstrat_char(b'1'), Some(Genotype::Het));
        assert_eq!(Genotype::from_eigenstrat_char(b'2'), Some(Genotype::HomAlt));
        assert_eq!(
            Genotype::from_eigenstrat_char(b'9'),
            Some(Genotype::Missing)
        );
        assert_eq!(Genotype::from_eigenstrat_char(b'X'), None);
    }

    #[test]
    fn a_genetic_position_that_is_not_a_number_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        for bad in ["abc", "nan", "inf"] {
            let path = dir.path().join("t.snp");
            std::fs::write(&path, format!("rs1 1 0.01 100 A G\nrs2 1 {bad} 200 C T\n")).unwrap();
            let err = read_snp_file(path.to_str().unwrap())
                .unwrap_err()
                .to_string();
            assert!(err.contains("line 2") && err.contains(bad), "{bad}: {err}");
        }
    }

    #[test]
    fn a_snp_range_outside_the_file_is_an_error() {
        let fixture = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/fixtures/small_eigenstrat"
        );
        let reader = EigenstratReader::new(fixture).unwrap();
        let n = reader.snps().len();
        assert_eq!(reader.read_snp_range(1..n).unwrap().n_snps(), n - 1);
        for range in [
            0..n + 1,
            n + 5..n + 10,
            std::ops::Range { start: 3, end: 2 },
        ] {
            let err = reader
                .read_snp_range(range.clone())
                .unwrap_err()
                .to_string();
            assert!(err.contains("SNP range"), "{range:?}: {err}");
        }
    }

    /// An EIGENSTRAT set of 3 SNPs and 2 samples whose .geno has `lines`.
    fn short_geno(dir: &std::path::Path, lines: &str) -> std::path::PathBuf {
        let p = dir.join("x");
        std::fs::write(
            format!("{}.snp", p.display()),
            "s1 1 0.01 100 A G\ns2 1 0.02 200 A G\ns3 1 0.03 300 A G\n",
        )
        .unwrap();
        std::fs::write(format!("{}.ind", p.display()), "a U P\nb U P\n").unwrap();
        std::fs::write(format!("{}.geno", p.display()), lines).unwrap();
        p
    }

    #[test]
    fn a_short_geno_says_how_many_lines_it_has() {
        let dir = tempfile::tempdir().unwrap();
        let p = short_geno(dir.path(), "01\n22\n");
        let err = EigenstratReader::new(&p)
            .unwrap()
            .read_all()
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("the .geno has 2 lines, fewer than the 3 SNPs in the .snp"),
            "{err}"
        );
        assert!(!err.contains("line 0"), "{err}");
    }

    #[test]
    fn reading_a_snp_past_the_short_geno_says_so() {
        let dir = tempfile::tempdir().unwrap();
        let p = short_geno(dir.path(), "01\n22\n");
        let err = EigenstratReader::new(&p)
            .unwrap()
            .read_snp(2)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("the .geno has no line for SNP 3 of the 3 in the .snp"),
            "{err}"
        );
    }

    #[test]
    fn reading_a_snp_index_past_the_snps_is_out_of_range() {
        let dir = tempfile::tempdir().unwrap();
        let p = short_geno(dir.path(), "01\n22\n10\n");
        let reader = EigenstratReader::new(&p).unwrap();
        assert!(matches!(
            reader.read_snp(3),
            Err(PopmixError::IndexOutOfRange { .. })
        ));
    }
}
