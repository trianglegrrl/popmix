//! Labels a whitespace-separated file can hold.
//!
//! .fam, .bim, .ind, .snp, .pedind, .ped and .map split their columns on
//! any run of spaces or tabs (PLINK 1.9 and EIGENSOFT's file format
//! documentation), so a sample ID, population, SNP ID or chromosome name
//! with whitespace in it would be read back as other columns. A VCF can
//! hold one (its columns are tab-separated); these files cannot, so it is
//! refused before any file is written, with how to rename it.

use popmix_core::error::{PopmixError, Result};
use popmix_core::genotypes::{Sample, Snp};

fn holds_whitespace(label: &str) -> bool {
    label.is_empty() || label.chars().any(char::is_whitespace)
}

fn refuse(what: &str, label: &str, fix: &str) -> PopmixError {
    PopmixError::InvalidData {
        details: format!(
            "{what} '{label}' has whitespace in it (or is empty), which a .fam, .bim, .ind, \
             .snp or .ped cannot hold: their columns are split on whitespace. {fix}"
        ),
    }
}

/// Refuse labels the whitespace-separated formats cannot hold.
pub(super) fn check(samples: &[Sample], snps: &[Snp]) -> Result<()> {
    for sample in samples {
        if holds_whitespace(&sample.id) {
            return Err(refuse(
                "sample",
                &sample.id,
                "Rename it first (bcftools reheader -s NAMES for a VCF), or write a VCF.",
            ));
        }
        let population = sample.population.to_string();
        if holds_whitespace(&population) {
            return Err(refuse(
                "population",
                &population,
                "Rename it (relabel_pops, --relabel-pops) or relabel its samples (relabel, \
                 --relabel).",
            ));
        }
    }
    for snp in snps {
        if holds_whitespace(&snp.id) {
            return Err(refuse(
                "SNP ID",
                &snp.id,
                "Rename it first (bcftools annotate --set-id '%CHROM:%POS' for a VCF).",
            ));
        }
        let chromosome = snp.chromosome.to_string();
        if holds_whitespace(&chromosome) {
            return Err(refuse(
                "chromosome",
                &chromosome,
                "Rename it first (bcftools annotate --rename-chrs FILE for a VCF).",
            ));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use popmix_core::genotypes::Chromosome;

    #[test]
    fn a_label_with_whitespace_is_refused_by_name() {
        let ok = Sample::new("Perú_1", "日本");
        let snp = Snp::new("rs1", Chromosome::Autosome(1), 1, 0.0, 'A', 'G');
        assert!(check(std::slice::from_ref(&ok), std::slice::from_ref(&snp)).is_ok());
        let err = check(&[Sample::new("John Doe", "A")], &[]).unwrap_err();
        assert!(
            err.to_string()
                .starts_with("sample 'John Doe' has whitespace"),
            "{err}"
        );
        let err = check(&[Sample::new("s0", "Lake\tBaikal")], &[]).unwrap_err();
        assert!(
            err.to_string().starts_with("population 'Lake\tBaikal'"),
            "{err}"
        );
        let tabbed = Snp::new("rs 1", Chromosome::Autosome(1), 1, 0.0, 'A', 'G');
        let err = check(&[ok], &[tabbed]).unwrap_err();
        assert!(err.to_string().starts_with("SNP ID 'rs 1'"), "{err}");
    }
}
