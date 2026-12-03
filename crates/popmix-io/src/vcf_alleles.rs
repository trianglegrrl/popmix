//! Which VCF records are biallelic SNPs, and the genotype code of a call.
//!
//! From the VCF v4.2 specification and PLINK 2's documented
//! `--snps-only just-acgt --max-alleles 2`. A gVCF (GATK's `<NON_REF>`,
//! DeepVariant's and bcftools' `<*>`, spec section 5.5) lists with every
//! record a placeholder ALT allele, "any allele not listed": a variant site
//! is `A  G,<*>`, and a reference block, a run of reference calls, is
//! `A  <*>` with an END. The placeholder names no base, so a variant site
//! is read as the biallelic SNP it is, a call of the placeholder as no
//! call, and a reference block is skipped and counted on its own.

use popmix_core::Genotype;

/// Records a VCF reader skipped, by reason.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct VcfSkipped {
    /// More than one ALT allele.
    pub multiallelic: usize,
    /// An indel or a symbolic allele (not one base each).
    pub not_snp: usize,
    /// A gVCF reference block: no ALT allele but the placeholder.
    pub reference_blocks: usize,
}

impl VcfSkipped {
    /// Records skipped in all.
    pub fn total(&self) -> usize {
        self.multiallelic + self.not_snp + self.reference_blocks
    }
}

/// What a record's REF and ALT make it.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Alleles {
    /// A biallelic SNP (or a site with no ALT, `.`): `placeholder` when its
    /// ALT ends in a gVCF placeholder, allele 2, which a call reads as
    /// missing.
    Snp { placeholder: bool },
    /// Not one: skipped, counted by reason.
    Skipped(fn(&mut VcfSkipped)),
}

/// gVCF's "any other allele": `<*>` (VCF 4.2 on, DeepVariant, bcftools) or
/// GATK's `<NON_REF>`.
fn is_placeholder(allele: &str) -> bool {
    allele == "<*>" || allele == "<NON_REF>"
}

fn is_base(allele: &str) -> bool {
    allele.len() == 1
        && matches!(
            allele.as_bytes()[0].to_ascii_uppercase(),
            b'A' | b'C' | b'G' | b'T'
        )
}

/// Classify a record by its REF and ALT columns.
pub(crate) fn classify(ref_allele: &str, alt: &str) -> Alleles {
    let (alt, placeholder) = match alt.rsplit_once(',') {
        Some((rest, last)) if is_placeholder(last) => (rest, true),
        _ if is_placeholder(alt) => return Alleles::Skipped(|k| k.reference_blocks += 1),
        _ => (alt, false),
    };
    if alt.contains(',') {
        Alleles::Skipped(|k| k.multiallelic += 1)
    } else if !is_base(ref_allele) || !(is_base(alt) || (alt == "." && !placeholder)) {
        Alleles::Skipped(|k| k.not_snp += 1)
    } else {
        Alleles::Snp { placeholder }
    }
}

/// The genotype code (0, 1, 2; 3 missing) of a sample's GT in a biallelic
/// record, without allocating for the usual `a|b`; None if it is not one:
/// an allele other than 0, 1 or `.` (or 2, the placeholder, when the
/// record has one), more than two alleles, or an empty one. A call with a
/// missing allele (`./.`, `.`, the half-call `./1`, `0/2` of the
/// placeholder) is missing; a haploid call is homozygous, as plink2 reads
/// it.
#[inline]
pub(crate) fn gt_code(gt: &[u8], placeholder: bool) -> Option<u8> {
    if let [a @ (b'0' | b'1'), b'|' | b'/', b @ (b'0' | b'1')] = gt {
        return Some((a - b'0') + (b - b'0'));
    }
    let mut alleles = gt.split(|&c| c == b'/' || c == b'|');
    let allele = |a: &[u8]| match a {
        b"0" => Some(Some(0u8)),
        b"1" => Some(Some(1u8)),
        b"." => Some(None),
        b"2" if placeholder => Some(None),
        _ => None,
    };
    let first = allele(alleles.next()?)?;
    let second = match alleles.next() {
        None => None,
        Some(a) => Some(allele(a)?),
    };
    if alleles.next().is_some() {
        return None;
    }
    Some(match (first, second) {
        (Some(a), None) => 2 * a,
        (Some(a), Some(Some(b))) => a + b,
        _ => Genotype::Missing as u8,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kind(r: &str, a: &str) -> Result<bool, VcfSkipped> {
        match classify(r, a) {
            Alleles::Snp { placeholder } => Ok(placeholder),
            Alleles::Skipped(count) => {
                let mut k = VcfSkipped::default();
                count(&mut k);
                Err(k)
            }
        }
    }

    const MULTI: VcfSkipped = VcfSkipped {
        multiallelic: 1,
        not_snp: 0,
        reference_blocks: 0,
    };
    const NOT_SNP: VcfSkipped = VcfSkipped {
        multiallelic: 0,
        not_snp: 1,
        reference_blocks: 0,
    };
    const BLOCK: VcfSkipped = VcfSkipped {
        multiallelic: 0,
        not_snp: 0,
        reference_blocks: 1,
    };

    #[test]
    fn a_vcf_record_is_a_snp_skipped_or_a_gvcf_site() {
        assert_eq!(kind("A", "G"), Ok(false));
        assert_eq!(kind("a", "."), Ok(false));
        assert_eq!(kind("A", "G,T"), Err(MULTI));
        assert_eq!(kind("AT", "A"), Err(NOT_SNP));
        assert_eq!(kind("A", "<DEL>"), Err(NOT_SNP));
        // gVCF: a variant site past its placeholder, and reference blocks
        assert_eq!(kind("A", "G,<*>"), Ok(true));
        assert_eq!(kind("A", "G,<NON_REF>"), Ok(true));
        assert_eq!(kind("N", "<*>"), Err(BLOCK));
        assert_eq!(kind("C", "<NON_REF>"), Err(BLOCK));
        assert_eq!(kind("A", "G,T,<*>"), Err(MULTI));
        assert_eq!(kind("AT", "A,<*>"), Err(NOT_SNP));
        assert_eq!(kind("A", "<*>,G"), Err(MULTI));
    }

    #[test]
    fn a_call_of_the_placeholder_is_no_call() {
        let missing = Some(Genotype::Missing as u8);
        assert_eq!(gt_code(b"0/1", true), Some(1));
        assert_eq!(gt_code(b"0/2", true), missing);
        assert_eq!(gt_code(b"2/2", true), missing);
        assert_eq!(gt_code(b"2", true), missing);
        assert_eq!(gt_code(b"0/2", false), None);
        assert_eq!(gt_code(b"0/3", true), None);
    }
}
