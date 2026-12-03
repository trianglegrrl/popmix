//! Each sample's calls (`popmix_core::coverage`, TASKS.md H10).

use pyo3::prelude::*;

use crate::geno_fstats::{run, source_of, Opened};
use crate::ploidy::PloidyRule;

/// (id, population, SNPs called, heterozygous calls, ploidy by "detect",
/// ploidy by "admixtools2").
type TableRow = (String, String, u64, u64, u8, u8);

/// Each sample's calls and ploidy by both rules, from one opening of the
/// dataset (a VCF is read once, not once for each): (id, population, SNPs
/// called, heterozygous calls, ploidy by "detect", ploidy by
/// "admixtools2"), in file order, and the number of SNPs read.
///
/// Args:
///     prefix: Genotype prefix
///     populations: Populations whose samples are counted
///     auto_only: Count only autosomal SNPs
#[pyfunction]
#[pyo3(signature = (prefix, populations, auto_only=true))]
pub(crate) fn sample_table(
    py: Python<'_>,
    prefix: &str,
    populations: Vec<String>,
    auto_only: bool,
) -> PyResult<(Vec<TableRow>, usize)> {
    let mut opened = Opened::new(prefix, &populations, PloidyRule::First1000)?;
    // the samples source_of selects, in the same order
    let first1000: Vec<u8> = opened
        .samples
        .iter()
        .filter(|s| populations.iter().any(|p| p == s.population.as_str()))
        .map(|s| s.ploidy.effective_ploidy())
        .collect();
    opened.set_ploidy(PloidyRule::Genome, &populations);
    let keep = |s: &popmix_core::Snp| !auto_only || s.is_autosomal();
    let (source, snps, _, samples) = source_of(prefix, opened, &populations, &keep)?;
    let (n, m) = (samples.len(), snps.len());
    let calls = crate::compute(py, || {
        run(source, |rows| {
            popmix_core::coverage::sample_calls(rows, n, m)
        })
    })?;
    let rows = samples
        .iter()
        .zip(calls)
        .zip(first1000)
        .map(|((s, c), first)| {
            (
                s.id.clone(),
                s.population.as_str().to_string(),
                c.called,
                c.heterozygous,
                s.ploidy.effective_ploidy(),
                first,
            )
        })
        .collect();
    Ok((rows, m))
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(sample_table, m)?)?;
    Ok(())
}
