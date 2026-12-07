//! f2 blocks from a genotype file of any format, as admixtools2's
//! `f2_from_geno`: the samples relabelled if asked, their ploidy found, and
//! their allele frequencies computed where the format allows without
//! loading the genotypes (a packed .geno, a PLINK .bed or a text EIGENSTRAT
//! .geno read in place; TGENO only for the samples used).

use std::collections::{HashMap, HashSet};
use std::ops::Range;

use popmix_core::genotypes::{check_populations, check_sorted};
use popmix_core::warnings::{check_genetic_map, check_snps_kept};
use popmix_core::{
    AlleleFrequencies, BlockDefinition, CoordinateEvidence, F2Blocks, F2Options, PopmixError,
    PopulationId, Result, Sample, Warning,
};

use crate::dataset::{open_mapped, read_genotypes, Mapped, PloidyRule};
use crate::tgeno::TgenoReader;

/// What [`extract_f2`] computes.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct ExtractOptions {
    /// The populations whose f2 blocks are computed.
    pub populations: Vec<String>,
    /// Use only autosomal SNPs (chromosomes 1-22).
    pub auto_only: bool,
    /// The jackknife blocks.
    pub blocks: BlockDefinition,
    /// SNP filters (`maxmiss`, `poly_only`).
    pub f2: F2Options,
    /// admixtools2 `inds`/`pops`: sample ID to population. When given, only
    /// these samples are used, each in the population given.
    pub labels: Option<HashMap<String, String>>,
    /// How pseudo-haploid samples are found.
    pub ploidy: PloidyRule,
}

impl ExtractOptions {
    /// The defaults for `populations`: autosomes, 5 cM blocks, every
    /// population with data at each SNP, ploidy detected per sample.
    pub fn new(populations: Vec<String>) -> Self {
        ExtractOptions {
            populations,
            auto_only: true,
            blocks: BlockDefinition::default(),
            f2: F2Options::default(),
            labels: None,
            ploidy: PloidyRule::default(),
        }
    }
}

impl ExtractOptions {
    /// Whether only autosomal SNPs are read: `auto_only`, unless a list of
    /// SNPs to keep overrides it (admixtools2 `keepsnps`).
    pub(crate) fn autosomes_only(&self) -> bool {
        self.auto_only && self.f2.keep_snps.is_none()
    }
}

/// The population label of an excluded sample: no population is called this.
const EXCLUDED: &str = "\u{0}excluded";

/// admixtools2 `inds`/`pops` as sample labels: each listed sample's
/// population.
pub fn sample_labels(inds: Vec<String>, pops: Vec<String>) -> Result<HashMap<String, String>> {
    if inds.len() != pops.len() {
        return Err(PopmixError::parameter(
            "inds and pops",
            format!(
                "must have the same length, one population per sample: {} samples, {} \
                 populations",
                inds.len(),
                pops.len()
            ),
        ));
    }

    let n = inds.len();
    let labels: HashMap<String, String> = inds.into_iter().zip(pops).collect();
    if labels.len() < n {
        return Err(PopmixError::parameter("inds", "a sample is listed twice"));
    }
    Ok(labels)
}

/// Give the listed samples their populations and leave out the rest.
pub fn relabel_samples<S: std::hash::BuildHasher>(
    samples: &mut [Sample],
    labels: &HashMap<String, String, S>,
) -> Result<()> {
    let known: HashSet<&str> = samples.iter().map(|s| s.id.as_str()).collect();
    if let Some(missing) = labels.keys().find(|id| !known.contains(id.as_str())) {
        return Err(PopmixError::data(format!(
            "sample {missing:?} is not in the genotype data"
        )));
    }
    for s in samples.iter_mut() {
        s.population = PopulationId::from(labels.get(&s.id).map_or(EXCLUDED, |p| p.as_str()));
    }
    Ok(())
}

/// Relabel `samples` as `opts` asks and check that every population asked
/// for has samples.
fn prepare_samples(samples: &mut [Sample], opts: &ExtractOptions) -> Result<()> {
    if let Some(labels) = &opts.labels {
        relabel_samples(samples, labels)?;
    }
    let present: HashSet<&str> = samples.iter().map(|s| s.population.as_str()).collect();
    check_populations(
        opts.populations.iter().map(std::string::String::as_str),
        |p| present.contains(p),
    )
}

/// The f2 blocks of `opts.populations` in the dataset at `prefix`.
pub fn extract_f2(
    prefix: &str,
    opts: &ExtractOptions,
    warn: &mut dyn FnMut(Warning),
) -> Result<F2Blocks> {
    check_options(opts)?;
    let pops: Vec<&str> = opts
        .populations
        .iter()
        .map(std::string::String::as_str)
        .collect();
    let blocks = match open_runs(prefix, opts, &pops, warn)? {
        Some(runs) => from_runs(prefix, runs, opts, &pops, warn)?,
        None => in_memory(prefix, opts, &pops, warn)?,
    };
    refuse_no_snps(blocks.n_blocks(), opts)?;
    Ok(blocks)
}

/// An error when no f2 block is left (`n` blocks or SNPs, 0): f2 blocks
/// with no blocks give no statistic. With maxmiss 0, no SNP had data in
/// every population; above it, blocks can also be dropped for a pair with
/// no SNP in common. A few low-coverage populations are the usual cause.
/// admixtools2 stops too ("No SNPs remain!").
pub(crate) fn refuse_no_snps(n: usize, opts: &ExtractOptions) -> Result<()> {
    if n > 0 {
        return Ok(());
    }
    let n_pops = opts.populations.len();
    if opts.f2.max_missing > 0.0 {
        // SNPs may pass and still leave no block: a block where some pair
        // has no SNP called in both is dropped (admixtools2 remove_na), and
        // AADR's 3,898 groups at maxmiss 1 left none (TASKS.md Q6)
        return Err(PopmixError::data(format!(
            "no f2 block is left for these {n_pops} populations: no SNP passes the filters, or \
             every block holds a pair of populations with no SNP called in both, so its f2 is \
             undefined and the block is dropped (as admixtools2 drops it); leave out the populations with \
             the least data (popmix samples lists each sample's calls)"
        )));
    }
    Err(PopmixError::data(format!(
        "no SNP passes the filters for these {n_pops} populations, so there are no f2 blocks: \
         with maxmiss 0 a SNP needs a genotype in every population (raise maxmiss, or leave out \
         the populations with the least data)"
    )))
}

/// The SNP filters' bounds checked.
pub(crate) fn check_options(opts: &ExtractOptions) -> Result<()> {
    for (name, value, range) in [
        ("minmaf", opts.f2.min_maf, 0.0..=0.5),
        ("maxmaf", opts.f2.max_maf, 0.0..=0.5),
    ] {
        if !range.contains(&value) {
            return Err(PopmixError::parameter(
                name,
                format!("must be between 0 and 0.5, got {value}"),
            ));
        }
    }
    if !(0.0..=1.0).contains(&opts.f2.max_missing) {
        return Err(PopmixError::parameter(
            "maxmiss",
            format!("must be between 0 and 1, got {}", opts.f2.max_missing),
        ));
    }
    Ok(())
}

/// The f2 blocks of a dataset that cannot be read in place: TGENO (the
/// requested samples' records) or every genotype of the other formats.
pub(crate) fn in_memory(
    prefix: &str,
    opts: &ExtractOptions,
    pops: &[&str],
    warn: &mut dyn FnMut(Warning),
) -> Result<F2Blocks> {
    // the formats read whole (PED, ANCESTRYMAP); the others are read a
    // chromosome at a time (`open_runs`)
    let mut geno = read_genotypes(prefix, warn)?;
    prepare_samples(geno.samples_mut(), opts)?;
    check_sorted(geno.snps())?;
    opts.ploidy.apply(&mut geno);
    let panel = crate::provenance::Panel::of(geno.snps());
    let geno = if opts.autosomes_only() {
        geno.filter_autosomal()?
    } else {
        geno
    };
    let mut evidence = CoordinateEvidence::default();
    evidence.observe(geno.snps());
    check_genetic_map(&evidence, &opts.blocks, warn);
    let af = AlleleFrequencies::from_genotypes_for_populations(&geno, Some(pops));
    let blocks = F2Blocks::from_allele_frequencies_with_options(&af, &opts.blocks, &opts.f2);
    warn_snps_kept(snps_used(&blocks), geno.n_snps(), opts, warn);
    let provenance =
        crate::provenance::extraction(prefix, opts, geno.samples(), &panel, snps_used(&blocks));
    Ok(blocks.with_provenance(Some(provenance)))
}

/// The f2 blocks of a dataset read a chromosome at a time: only one
/// chromosome's frequency table is held (blocks never span chromosomes).
fn from_runs(
    prefix: &str,
    m: MappedRuns,
    opts: &ExtractOptions,
    pops: &[&str],
    warn: &mut dyn FnMut(Warning),
) -> Result<F2Blocks> {
    let auto_only = opts.autosomes_only();
    let mut failure = None;
    let built = F2Blocks::from_parts(
        m.parts(pops, auto_only, &mut failure),
        &m.evidence,
        &opts.blocks,
        &opts.f2,
    );
    if let Some(e) = failure {
        return Err(e);
    }
    let blocks = match built {
        Some(blocks) => blocks,
        // the coordinates a block definition needs were only known from
        // all chromosomes together
        None => {
            let af = m
                .file
                .allele_frequencies_at(&m.samples, &m.snps, 0, pops, auto_only)?;
            F2Blocks::from_allele_frequencies_with_options(&af, &opts.blocks, &opts.f2)
        }
    };
    warn_snps_kept(snps_used(&blocks), snps_read(&m.snps, opts), opts, warn);
    let provenance = crate::provenance::extraction(
        prefix,
        opts,
        &m.samples,
        &crate::provenance::Panel::of(&m.snps),
        snps_used(&blocks),
    );
    Ok(blocks.with_provenance(Some(provenance)))
}

/// `prefix` ready to be read a chromosome at a time: a SNP-major file read
/// in place, or a TGENO; None for the formats read whole.
pub(crate) fn open_runs(
    prefix: &str,
    opts: &ExtractOptions,
    pops: &[&str],
    warn: &mut dyn FnMut(Warning),
) -> Result<Option<MappedRuns>> {
    if let Some(mapped) = open_mapped(prefix, warn)? {
        return Ok(Some(MappedRuns::prepare(mapped, opts, pops, warn)?));
    }
    match crate::dataset::open_tgeno(prefix)? {
        Some(reader) => Ok(Some(MappedRuns::prepare_tgeno(reader, opts, pops, warn)?)),
        None => Ok(None),
    }
}

/// The SNPs of `snps` read for f2 blocks: the autosomal ones, unless
/// `opts` reads every chromosome.
pub(crate) fn snps_read(snps: &[popmix_core::Snp], opts: &ExtractOptions) -> usize {
    let auto_only = opts.autosomes_only();
    snps.iter()
        .filter(|s| !auto_only || s.is_autosomal())
        .count()
}

/// [`check_snps_kept`] for blocks of `kept` of the `read` SNPs.
pub(crate) fn warn_snps_kept(
    kept: usize,
    read: usize,
    opts: &ExtractOptions,
    warn: &mut dyn FnMut(Warning),
) {
    check_snps_kept(
        kept,
        read,
        opts.f2.max_missing,
        opts.f2.keep_snps.is_some(),
        warn,
    );
}

/// The SNPs `blocks` hold: their block lengths' sum.
fn snps_used(blocks: &F2Blocks) -> usize {
    blocks.block_lengths().iter().sum()
}

/// A dataset read in place, ready to be read a chromosome at a time: its
/// samples relabelled and with their ploidy, its chromosomes' runs of
/// SNPs, and the evidence (map or base pairs) of the SNPs used.
pub(crate) struct MappedRuns {
    pub(crate) file: RunSource,
    pub(crate) samples: Vec<popmix_core::Sample>,
    pub(crate) snps: Vec<popmix_core::Snp>,
    pub(crate) runs: Vec<Range<usize>>,
    pub(crate) evidence: CoordinateEvidence,
}

/// Genotypes read a run of SNPs at a time: a SNP-major file read in place,
/// or a TGENO's records of the samples used, a run of each read and
/// transposed (TASKS.md Q6: read whole, AADR's 497 groups of 10 or more
/// samples took 51 GB).
pub(crate) enum RunSource {
    SnpMajor(crate::SnpMajor),
    Tgeno(TgenoReader),
}

impl RunSource {
    /// The allele frequencies of `pops` at `snps`, the file's SNPs
    /// `first..first + snps.len()` (autosomal ones alone with `auto_only`).
    pub(crate) fn allele_frequencies_at(
        &self,
        samples: &[Sample],
        snps: &[popmix_core::Snp],
        first: usize,
        pops: &[&str],
        auto_only: bool,
    ) -> Result<AlleleFrequencies> {
        let reader = match self {
            RunSource::SnpMajor(file) => {
                return Ok(file.allele_frequencies_at(samples, snps, first, pops, auto_only))
            }
            RunSource::Tgeno(reader) => reader,
        };
        let wanted: HashSet<&str> = pops.iter().copied().collect();
        let selected: Vec<usize> = (0..samples.len())
            .filter(|&i| wanted.contains(samples[i].population.as_str()))
            .collect();
        let autosomal = |s: &popmix_core::Snp| !auto_only || s.is_autosomal();
        let range = if snps.iter().any(autosomal) {
            first..first + snps.len()
        } else {
            first..first
        };
        let mut geno = reader.read(&selected, range)?;
        for (sample, &i) in geno.samples_mut().iter_mut().zip(&selected) {
            *sample = samples[i].clone();
        }
        if !geno.snps().iter().all(autosomal) {
            geno = geno.filter_autosomal()?;
        }
        Ok(AlleleFrequencies::from_genotypes_for_populations(
            &geno,
            Some(pops),
        ))
    }
}

impl MappedRuns {
    /// Each run's allele frequencies, in order; the first error stops them
    /// and is left in `failure`, for the caller to return.
    pub(crate) fn parts<'a>(
        &'a self,
        pops: &'a [&'a str],
        auto_only: bool,
        failure: &'a mut Option<PopmixError>,
    ) -> impl Iterator<Item = AlleleFrequencies> + 'a {
        self.runs.iter().map_while(move |r| {
            match self.file.allele_frequencies_at(
                &self.samples,
                &self.snps[r.clone()],
                r.start,
                pops,
                auto_only,
            ) {
                Ok(af) => Some(af),
                Err(e) => {
                    *failure = Some(e);
                    None
                }
            }
        })
    }

    /// A TGENO, read a chromosome at a time.
    pub(crate) fn prepare_tgeno(
        reader: TgenoReader,
        opts: &ExtractOptions,
        pops: &[&str],
        warn: &mut dyn FnMut(Warning),
    ) -> Result<Self> {
        let mut samples = reader.samples().to_vec();
        let snps = reader.snps().to_vec();
        check_sorted(&snps)?;
        prepare_samples(&mut samples, opts)?;
        opts.ploidy.apply_tgeno(&reader, &mut samples, pops);
        Ok(Self::with_samples(
            RunSource::Tgeno(reader),
            samples,
            snps,
            opts,
            warn,
        ))
    }

    pub(crate) fn prepare(
        mapped: Mapped,
        opts: &ExtractOptions,
        pops: &[&str],
        warn: &mut dyn FnMut(Warning),
    ) -> Result<Self> {
        let Mapped {
            file,
            mut samples,
            snps,
        } = mapped;
        check_sorted(&snps)?;
        prepare_samples(&mut samples, opts)?;
        opts.ploidy.apply_mapped(&file, &mut samples, pops);
        Ok(Self::with_samples(
            RunSource::SnpMajor(file),
            samples,
            snps,
            opts,
            warn,
        ))
    }

    fn with_samples(
        file: RunSource,
        samples: Vec<Sample>,
        snps: Vec<popmix_core::Snp>,
        opts: &ExtractOptions,
        warn: &mut dyn FnMut(Warning),
    ) -> Self {
        let mut runs: Vec<Range<usize>> = Vec::new();
        for (i, snp) in snps.iter().enumerate() {
            match runs.last_mut() {
                Some(r) if snps[r.start].chromosome == snp.chromosome => r.end = i + 1,
                _ => runs.push(i..i + 1),
            }
        }
        let mut evidence = CoordinateEvidence::default();
        let auto_only = opts.autosomes_only();
        for snp in snps.iter().filter(|s| !auto_only || s.is_autosomal()) {
            evidence.observe(std::slice::from_ref(snp));
        }
        check_genetic_map(&evidence, &opts.blocks, warn);
        MappedRuns {
            file,
            samples,
            snps,
            runs,
            evidence,
        }
    }
}
