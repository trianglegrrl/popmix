//! Things a caller should be told that are not errors: records left out of
//! an input, results that need care. Functions that can warn take a sink,
//! `warn: &mut dyn FnMut(Warning)`; the Python bindings raise each as a
//! Python warning.

use std::fmt;
use std::path::PathBuf;

use crate::fstats::blocks::NO_MAP_BLOCK_SIZE_BP;
use crate::fstats::{BlockCoordinate, BlockDefinition, CoordinateEvidence};

/// A warning.
///
/// New variants may be added in minor releases.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Warning {
    /// VCF records left out because popmix's formats hold only biallelic
    /// SNPs (two single-base alleles).
    VcfRecordsSkipped {
        path: PathBuf,
        multiallelic: usize,
        not_snp: usize,
        /// gVCF reference blocks (named only when there are some).
        reference_blocks: usize,
    },
    /// Fewer jackknife blocks than [`MIN_BLOCKS`]: standard errors, z and p
    /// from so few are rough (TASKS.md G4).
    FewBlocks { blocks: usize },
    /// Too few jackknife blocks for the number of f4 statistics a qpAdm or
    /// qpWave chi-squared uses: it treats their jackknife covariance as
    /// known, which inflates it (TASKS.md G4).
    FewBlocksForF4 { blocks: usize, statistics: usize },
    /// A leave-one-chromosome-out jackknife over fewer than
    /// [`MIN_JACKKNIFE_CHROMOSOMES`] chromosomes (TASKS.md G4).
    FewChromosomes {
        analysis: String,
        chromosomes: usize,
    },
    /// No genetic map: jackknife blocks fall back to 2 Mb of base-pair
    /// position, as admixtools2 (TASKS.md G5).
    NoGeneticMap,
    /// A population with at most one allele at every SNP in a statistic
    /// whose bias correction needs two: f2 with it, or f3 with it as the
    /// target (TASKS.md G7).
    OneAllele {
        population: String,
        statistic: String,
    },
    /// A DATES source with few observed alleles per SNP used: its
    /// frequencies, the SNP weights, are noisy (TASKS.md G10).
    FewSourceAlleles { source: String, mean_alleles: f64 },
    /// An LD-decay fit whose ancestry LD rises with distance (amplitude
    /// at most 0): no admixture to date (hardening/sweep_dates.py).
    LdRisesWithDistance { tool: String, generations: f64 },
    /// An LD-decay fit at the edge of the decays searched: the curve
    /// determines no date (hardening/sweep_dates.py).
    DecayAtSearchEdge {
        tool: String,
        generations: f64,
        range: (f64, f64),
    },
    /// An LD-decay fit no better than a constant by an F test: the curve
    /// is noise (hardening/sweep_rolloff.py on hardening/ancient_pool.py).
    DecayNoBetterThanConstant {
        tool: String,
        generations: f64,
        test: FitTest,
    },
    /// Leave-one-chromosome-out fits that determine no date (as
    /// [`Warning::LdRisesWithDistance`] or [`Warning::DecayAtSearchEdge`]),
    /// from which the jackknife is built (hardening/sweep_rolloff.py).
    UndatedJackknifeFits {
        tool: String,
        chromosomes: Vec<String>,
    },
    /// LD bins in the fit range with no SNP pair, fitted as 0 (as DATES
    /// does): too sparse a curve to date.
    EmptyLdBins {
        tool: String,
        empty: usize,
        fitted: usize,
    },
    /// Samples without a heterozygous call in KING-robust, whose kinship
    /// is minus infinity (TASKS.md G11).
    KingWithoutHeterozygotes { samples: Vec<String> },
    /// READ normalized by the median or mean of few pairs, which its fixed
    /// thresholds take to be unrelated (TASKS.md G11).
    ReadFewPairs { pairs: usize },
    /// Projected samples with much missing data placed by dot product,
    /// which counts a missing genotype as 0 (TASKS.md G6).
    ProjectionMissingData { samples: usize, max_fraction: f64 },
    /// Two datasets merged that share less than [`MIN_PANEL_OVERLAP`] of
    /// the smaller one's SNPs: the merge keeps only those, a panel of its
    /// own (TASKS.md H9).
    PanelsDiffer { shared: usize, smaller: usize },
    /// f2 blocks keep `kept` of the `read` SNPs, less than
    /// [`MIN_SNPS_KEPT`] of them, with `maxmiss` below 1.
    FewSnpsKept {
        kept: usize,
        read: usize,
        maxmiss: f64,
    },
    /// Samples that build the PCA's axes while missing much of their data;
    /// low-coverage samples are better projected (TASKS.md H10).
    LowCoveragePcaSamples { samples: usize, max_fraction: f64 },
    /// A principal component asked for whose eigenvalue is 0 (as many
    /// components as PCA samples): its direction is arbitrary.
    PcaNullComponent {
        first: usize,
        asked: usize,
        lsqproject: bool,
    },
    /// KING-robust pairs sharing few SNPs; KING reports no standard error
    /// for the noise in their kinship (TASKS.md H10).
    KingFewSnps { pairs: usize, fewest: u64 },
}

/// Largest share of missing SNPs for a sample that builds PCA axes before
/// [`Warning::LowCoveragePcaSamples`].
pub const MAX_PCA_SAMPLE_MISSING: f64 = 0.5;

/// Warn when PCA samples (`fractions`: each one's share of missing SNPs)
/// miss more than [`MAX_PCA_SAMPLE_MISSING`] of the SNPs.
pub fn check_pca_sample_missing(fractions: &[f64], warn: &mut dyn FnMut(Warning)) {
    let over: Vec<f64> = fractions
        .iter()
        .copied()
        .filter(|&x| x > MAX_PCA_SAMPLE_MISSING)
        .collect();
    if !over.is_empty() {
        warn(Warning::LowCoveragePcaSamples {
            samples: over.len(),
            max_fraction: over.iter().copied().fold(0.0, f64::max),
        });
    }
}

/// Warn when one of the `asked` components has an eigenvalue of 0 (under
/// 1e-9 of the largest): n PCA samples span n - 1 components, and the
/// coordinates on any further one are arbitrary (smartpca prints them
/// too). With `lsqproject` each projected sample is regressed on every
/// component asked for, so all its coordinates are.
pub fn check_pca_null_components(
    eigenvalues: &[f64],
    asked: usize,
    lsqproject: bool,
    warn: &mut dyn FnMut(Warning),
) {
    let top = eigenvalues.first().copied().unwrap_or(0.0);
    if let Some(j) = eigenvalues
        .iter()
        .take(asked)
        .position(|&e| e <= 1e-9 * top)
    {
        warn(Warning::PcaNullComponent {
            first: j + 1,
            asked,
            lsqproject,
        });
    }
}

/// Fewest SNPs a KING-robust pair shares before [`Warning::KingFewSnps`].
pub const MIN_KING_SNPS: u64 = 10_000;

/// Warn when KING-robust pairs share fewer than [`MIN_KING_SNPS`] SNPs
/// (`snps`: one count per pair).
pub fn check_king_snps(snps: &[u64], warn: &mut dyn FnMut(Warning)) {
    let few: Vec<u64> = snps
        .iter()
        .copied()
        .filter(|&n| n < MIN_KING_SNPS)
        .collect();
    if let Some(&fewest) = few.iter().min() {
        warn(Warning::KingFewSnps {
            pairs: few.len(),
            fewest,
        });
    }
}

/// Smallest share of the SNPs read that f2 blocks keep before
/// [`Warning::FewSnpsKept`].
pub const MIN_SNPS_KEPT: f64 = 0.1;

/// Warn when f2 blocks keep `kept` of the `read` SNPs and that is less than
/// [`MIN_SNPS_KEPT`] of them, where `maxmiss` (below 1) may be why: SNPs
/// missing in a population are dropped. Not with a list of SNPs to keep,
/// which chooses its own.
pub fn check_snps_kept(
    kept: usize,
    read: usize,
    maxmiss: f64,
    keep_list: bool,
    warn: &mut dyn FnMut(Warning),
) {
    if !keep_list && maxmiss < 1.0 && kept > 0 && (kept as f64) < MIN_SNPS_KEPT * read as f64 {
        warn(Warning::FewSnpsKept {
            kept,
            read,
            maxmiss,
        });
    }
}

/// Smallest share of the smaller dataset's SNPs two merged datasets share
/// before [`Warning::PanelsDiffer`].
pub const MIN_PANEL_OVERLAP: f64 = 0.9;

/// Warn when two merged datasets of `snps_a` and `snps_b` SNPs share
/// `shared` (paired by position) and that is less than
/// [`MIN_PANEL_OVERLAP`] of the smaller.
pub fn check_panel_overlap(
    snps_a: usize,
    snps_b: usize,
    shared: usize,
    warn: &mut dyn FnMut(Warning),
) {
    let smaller = snps_a.min(snps_b);
    if smaller > 0 && (shared as f64) < MIN_PANEL_OVERLAP * smaller as f64 {
        warn(Warning::PanelsDiffer { shared, smaller });
    }
}

/// Largest share of missing SNPs for a sample projected by dot product
/// before [`Warning::ProjectionMissingData`].
pub const MAX_PROJECTION_MISSING: f64 = 0.1;

/// Warn when samples projected by dot product miss more than
/// [`MAX_PROJECTION_MISSING`] of the SNPs; `fractions` are theirs.
pub fn check_projection_missing(fractions: &[f64], warn: &mut dyn FnMut(Warning)) {
    let over: Vec<f64> = fractions
        .iter()
        .copied()
        .filter(|&f| f > MAX_PROJECTION_MISSING)
        .collect();
    if !over.is_empty() {
        warn(Warning::ProjectionMissingData {
            samples: over.len(),
            max_fraction: over.iter().copied().fold(0.0, f64::max),
        });
    }
}

/// Fewest pairs for READ's median or mean normalization before
/// [`Warning::ReadFewPairs`].
pub const MIN_READ_PAIRS: usize = 10;

/// Warn when READ normalizes by the median or mean of fewer than
/// [`MIN_READ_PAIRS`] pairs.
pub fn check_read_pairs(pairs: usize, warn: &mut dyn FnMut(Warning)) {
    if pairs < MIN_READ_PAIRS {
        warn(Warning::ReadFewPairs { pairs });
    }
}

/// Fewest mean observed alleles per SNP in a DATES source before
/// [`Warning::FewSourceAlleles`]: 5 diploid or 10 pseudo-haploid samples
/// with every call.
pub const MIN_SOURCE_ALLELES: f64 = 10.0;

/// Warn when a DATES source averages fewer than [`MIN_SOURCE_ALLELES`]
/// observed alleles per SNP used.
pub fn check_source_alleles(source: &str, mean_alleles: f64, warn: &mut dyn FnMut(Warning)) {
    if mean_alleles < MIN_SOURCE_ALLELES {
        warn(Warning::FewSourceAlleles {
            source: source.to_string(),
            mean_alleles,
        });
    }
}

/// Warn when an LD-decay fit gives no date: its ancestry LD rises with
/// distance, or its decay is at the edge of the range searched (DATES:
/// `dates::decay_search_range`; ROLLOFF: `rolloff_decay_range`).
pub fn check_decay_fit(
    tool: &str,
    amplitude: f64,
    generations: f64,
    (lo, hi): (f64, f64),
    test: FitTest,
    warn: &mut dyn FnMut(Warning),
) {
    let tool = tool.to_string();
    if amplitude <= 0.0 {
        warn(Warning::LdRisesWithDistance { tool, generations });
    } else if at_edge(generations, (lo, hi)) {
        warn(Warning::DecayAtSearchEdge {
            tool,
            generations,
            range: (lo, hi),
        });
    } else if test.p > MAX_DECAY_P {
        warn(Warning::DecayNoBetterThanConstant {
            tool,
            generations,
            test,
        });
    }
}

/// The p-value above which a decay fit is no better than a constant
/// ([`FitTest`]). Neighbouring LD bins share SNPs, so the bins are not
/// independent and the test's p is smaller than it should be: a curve it
/// calls noise is noise, and some it passes are too.
pub const MAX_DECAY_P: f64 = 0.05;

/// An F test of an LD-decay fit against a constant, the curve with no
/// admixture LD: does the decay (and the amplitude it scales) explain more
/// of the fitted bins than their mean does? The fit's R² is that share.
/// On hardening/sweep_rolloff.py's curves, real admixture (ASW from YRI
/// and CEU) gives p 5e-80 and curves of populations drawn at random 0.1 to
/// 0.9.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitTest {
    pub f: f64,
    pub p: f64,
    /// The bins fitted.
    pub bins: usize,
}

impl FitTest {
    /// From the fit's R² over `bins` fitted bins with `params` parameters
    /// (3 with an affine term, the constant: K, A and the decay; 2
    /// without), against a constant (1 parameter). p is NaN when no
    /// residual freedom is left.
    #[must_use]
    pub fn new(r_squared: f64, bins: usize, params: usize) -> Self {
        use statrs::distribution::{ContinuousCDF, FisherSnedecor};
        let (df1, df2) = ((params - 1) as f64, bins as f64 - params as f64);
        let f = (r_squared.max(0.0) / df1) / ((1.0 - r_squared) / df2);
        let p = match FisherSnedecor::new(df1, df2) {
            Ok(dist) if f.is_finite() => dist.sf(f),
            Ok(_) => 0.0,
            Err(_) => f64::NAN,
        };
        FitTest { f, p, bins }
    }
}

/// Whether a fitted decay is at an end of the range searched: within the
/// search grid's last cell (under 0.5% wide for DATES and ROLLOFF), where
/// a fit error that is flat to the end leaves the refined minimum anywhere.
fn at_edge(generations: f64, (lo, hi): (f64, f64)) -> bool {
    generations <= lo * 1.005 || generations >= hi / 1.005
}

/// Warn when leave-one-chromosome-out fits, each `(chromosome, amplitude,
/// generations)`, determine no date as [`check_decay_fit`] judges one:
/// the jackknife built from them is then no measure of the date's error.
pub fn check_jackknife_fits(
    tool: &str,
    fits: &[(String, f64, f64)],
    range: (f64, f64),
    warn: &mut dyn FnMut(Warning),
) {
    let chromosomes: Vec<String> = fits
        .iter()
        .filter(|(_, a, g)| *a <= 0.0 || at_edge(*g, range))
        .map(|(c, _, _)| c.clone())
        .collect();
    if !chromosomes.is_empty() {
        warn(Warning::UndatedJackknifeFits {
            tool: tool.to_string(),
            chromosomes,
        });
    }
}

/// Warn when some of the bins fitted (`pairs`: each one's SNP pairs) have
/// no SNP pair: their LD is 0 for want of data, not a measurement, and the
/// curve is too sparse to date.
pub fn check_empty_bins(tool: &str, pairs: &[usize], warn: &mut dyn FnMut(Warning)) {
    let empty = pairs.iter().filter(|&&n| n == 0).count();
    if empty > 0 {
        warn(Warning::EmptyLdBins {
            tool: tool.to_string(),
            empty,
            fitted: pairs.len(),
        });
    }
}

/// Warn when the SNPs seen by `evidence` have no genetic map, so that
/// `block_def`'s blocks fall back to 2 Mb of base-pair position (unless
/// base-pair blocks were asked for, with a block size of 100 or more).
pub fn check_genetic_map(
    evidence: &CoordinateEvidence,
    block_def: &BlockDefinition,
    warn: &mut dyn FnMut(Warning),
) {
    if block_def.block_size < 100.0
        && block_def.coordinate(evidence) == BlockCoordinate::BasePairs(NO_MAP_BLOCK_SIZE_BP)
    {
        warn(Warning::NoGeneticMap);
    }
}

/// Fewest jackknife blocks before [`Warning::FewBlocks`]. With g blocks
/// the SE's own relative error is about 1/sqrt(2(g − 1)): 16% at 20.
pub const MIN_BLOCKS: usize = 20;

/// Fewest chromosomes for a leave-one-chromosome-out jackknife before
/// [`Warning::FewChromosomes`] (the SE's relative error is 24% at 10).
pub const MIN_JACKKNIFE_CHROMOSOMES: usize = 10;

/// Largest tolerated inflation of a chi-squared from g blocks and p
/// statistics before [`Warning::FewBlocksForF4`].
const MAX_INFLATION: f64 = 1.1;

/// How much a chi-squared of `p` statistics is inflated on average when
/// their covariance is estimated from `g` jackknife blocks rather than
/// known: Hotelling's T² from g samples has mean p (g − 1) / (g − p − 2),
/// against p for a known covariance. The jackknife's blocks are not
/// independent samples, so this is a guide. Infinite when g ≤ p + 2.
pub fn chisq_inflation(blocks: usize, statistics: usize) -> f64 {
    if blocks > statistics + 2 {
        (blocks - 1) as f64 / (blocks - statistics - 2) as f64
    } else {
        f64::INFINITY
    }
}

/// Warn when `blocks` is below [`MIN_BLOCKS`].
pub fn check_blocks(blocks: usize, warn: &mut dyn FnMut(Warning)) {
    if blocks < MIN_BLOCKS {
        warn(Warning::FewBlocks { blocks });
    }
}

/// Warn when a chi-squared of `statistics` f4 statistics from `blocks`
/// jackknife blocks is inflated by more than 10%.
pub fn check_blocks_for_f4(blocks: usize, statistics: usize, warn: &mut dyn FnMut(Warning)) {
    if chisq_inflation(blocks, statistics) > MAX_INFLATION {
        warn(Warning::FewBlocksForF4 { blocks, statistics });
    }
}

/// Warn when a jackknife runs over fewer than
/// [`MIN_JACKKNIFE_CHROMOSOMES`] chromosomes.
pub fn check_chromosomes(analysis: &str, chromosomes: usize, warn: &mut dyn FnMut(Warning)) {
    if chromosomes < MIN_JACKKNIFE_CHROMOSOMES {
        warn(Warning::FewChromosomes {
            analysis: analysis.to_string(),
            chromosomes,
        });
    }
}

impl fmt::Display for Warning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Warning::VcfRecordsSkipped {
                path,
                multiallelic,
                not_snp,
                reference_blocks,
            } => {
                write!(
                    f,
                    "{}: skipped {} records that are not biallelic SNPs ({multiallelic} \
                     multiallelic, {not_snp} indels or other non-ACGT alleles",
                    path.display(),
                    multiallelic + not_snp + reference_blocks
                )?;
                if *reference_blocks > 0 {
                    write!(f, ", {reference_blocks} gVCF reference blocks")?;
                }
                write!(f, ")")
            }
            Warning::FewBlocks { blocks } => write!(
                f,
                "only {blocks} jackknife blocks: standard errors, z and p-values from fewer than \
                 {MIN_BLOCKS} are rough (use more data or a smaller block size)"
            ),
            Warning::FewBlocksForF4 { blocks, statistics } => {
                let inflation = chisq_inflation(*blocks, *statistics);
                if inflation.is_finite() {
                    write!(
                        f,
                        "{blocks} jackknife blocks for {statistics} f4 statistics: chi-squared \
                         treats their jackknife covariance as known, which inflates the \
                         chi-squared about {inflation:.2}-fold here, so p is too small (use more \
                         blocks or fewer populations)"
                    )
                } else {
                    write!(
                        f,
                        "{blocks} jackknife blocks for {statistics} f4 statistics: too few to \
                         estimate their covariance, so chi-squared and p mean nothing (use more \
                         blocks or fewer populations)"
                    )
                }
            }
            Warning::FewChromosomes {
                analysis,
                chromosomes,
            } => write!(
                f,
                "{analysis}: the jackknife over {chromosomes} chromosomes (fewer than \
                 {MIN_JACKKNIFE_CHROMOSOMES}) gives a rough standard error"
            ),
            Warning::OneAllele {
                population,
                statistic,
            } => write!(
                f,
                "{population} has at most one allele at every SNP (as a single pseudo-haploid \
                 sample): its sampling bias cannot be corrected, so {statistic} comes out too large \
                 (f4, and f3 with it as a source, are not affected)"
            ),
            Warning::FewSourceAlleles {
                source,
                mean_alleles,
            } => write!(
                f,
                "DATES: source {source} has {mean_alleles:.1} observed alleles per SNP used (fewer \
                 than {MIN_SOURCE_ALLELES}; a SNP needs only one called sample): its frequencies, the \
                 SNP weights, are noisy, which weakens the signal and widens the SE"
            ),
            Warning::LdRisesWithDistance { tool, generations } => write!(
                f,
                "{tool}: the fitted ancestry LD rises with distance instead of decaying, so the \
                 data show no admixture to date: the {generations:.4} generations reported is not a \
                 date"
            ),
            Warning::DecayAtSearchEdge {
                tool,
                generations,
                range: (lo, hi),
            } => write!(
                f,
                "{tool}: the best fit is at the edge of the decay searched ({lo:.4} to {hi:.0} \
                 generations), so the LD curve determines no date: the \
                 {generations:.4} generations reported is not a date"
            ),
            Warning::DecayNoBetterThanConstant {
                tool,
                generations,
                test,
            } => write!(
                f,
                "{tool}: the decay fits the LD curve no better than a constant does (F = {:.2}, \
                 p = {:.2} over {} bins), so the curve shows no admixture LD to date: the \
                 {generations:.4} generations reported is not a date",
                test.f, test.p, test.bins
            ),
            Warning::UndatedJackknifeFits { tool, chromosomes } => {
                // each left out on its own: "1, 11 or 21"
                let named = match chromosomes.split_last() {
                    Some((last, rest)) if !rest.is_empty() => {
                        format!("{} or {last}", rest.join(", "))
                    }
                    _ => chromosomes.join(""),
                };
                write!(
                    f,
                    "{tool}: with chromosome {named} left out the curve determines no date (its LD \
                     rises with distance, or its best fit is at the edge of the decay searched), so \
                     the jackknife built from those fits does not measure the date's error"
                )
            }
            Warning::EmptyLdBins {
                tool,
                empty,
                fitted,
            } => write!(
                f,
                "{tool}: {empty} of the {fitted} LD bins fitted have no SNP pair, so their LD is 0 for \
                 want of data and the fit is pulled toward no LD: the curve is too sparse to date \
                 (too few SNPs called in the admixed population and both sources)"
            ),
            Warning::KingWithoutHeterozygotes { samples } => {
                let shown: Vec<&str> = samples.iter().take(5).map(String::as_str).collect();
                let more = if samples.len() > 5 { ", ..." } else { "" };
                write!(
                    f,
                    "KING-robust needs heterozygous calls: {} sample(s) have none (pseudo-haploid?), \
                     so their kinship is minus infinity, as in PLINK 2 ({}{more}); use READ \
                     (read_kinship, --method read) for pseudo-haploid data",
                    samples.len(),
                    shown.join(", ")
                )
            }
            Warning::ReadFewPairs { pairs } => write!(
                f,
                "READ: normalized by {pairs} pairs (fewer than {MIN_READ_PAIRS}); its thresholds \
                 take the norm to be the P0 of unrelated pairs, so with this few pairs, or with \
                 many relatives, the degrees are unreliable (give the P0 of unrelated pairs from a \
                 larger set as norm_value, --norm-value)"
            ),
            Warning::ProjectionMissingData {
                samples,
                max_fraction,
            } => write!(
                f,
                "{samples} projected sample(s) miss more than {:.0}% of the PCA's SNPs (up to \
                 {:.0}%): projection by dot product counts a missing genotype as 0, which pulls a \
                 sample toward the origin in proportion; project by least squares (lsqproject, \
                 --lsqproject)",
                MAX_PROJECTION_MISSING * 100.0,
                max_fraction * 100.0
            ),
            Warning::PcaNullComponent {
                first,
                asked,
                lsqproject,
            } => write!(
                f,
                "PCA: PC{first} (of {asked} asked for) has eigenvalue 0, so its coordinates{} are \
                 arbitrary{}: ask for {}",
                if first < asked { ", and those of the later ones," } else { "" },
                if *lsqproject {
                    ", and with lsqproject so is every coordinate of the projected samples"
                } else {
                    ""
                },
                if *first > 1 {
                    format!("at most {} components", first - 1)
                } else {
                    "fewer components".to_string()
                }
            ),
            Warning::LowCoveragePcaSamples {
                samples,
                max_fraction,
            } => write!(
                f,
                "{samples} PCA sample(s) miss more than half of the SNPs (up to {:.0}%): the axes are \
                 best built from well-covered samples, with low-coverage ones projected \
                 (project_pops with lsqproject, --project-pops --lsqproject)",
                max_fraction * 100.0
            ),
            Warning::KingFewSnps { pairs, fewest } => write!(
                f,
                "{pairs} pair(s) share fewer than {MIN_KING_SNPS} SNPs (as few as {fewest}): KING-robust \
                 gives no standard error, and its kinship from so few SNPs is noisy; for \
                 low-coverage samples use READ (read_kinship, --method read)"
            ),
            Warning::FewSnpsKept {
                kept,
                read,
                maxmiss,
            } => {
                let rule = if *maxmiss == 0.0 {
                    "with maxmiss 0 a SNP missing in any population is dropped".to_string()
                } else {
                    format!(
                        "with maxmiss {maxmiss} a SNP missing in more than that share of the \
                         populations is dropped"
                    )
                };
                write!(
                    f,
                    "f2 blocks keep {kept} of the {read} SNPs read ({:.2}%): {rule}, so a few \
                     populations with little data leave few SNPs, and every statistic rests on \
                     these alone. Raise maxmiss, or extract the populations of each model on \
                     their own",
                    *kept as f64 / *read as f64 * 100.0
                )
            }
            Warning::PanelsDiffer { shared, smaller } => write!(
                f,
                "file A and file B share {shared} SNPs by position, {:.0}% of the smaller panel \
                 ({smaller}): the merged data keep only these, a panel of their own, so compare \
                 f-statistics only among populations taken from the merged data",
                *shared as f64 / *smaller as f64 * 100.0
            ),
            Warning::NoGeneticMap => write!(
                f,
                "no genetic map (every SNP at the same map position): jackknife blocks are 2 Mb of \
                 base-pair position, as admixtools2, shorter than the 5 cM default, so standard \
                 errors come out slightly small; add genetic positions to the .snp or .bim file"
            ),
        }
    }
}

/// A sink that drops every warning.
pub fn ignore(_: Warning) {}

#[cfg(test)]
mod tests;
