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
    /// Leave-one-chromosome-out fits that determine no date (as
    /// [`Warning::LdRisesWithDistance`] or [`Warning::DecayAtSearchEdge`]),
    /// from which the jackknife is built (hardening/sweep_rolloff.py).
    UndatedJackknifeFits {
        tool: String,
        chromosomes: Vec<String>,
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
    /// Samples that build the PCA's axes while missing much of their data;
    /// low-coverage samples are better projected (TASKS.md H10).
    LowCoveragePcaSamples { samples: usize, max_fraction: f64 },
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
    }
}

fn at_edge(generations: f64, (lo, hi): (f64, f64)) -> bool {
    generations <= lo * (1.0 + 1e-6) || generations >= hi * (1.0 - 1e-6)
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
                     multiallelic, {not_snp} indels or symbolic alleles",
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
                         treats their jackknife covariance as known, which inflates it about \
                         {inflation:.2}-fold here, so p is too small (use more blocks or fewer \
                         populations)"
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
                "{analysis}: the jackknife over {chromosomes} chromosomes gives a rough standard \
                 error (fewer than {MIN_JACKKNIFE_CHROMOSOMES})"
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
            Warning::UndatedJackknifeFits { tool, chromosomes } => write!(
                f,
                "{tool}: with chromosome {} left out the curve determines no date (its LD rises \
                 with distance, or its best fit is at the edge of the decay searched), so the \
                 jackknife built from those fits does not measure the date's error",
                chromosomes.join(", ")
            ),
            Warning::KingWithoutHeterozygotes { samples } => {
                let shown: Vec<&str> = samples.iter().take(5).map(String::as_str).collect();
                let more = if samples.len() > 5 { ", ..." } else { "" };
                write!(
                    f,
                    "KING-robust needs heterozygous calls: {} sample(s) have none (pseudo-haploid?), \
                     so their kinship is minus infinity, as in PLINK 2 ({}{more}); use READ \
                     (--method read) for pseudo-haploid data",
                    samples.len(),
                    shown.join(", ")
                )
            }
            Warning::ReadFewPairs { pairs } => write!(
                f,
                "READ: normalized by {pairs} pairs (fewer than {MIN_READ_PAIRS}); its thresholds \
                 take the norm to be unrelated pairs, so with this few, or with many relatives, the \
                 degrees are unreliable (give a norm value from a larger set)"
            ),
            Warning::ProjectionMissingData {
                samples,
                max_fraction,
            } => write!(
                f,
                "{samples} projected sample(s) miss more than 10% of the PCA's SNPs (up to {:.0}%): \
                 projection by dot product counts a missing genotype as 0, which pulls a sample \
                 toward the origin in proportion; project by least squares (lsqproject, \
                 --lsqproject)",
                max_fraction * 100.0
            ),
            Warning::LowCoveragePcaSamples {
                samples,
                max_fraction,
            } => write!(
                f,
                "{samples} PCA sample(s) miss more than half of the SNPs (up to {:.0}%): the axes are \
                 best built from well-covered samples, with low-coverage ones projected \
                 (--project-pops, with --lsqproject)",
                max_fraction * 100.0
            ),
            Warning::KingFewSnps { pairs, fewest } => write!(
                f,
                "{pairs} pair(s) share fewer than {MIN_KING_SNPS} SNPs (as few as {fewest}): KING-robust \
                 gives no standard error, and its kinship from so few SNPs is noisy; for \
                 low-coverage samples use --method read"
            ),
            Warning::PanelsDiffer { shared, smaller } => write!(
                f,
                "file A and file B share {shared} SNPs, {:.0}% of the smaller panel ({smaller}): \
                 the merged data keep only these, a panel of their own, so compare f-statistics \
                 only among populations taken from the merged data",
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
mod tests {
    use super::*;

    fn collect(f: impl FnOnce(&mut dyn FnMut(Warning))) -> Vec<Warning> {
        let mut out = Vec::new();
        f(&mut |w| out.push(w));
        out
    }

    #[test]
    fn few_blocks_warn_below_twenty() {
        assert_eq!(collect(|w| check_blocks(20, w)), vec![]);
        let warned = collect(|w| check_blocks(19, w));
        assert_eq!(warned, vec![Warning::FewBlocks { blocks: 19 }]);
        assert_eq!(
            warned[0].to_string(),
            "only 19 jackknife blocks: standard errors, z and p-values from fewer than 20 are \
             rough (use more data or a smaller block size)"
        );
    }

    #[test]
    fn the_inflation_is_hotellings() {
        // (g − 1) / (g − p − 2)
        assert_eq!(chisq_inflation(100, 6), 99.0 / 92.0);
        assert_eq!(chisq_inflation(8, 6), f64::INFINITY);
    }

    #[test]
    fn few_blocks_for_the_f4_statistics_warn_past_ten_percent() {
        // 6 statistics: 1.1 = (g − 1)/(g − 8) at g = 78
        assert_eq!(collect(|w| check_blocks_for_f4(79, 6, w)), vec![]);
        let warned = collect(|w| check_blocks_for_f4(77, 6, w));
        assert_eq!(
            warned[0].to_string(),
            "77 jackknife blocks for 6 f4 statistics: chi-squared treats their jackknife \
             covariance as known, which inflates it about 1.10-fold here, so p is too small (use \
             more blocks or fewer populations)"
        );
        let warned = collect(|w| check_blocks_for_f4(8, 6, w));
        assert_eq!(
            warned[0].to_string(),
            "8 jackknife blocks for 6 f4 statistics: too few to estimate their covariance, so \
             chi-squared and p mean nothing (use more blocks or fewer populations)"
        );
    }

    #[test]
    fn few_chromosomes_warn_below_ten() {
        assert_eq!(collect(|w| check_chromosomes("DATES", 10, w)), vec![]);
        let warned = collect(|w| check_chromosomes("DATES", 3, w));
        assert_eq!(
            warned[0].to_string(),
            "DATES: the jackknife over 3 chromosomes gives a rough standard error (fewer than 10)"
        );
    }

    fn snps(morgans: impl Fn(u32) -> f64) -> Vec<crate::genotypes::Snp> {
        (0..5u32)
            .map(|i| {
                crate::genotypes::Snp::new(
                    format!("rs{i}"),
                    crate::genotypes::Chromosome::Autosome(1),
                    1000 * (i + 1),
                    morgans(i),
                    'A',
                    'G',
                )
            })
            .collect()
    }

    fn map_warnings(s: &[crate::genotypes::Snp], block_size: f64) -> Vec<Warning> {
        let mut evidence = CoordinateEvidence::default();
        evidence.observe(s);
        collect(|w| check_genetic_map(&evidence, &BlockDefinition::new(block_size), w))
    }

    #[test]
    fn one_allele_says_which_statistic() {
        let w = Warning::OneAllele {
            population: "Chimp.REF".into(),
            statistic: "f3 with it as the target".into(),
        };
        assert_eq!(
            w.to_string(),
            "Chimp.REF has at most one allele at every SNP (as a single pseudo-haploid sample): its \
             sampling bias cannot be corrected, so f3 with it as the target comes out too large (f4, \
             and f3 with it as a source, are not affected)"
        );
    }

    #[test]
    fn few_source_alleles_warn_below_ten() {
        assert_eq!(collect(|w| check_source_alleles("French", 10.0, w)), vec![]);
        let warned = collect(|w| check_source_alleles("French", 3.25, w));
        assert_eq!(
            warned[0].to_string(),
            "DATES: source French has 3.2 observed alleles per SNP used (fewer than 10; a SNP needs \
             only one called sample): its frequencies, the SNP weights, are noisy, which weakens the \
             signal and widens the SE"
        );
    }

    #[test]
    fn a_decay_fit_warns_when_ld_rises_with_distance() {
        // hardening/sweep_dates.py dates014: France_Mesolithic.AG from
        // France_Magdalenian.AG and Orcadian.DG, amplitude -5.76
        let warned = collect(|w| check_decay_fit("DATES", -5.76, 1e-4, (0.01, 500.0), w));
        assert_eq!(
            warned[0].to_string(),
            "DATES: the fitted ancestry LD rises with distance instead of decaying, so the data \
             show no admixture to date: the 0.0001 generations reported is not a date"
        );
        assert_eq!(warned.len(), 1);
    }

    #[test]
    fn a_decay_fit_warns_at_either_edge_of_its_search_range() {
        let (lo, hi) = crate::dates::decay_search_range(0.1);
        for g in [lo, hi] {
            let warned = collect(|w| check_decay_fit("DATES", 1e-3, g, (lo, hi), w));
            assert_eq!(
                warned[0].to_string(),
                format!(
                    "DATES: the best fit is at the edge of the decay searched ({lo:.4} to {hi:.0} \
                     generations), so the LD curve determines no date: the {g:.4} \
                     generations reported is not a date"
                )
            );
        }
    }

    #[test]
    fn a_decay_fit_inside_its_range_with_ld_decaying_does_not_warn() {
        assert_eq!(
            collect(|w| check_decay_fit("ROLLOFF", 1e-3, 50.0, (0.01, 6000.0), w)),
            vec![]
        );
    }

    #[test]
    fn jackknife_fits_that_give_no_date_are_named() {
        // hardening/sweep_rolloff.py rolloff002: chromosome 1 left out at
        // the edge, 11 rising; 21 dates
        let fits = [
            ("1".to_string(), -1.3e11, 6000.0),
            ("11".to_string(), -383.0, 2073.0),
            ("21".to_string(), 0.02, 40.0),
        ];
        let warned = collect(|w| check_jackknife_fits("ROLLOFF", &fits, (0.01, 6000.0), w));
        assert_eq!(
            warned[0].to_string(),
            "ROLLOFF: with chromosome 1, 11 left out the curve determines no date (its LD rises \
             with distance, or its best fit is at the edge of the decay searched), so the \
             jackknife built from those fits does not measure the date's error"
        );
        assert_eq!(warned.len(), 1);
        assert_eq!(
            collect(|w| check_jackknife_fits("ROLLOFF", &fits[2..], (0.01, 6000.0), w)),
            vec![]
        );
    }

    #[test]
    fn king_names_the_samples_without_heterozygotes() {
        let w = Warning::KingWithoutHeterozygotes {
            samples: (1..=6).map(|i| format!("S{i}")).collect(),
        };
        assert_eq!(
            w.to_string(),
            "KING-robust needs heterozygous calls: 6 sample(s) have none (pseudo-haploid?), so their \
             kinship is minus infinity, as in PLINK 2 (S1, S2, S3, S4, S5, ...); use READ (--method \
             read) for pseudo-haploid data"
        );
    }

    #[test]
    fn read_with_few_pairs_warns() {
        assert_eq!(collect(|w| check_read_pairs(10, w)), vec![]);
        assert_eq!(
            collect(|w| check_read_pairs(3, w)),
            vec![Warning::ReadFewPairs { pairs: 3 }]
        );
    }

    #[test]
    fn projection_with_missing_data_warns_past_ten_percent() {
        assert_eq!(
            collect(|w| check_projection_missing(&[0.1, 0.05], w)),
            vec![]
        );
        assert_eq!(
            collect(|w| check_projection_missing(&[0.3, 0.05, 0.2], w)),
            vec![Warning::ProjectionMissingData {
                samples: 2,
                max_fraction: 0.3
            }]
        );
    }

    #[test]
    fn snps_without_a_map_warn() {
        let warned = map_warnings(&snps(|_| 0.0), 0.05);
        assert_eq!(warned, vec![Warning::NoGeneticMap]);
        assert!(warned[0].to_string().starts_with("no genetic map"));
    }

    #[test]
    fn a_map_or_base_pair_blocks_asked_for_do_not_warn() {
        assert_eq!(map_warnings(&snps(|i| f64::from(i) * 0.01), 0.05), vec![]);
        assert_eq!(map_warnings(&snps(|_| 0.0), 2e6), vec![]);
    }

    #[test]
    fn a_skipped_vcf_record_warning_says_how_many_and_why() {
        let w = Warning::VcfRecordsSkipped {
            path: "a.vcf".into(),
            multiallelic: 2,
            not_snp: 3,
            reference_blocks: 0,
        };
        assert_eq!(
            w.to_string(),
            "a.vcf: skipped 5 records that are not biallelic SNPs (2 multiallelic, 3 indels or \
             symbolic alleles)"
        );
        let gvcf = Warning::VcfRecordsSkipped {
            path: "a.g.vcf".into(),
            multiallelic: 0,
            not_snp: 1,
            reference_blocks: 4,
        };
        assert_eq!(
            gvcf.to_string(),
            "a.g.vcf: skipped 5 records that are not biallelic SNPs (0 multiallelic, 1 indels or \
             symbolic alleles, 4 gVCF reference blocks)"
        );
    }
}
