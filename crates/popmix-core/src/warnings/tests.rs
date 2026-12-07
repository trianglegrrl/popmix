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
         covariance as known, which inflates the chi-squared about 1.10-fold here, so p is too \
         small (use more blocks or fewer populations)"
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
        "DATES: the jackknife over 3 chromosomes (fewer than 10) gives a rough standard error"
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

/// hardening/sweep_rolloff.py on hardening/ancient_pool.py's pool,
/// rolloff009: 96 bins of noise, a decay fit 1.4% better than a constant
const FLAT: FitTest = FitTest {
    f: 0.6472,
    p: 0.5259,
    bins: 96,
};
/// tests/golden/rolloff aadr_asw: ASW from YRI and CEU
const DECAYS: FitTest = FitTest {
    f: 2309.0,
    p: 5.5e-80,
    bins: 196,
};

#[test]
fn the_fit_test_is_f_on_the_parameters_the_decay_adds() {
    let t = FitTest::new(0.013726, 96, 3);
    let f = (0.013726 / 2.0) / ((1.0 - 0.013726) / 93.0);
    assert!((t.f - f).abs() < 1e-12 * f);
    // F(2, m) has the upper tail (1 + 2F/m)^(-m/2)
    let p = (1.0 + 2.0 * f / 93.0).powf(-46.5);
    assert!((t.p - p).abs() < 1e-10 * p);
    assert_eq!(t.bins, 96);
}

#[test]
fn a_fit_test_without_residual_freedom_is_no_test() {
    assert!(FitTest::new(0.5, 3, 3).p.is_nan());
}

#[test]
fn a_decay_fit_no_better_than_a_constant_warns() {
    let warned = collect(|w| check_decay_fit("ROLLOFF", 217.3, 1668.1, (0.01, 6000.0), FLAT, w));
    assert_eq!(
        warned[0].to_string(),
        "ROLLOFF: the decay fits the LD curve no better than a constant does (F = 0.65, p = 0.53 \
         over 96 bins), so the curve shows no admixture LD to date: the 1668.1000 generations \
         reported is not a date"
    );
    assert_eq!(warned.len(), 1);
}

#[test]
fn a_decay_fit_warns_when_ld_rises_with_distance() {
    // hardening/sweep_dates.py dates014: France_Mesolithic.AG from
    // France_Magdalenian.AG and Orcadian.DG, amplitude -5.76
    let warned = collect(|w| check_decay_fit("DATES", -5.76, 1e-4, (0.01, 500.0), FLAT, w));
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
        let warned = collect(|w| check_decay_fit("DATES", 1e-3, g, (lo, hi), FLAT, w));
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
        collect(|w| check_decay_fit("ROLLOFF", 1e-3, 50.0, (0.01, 6000.0), DECAYS, w)),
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
        "ROLLOFF: with chromosome 1 or 11 left out the curve determines no date (its LD rises \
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
fn undated_left_out_fits_are_named_one_or_another() {
    let named = |chromosomes: &[&str]| {
        Warning::UndatedJackknifeFits {
            tool: "DATES".to_string(),
            chromosomes: chromosomes
                .iter()
                .map(std::string::ToString::to_string)
                .collect(),
        }
        .to_string()
    };
    assert!(named(&["5"]).starts_with("DATES: with chromosome 5 left out the curve"));
    assert!(named(&["1", "11", "21"]).starts_with("DATES: with chromosome 1, 11 or 21 left out"));
}

#[test]
fn a_decay_in_the_last_cell_of_the_search_is_at_its_edge() {
    // hardening/ancient_pool.py: 19999.42 of 20000 generations, on a fit
    // error flat from 5000 up
    let fits = vec![
        ("5".to_string(), 0.5, 19999.42),
        ("6".to_string(), 0.5, 19800.0),
    ];
    let warned = collect(|w| check_jackknife_fits("DATES", &fits, (0.0001, 20000.0), w));
    assert_eq!(
        warned,
        vec![Warning::UndatedJackknifeFits {
            tool: "DATES".to_string(),
            chromosomes: vec!["5".to_string()],
        }]
    );
}

#[test]
fn a_component_with_eigenvalue_zero_warns() {
    let eig = [2.7, 1.9, 0.2, 1e-17, 0.0];
    assert_eq!(
        collect(|w| check_pca_null_components(&eig, 3, true, w)),
        vec![]
    );
    let warned = collect(|w| check_pca_null_components(&eig, 5, true, w));
    assert_eq!(
        warned[0].to_string(),
        "PCA: PC4 (of 5 asked for) has eigenvalue 0, so its coordinates, and those of the later \
         ones, are arbitrary, and with lsqproject so is every coordinate of the projected samples: \
         ask for at most 3 components"
    );
    assert_eq!(
        collect(|w| check_pca_null_components(&eig, 4, false, w))[0].to_string(),
        "PCA: PC4 (of 4 asked for) has eigenvalue 0, so its coordinates are arbitrary: ask for \
         at most 3 components"
    );
}

#[test]
fn empty_fitted_bins_warn() {
    assert_eq!(
        collect(|w| check_empty_bins("DATES", &[3, 1, 9], w)),
        vec![]
    );
    assert_eq!(
        collect(|w| check_empty_bins("DATES", &[3, 0, 9, 0], w))[0].to_string(),
        "DATES: 2 of the 4 LD bins fitted have no SNP pair, so their LD is 0 for want of data and \
         the fit is pulled toward no LD: the curve is too sparse to date (too few SNPs called in the \
         admixed population and both sources)"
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
         kinship is minus infinity, as in PLINK 2 (S1, S2, S3, S4, S5, ...); use READ (read_kinship, \
         --method read) for pseudo-haploid data"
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
         other non-ACGT alleles)"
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
         other non-ACGT alleles, 4 gVCF reference blocks)"
    );
}
