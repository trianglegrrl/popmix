//! Each sample once: a sample file listing one twice is refused.
//!
//! A sample listed twice (a second .ind line and genotype column, say) would
//! be counted twice in its population, biasing every statistic of it. The
//! key is what names a sample in its format: the ID in an EIGENSTRAT .ind
//! or a VCF header; the family and ID together in a PLINK .fam or a PED, as
//! PLINK keys them (family data reuses IIDs such as `1` in every family).

use std::collections::HashMap;
use std::path::Path;

use popmix_core::{PopmixError, Result};

/// The samples seen so far, by key, with where each was first seen.
#[derive(Default)]
pub(crate) struct Seen(HashMap<String, usize>);

impl Seen {
    /// Note `key`, seen at `at` (a line number, or a column): an error
    /// naming both places if it was seen before, at line `line` of `path`.
    /// `place` says what `at` counts ("line", "sample column").
    pub(crate) fn note(
        &mut self,
        path: &Path,
        line: usize,
        key: &str,
        at: usize,
        place: &str,
    ) -> Result<()> {
        match self.0.insert(key.to_string(), at) {
            None => Ok(()),
            Some(first) => Err(PopmixError::parse(
                path,
                line,
                format!(
                    "sample '{key}' is listed twice (first on {place} {first}): a sample counted \
                     twice biases every statistic of its population; remove one copy, or \
                     rename one if they are different samples"
                ),
            )),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_key_seen_twice_is_an_error_naming_both_places() {
        let mut seen = Seen::default();
        let path = Path::new("x.ind");
        seen.note(path, 1, "s0", 1, "line").unwrap();
        seen.note(path, 2, "s1", 2, "line").unwrap();
        let err = seen.note(path, 3, "s0", 3, "line").unwrap_err().to_string();
        assert!(err.contains("line 3"), "{err}");
        assert!(
            err.contains("'s0' is listed twice (first on line 1)"),
            "{err}"
        );
    }
}
