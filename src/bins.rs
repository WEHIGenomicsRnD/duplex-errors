//! The fixed bins of the count table. They are written into the header of every output file, so
//! files from different runs stay comparable; change them only together with the oracle.

pub const BASES: [u8; 4] = *b"ACGT";

/// A binned dimension: the lower bound and label of each bin.
pub struct Bins {
    pub lower: &'static [u32],
    pub labels: &'static [&'static str],
}

impl Bins {
    /// Index of the last bin whose lower bound is at most `value` (values below the first bound go
    /// to the first bin).
    #[inline]
    pub fn index(&self, value: u32) -> usize {
        self.lower.iter().rposition(|&l| value >= l).unwrap_or(0)
    }

    pub fn len(&self) -> usize {
        self.labels.len()
    }
}

/// Read cycle: position in the consensus read counted from its 5' end (hard clips included).
pub const CYCLE: Bins = Bins {
    lower: &[0, 1, 2, 3, 5, 10, 20, 50],
    labels: &["0", "1", "2", "3-4", "5-9", "10-19", "20-49", "50+"],
};

/// Distance from the nearer fragment end: the cycle bins plus "unknown" (no mate on the same contig).
pub const FRAG_LABELS: [&str; 9] = [
    "0", "1", "2", "3-4", "5-9", "10-19", "20-49", "50+", "unknown",
];
pub const FRAG_UNKNOWN: usize = 8;

/// Family size: the read-level cD tag.
pub const FAMILY: Bins = Bins {
    lower: &[0, 4, 5, 6, 8, 11, 21, 51],
    labels: &["1-3", "4", "5", "6-7", "8-10", "11-20", "21-50", "51+"],
};

/// Per-base depth of the weaker and of the stronger strand (min and max of ad[i] and bd[i]).
pub const DEPTH: Bins = Bins {
    lower: &[0, 1, 2, 3, 4, 6, 11],
    labels: &["0", "1", "2", "3", "4-5", "6-10", "11+"],
};

/// Number of strand consensuses (ac, bc) that disagree with the called base (N counts as disagreeing).
pub const AGREEMENT: [&str; 3] = ["both_agree", "one_disagrees", "both_disagree"];

/// The dimensions of the count table, slowest first; the last one is the repeat class.
pub fn table_dims(n_classes: usize) -> [usize; 8] {
    [
        4,
        CYCLE.len(),
        FRAG_LABELS.len(),
        FAMILY.len(),
        DEPTH.len(),
        DEPTH.len(),
        AGREEMENT.len(),
        n_classes,
    ]
}

/// Row-major index of a count-table cell (the order of the rows in the counts file).
#[inline]
pub fn cell_index(dims: &[usize; 8], key: [usize; 8]) -> usize {
    key.iter()
        .zip(dims.iter())
        .fold(0, |acc, (&k, &d)| acc * d + k)
}

/// The key of a count-table cell from its index.
pub fn cell_key(dims: &[usize; 8], mut index: usize) -> [usize; 8] {
    let mut key = [0; 8];
    for i in (0..8).rev() {
        key[i] = index % dims[i];
        index /= dims[i];
    }
    key
}

#[inline]
pub fn base_index(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// FNV-1a 64-bit hash of the read name: ties events to molecules without storing names, and picks
/// the reads of the spot check independently of the sharding.
pub fn fnv1a64(data: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in data {
        h ^= b as u64;
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

/// num / den rounded half up to 6 decimals, in integer arithmetic so it matches the oracle exactly.
pub fn fraction6(num: u64, den: u64) -> String {
    let v = (num as u128 * 2_000_000 + den as u128) / (2 * den as u128);
    format!("{}.{:06}", v / 1_000_000, v % 1_000_000)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bin_edges() {
        assert_eq!(CYCLE.index(0), 0);
        assert_eq!(CYCLE.index(4), 3);
        assert_eq!(CYCLE.index(5), 4);
        assert_eq!(CYCLE.index(49), 6);
        assert_eq!(CYCLE.index(1000), 7);
        assert_eq!(FAMILY.index(0), 0);
        assert_eq!(FAMILY.index(3), 0);
        assert_eq!(FAMILY.index(4), 1);
        assert_eq!(FAMILY.index(51), 7);
        assert_eq!(DEPTH.index(5), 4);
        assert_eq!(DEPTH.index(11), 6);
    }

    #[test]
    fn cell_round_trip() {
        let dims = table_dims(3);
        let key = [3, 7, 8, 7, 6, 6, 2, 2];
        assert_eq!(cell_key(&dims, cell_index(&dims, key)), key);
        assert_eq!(cell_index(&dims, key), dims.iter().product::<usize>() - 1);
    }

    #[test]
    fn hash_and_fraction() {
        assert_eq!(fnv1a64(b""), 0xcbf2_9ce4_8422_2325);
        assert_eq!(fnv1a64(b"a"), 0xaf63_dc4c_8601_ec8c);
        assert_eq!(fraction6(1, 128), "0.007813");
        assert_eq!(fraction6(2, 3), "0.666667");
        assert_eq!(fraction6(5, 5), "1.000000");
    }
}
