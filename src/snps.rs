use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::fmt;

/// The two alleles at a SNP position, e.g. ('C', 'T').
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Alleles(pub char, pub char);

pub type SnpMap = HashMap<String, HashMap<u64, Alleles>>;

// Error type
#[derive(Debug)]
pub enum ParseError {
    Io(std::io::Error),
    MalformedLine { line_no: usize, line: String, reason: &'static str },
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ParseError::Io(e) => write!(f, "I/O error: {e}"),
            ParseError::MalformedLine { line_no, line, reason } =>
                write!(f, "Line {line_no}: {reason} — {line:?}"),
        }
    }
}

impl std::error::Error for ParseError {}
impl From<std::io::Error> for ParseError { fn from(e: std::io::Error) -> Self { ParseError::Io(e) } }


/// Parse a SNP file into a `SnpMap`.
///
/// File format (tab-separated):
/// ```
/// CP165600.1_1825  62  C,T
/// CP165600.1_1825  67  A,G
/// ```
pub fn parse_snp_file(path: impl AsRef<Path>) -> Result<SnpMap, ParseError> {
    let reader = BufReader::new(File::open(path)?);
    let mut map: SnpMap = HashMap::new();

    for (idx, line_result) in reader.lines().enumerate() {
        let line_no = idx + 1;
        let line = line_result?;
        let line = line.trim();

        if line.is_empty() || line.starts_with('#') {
            continue;
        }

        let cols: Vec<&str> = line.split_whitespace().collect();

        if cols.len() != 3 {
            return Err(ParseError::MalformedLine {
                line_no,
                line: line.to_string(),
                reason: "expected exactly 3 whitespace-separated columns",
            });
        }

        let gene_id = cols[0].to_string();

        let position: u64 = cols[1].parse().map_err(|_| ParseError::MalformedLine {
            line_no,
            line: line.to_string(),
            reason: "position (column 2) is not a valid integer",
        })?;

        let alleles = parse_alleles(cols[2]).ok_or(ParseError::MalformedLine {
            line_no,
            line: line.to_string(),
            reason: "alleles (column 3) must be two single characters separated by a comma",
        })?;

        map.entry(gene_id)
            .or_default()
            .insert(position, alleles);
    }

    Ok(map)
}

fn parse_alleles(s: &str) -> Option<Alleles> {
    let (a, b) = s.split_once(',')?;
    let a = a.trim().chars().next()?;
    let b = b.trim().chars().next()?;
    Some(Alleles(a, b))
}

