use std::process::{Command, Stdio};
use std::io::{BufRead, BufReader};
use std::fmt;

#[derive(Debug, Clone)]
pub struct BlastHit {
    pub qseqid: String,
    pub sseqid: String,
    pub pident: f64,
    pub length: u64,
    pub mismatch: u64,
    pub gapopen: u64,
    pub qstart: u64,
    pub qend: u64,
    pub sstart: u64,
    pub send: u64,
    pub evalue: f64,
    pub bitscore: f64,
    pub qlen: u64,
    pub slen: u64,
    pub qseq: String,
    pub sseq: String,
}


impl BlastHit {
    /// Parse a tab-separated line from BLAST outfmt 6 output.
    pub fn from_line(line: &str) -> Result<Self, BlastParseError> {
        let fields: Vec<&str> = line.split('\t').collect();

        if fields.len() != 16 {
            return Err(BlastParseError::WrongFieldCount {expected: 16, got: fields.len(), line: line.to_string()});
        }

        Ok(BlastHit {
            qseqid:   fields[0].to_string(),
            sseqid:   fields[1].to_string(),
            pident:   parse_field(fields[2], "pident")?,
            length:   parse_field(fields[3], "length")?,
            mismatch: parse_field(fields[4], "mismatch")?,
            gapopen:  parse_field(fields[5], "gapopen")?,
            qstart:   parse_field(fields[6], "qstart")?,
            qend:     parse_field(fields[7], "qend")?,
            sstart:   parse_field(fields[8], "sstart")?,
            send:     parse_field(fields[9], "send")?,
            evalue:   parse_field(fields[10], "evalue")?,
            bitscore: parse_field(fields[11], "bitscore")?,
            qlen:     parse_field(fields[12], "qlen")?,
            slen:     parse_field(fields[13], "slen")?,
            qseq:     fields[14].to_string(),
            sseq:     fields[15].to_string(),
        })
    }

    pub fn query_coverage(&self) -> f64 {
        self.length as f64 / self.qlen as f64 * 100.0
    }

    pub fn is_reverse(&self) -> bool {
        self.sstart > self.send
    }
}

// ERROR TYPE
#[derive(Debug)]
pub enum BlastParseError {
    WrongFieldCount { expected: usize, got: usize, line: String },
    FieldParseError { field: &'static str, value: String },
}

impl fmt::Display for BlastParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BlastParseError::WrongFieldCount { expected, got, line } => {
                write!(f, "Expected {expected} fields, got {got} in line: {line}")
            }
            BlastParseError::FieldParseError { field, value } => {
                write!(f, "Could not parse field '{field}' from value '{value}'")
            }
        }
    }
}
impl std::error::Error for BlastParseError {}



// Generic fields parser helper function
fn parse_field<T>(value: &str, field: &'static str) -> Result<T, BlastParseError> where T: std::str::FromStr
{
    value.parse::<T>().map_err(|_| BlastParseError::FieldParseError {
        field,
        value: value.to_string(),
    })
}


// Runnner
pub struct BlastConfig {
    pub query: String,
    pub subject: String,
    /// Any extra CLI args inserted before -outfmt, e.g. ["-evalue", "1e-5"]
    pub extra_args: Vec<String>,
}

impl BlastConfig {
    pub fn new(query: impl Into<String>, subject: impl Into<String>) -> Self {
        BlastConfig {
            query: query.into(),
            subject: subject.into(),
            extra_args: Vec::new(),
        }
    }

    pub fn arg(mut self, arg: impl Into<String>) -> Self {
        self.extra_args.push(arg.into());
        self
    }
}

/// Run `blastn` with the given config and return a parsed list of hits.
pub fn run_blastn(config: &BlastConfig) -> Result<Vec<BlastHit>, Box<dyn std::error::Error>> {
    let outfmt = "6 std qlen slen qseq sseq";

    let mut cmd = Command::new("blastn");
    cmd.arg("-query")
        .arg(&config.query)
        .arg("-subject")
        .arg(&config.subject);

    for arg in &config.extra_args {
        cmd.arg(arg);
    }

    cmd.arg("-outfmt").arg(outfmt);

    // Capture stdout, let stderr pass through to the terminal.
    cmd.stdout(Stdio::piped()).stderr(Stdio::inherit());

    let mut child = cmd.spawn().map_err(|e| {
        format!("Failed to launch blastn — is it installed and on PATH? ({e})")
    })?;

    let stdout = child.stdout.take().expect("stdout was piped");
    let reader = BufReader::new(stdout);

    let mut hits = Vec::new();
    let mut parse_errors = 0usize;

    for (line_no, line_result) in reader.lines().enumerate() {
        let line = line_result?;

        // Skip blank lines or comment lines (BLAST doesn't emit them in fmt 6, but be defensive).
        if line.is_empty() || line.starts_with('#') {
            continue;
        }

        match BlastHit::from_line(&line) {
            Ok(hit) => hits.push(hit),
            Err(e) => {
                eprintln!("Warning: parse error on line {}: {}", line_no + 1, e);
                parse_errors += 1;
            }
        }
    }

    let status = child.wait()?;
    if !status.success() {
        return Err(format!("blastn exited with status {status}").into());
    }

    if parse_errors > 0 {
        eprintln!("Total parse errors: {parse_errors}");
    }

    Ok(hits)
}
