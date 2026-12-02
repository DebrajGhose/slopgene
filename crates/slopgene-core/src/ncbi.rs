//! Records fetched from NCBI by accession, through its E-utilities. `efetch` answers with the
//! record as GenBank or GenPept text, which the GenBank reader turns into a document, so a
//! fetched record carries its features, its description and its references. Nucleotide records
//! come from the `nuccore` database and proteins from `protein`. An accession is looked for in
//! the database its shape points to first, and in the other when that one has no such record.
//!
//! `SLOPGENE_NCBI_API` names another server to fetch from, as the tests do. An `NCBI_API_KEY`
//! in the environment goes on every request, which lets NCBI allow more requests a second.

use crate::error::{Error, Result};
use crate::io::{self, Format};
use crate::model::Document;
use std::time::Duration;

/// Where NCBI serves E-utilities.
pub const DEFAULT_API: &str = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils";

/// What to fetch: one accession, whole or a stretch of it, as it is or reverse-complemented.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Request {
    /// An accession, with or without its version: `U55762`, `NM_000546.6`, `P04637`.
    pub accession: String,
    /// A stretch of the record, 1-based and inclusive, as NCBI numbers it.
    pub range: Option<(usize, usize)>,
    /// The reverse complement of the record, or of the stretch.
    pub revcomp: bool,
}

/// The answer NCBI gave to one request.
enum Answer {
    /// The body of a successful answer, which may still be an error in words.
    Text(String),
    /// A status NCBI returns for an id it does not know.
    Missing,
    /// A status that means the request failed for a reason of NCBI's, not the id's: it is
    /// throttling us, or it is unwell. Trying the other database would learn nothing, and
    /// calling the record missing would be a lie.
    Busy(u16),
}

/// The server to fetch from: NCBI, or the one `SLOPGENE_NCBI_API` names.
fn api_base() -> String {
    std::env::var("SLOPGENE_NCBI_API").unwrap_or_else(|_| DEFAULT_API.to_string())
}

/// Fetch one record from NCBI.
pub fn fetch(request: &Request) -> Result<Document> {
    fetch_from(&api_base(), request)
}

/// A 1-based range such as `1000..2500`, as `--range` and the scripts take it. It counts from 1
/// and runs forwards, since NCBI numbers a record that way.
pub fn parse_range(text: &str) -> Result<(usize, usize)> {
    let (a, b) = text.trim().split_once("..").ok_or_else(|| Error::Invalid(format!("'{text}' is not a range such as 1000..2500")))?;
    let number = |s: &str| s.trim().replace(',', "").parse::<usize>().map_err(|_| Error::Invalid(format!("'{text}' is not a range such as 1000..2500")));
    let (start, end) = (number(a)?, number(b)?);
    if start == 0 || end < start {
        return Err(Error::Invalid(format!("the range {text} must count from 1 and run forwards")));
    }
    Ok((start, end))
}

/// Fetch one record from the E-utilities served at `base`.
pub fn fetch_from(base: &str, request: &Request) -> Result<Document> {
    let accession = request.accession.trim();
    let allowed = |b: u8| b.is_ascii_alphanumeric() || b == b'.' || b == b'_' || b == b'-';
    if accession.is_empty() || !accession.bytes().all(allowed) {
        return Err(Error::Invalid(format!("'{accession}' is not an accession such as U55762 or NM_000546.6")));
    }
    // A bare number is a GI or a Gene ID, not an accession. NCBI answers a GI with a real
    // record, so letting one through would hand back the wrong molecule without a word.
    if accession.bytes().all(|b| b.is_ascii_digit()) {
        return Err(Error::Invalid(format!(
            "'{accession}' is a bare number, not an accession. A GI number or a Gene ID names a different thing from an accession such as U55762 or NM_000546.6, and fetching it would give you a record you did not ask for"
        )));
    }
    if let Some((start, end)) = request.range
        && (start == 0 || end < start)
    {
        return Err(Error::Invalid(format!("the range {start}..{end} must count from 1 and run forwards")));
    }
    // The database the accession points to is asked first, and the other one when it has no
    // such record. A record that is not there comes back as a failed status or as a sentence
    // that starts with "Error", depending on the database.
    for (db, rettype) in databases(accession) {
        let mut url = format!("{}/efetch.fcgi?db={db}&id={accession}&rettype={rettype}&retmode=text&tool=slopgene", base.trim_end_matches('/'));
        if let Some((start, end)) = request.range {
            url.push_str(&format!("&seq_start={start}&seq_stop={end}"));
        }
        if request.revcomp {
            url.push_str("&strand=2");
        }
        if let Ok(key) = std::env::var("NCBI_API_KEY")
            && !key.trim().is_empty()
        {
            url.push_str(&format!("&api_key={}", key.trim()));
        }
        match get(&url)? {
            Answer::Text(text) if text.trim_start().starts_with("LOCUS") => return finish(&text, accession, request),
            // NCBI being busy or unwell says nothing about the accession, so it is reported as
            // what it is rather than as a record that does not exist.
            Answer::Busy(429) => {
                return Err(Error::Network(format!(
                    "NCBI is refusing requests for now (429). Wait and try again, or set NCBI_API_KEY to be allowed more of them: {accession} was not fetched"
                )));
            }
            Answer::Busy(status) => {
                return Err(Error::Network(format!("NCBI answered {status}, so {accession} was not fetched. That is NCBI's end, not the accession")));
            }
            Answer::Text(_) | Answer::Missing => continue,
        }
    }
    Err(Error::NotFound(format!("NCBI has no nucleotide or protein record called {accession}")))
}

/// The databases to ask, likeliest first, each with the format to ask for.
fn databases(accession: &str) -> [(&'static str, &'static str); 2] {
    let nucleotide = ("nuccore", "gbwithparts");
    let protein = ("protein", "gp");
    if looks_like_protein(accession) { [protein, nucleotide] } else { [nucleotide, protein] }
}

/// Whether an accession has the shape of a protein record: a RefSeq protein, a GenBank protein
/// (three letters and five or seven digits) or a UniProt accession.
fn looks_like_protein(accession: &str) -> bool {
    let id = accession.split('.').next().unwrap_or("").to_ascii_uppercase();
    if ["NP_", "XP_", "YP_", "WP_", "AP_"].iter().any(|prefix| id.starts_with(prefix)) {
        return true;
    }
    let bytes = id.as_bytes();
    let letters = bytes.iter().take_while(|b| b.is_ascii_alphabetic()).count();
    let rest_digits = bytes[letters..].iter().all(|b| b.is_ascii_digit());
    if letters == 3 && rest_digits && matches!(bytes.len() - letters, 5 | 7) {
        return true;
    }
    uniprot_like(bytes)
}

/// Whether an id is shaped like a UniProt accession: six characters such as P04637 or Q9UBK2,
/// or ten such as A0A024R161.
fn uniprot_like(id: &[u8]) -> bool {
    let digit = |b: u8| b.is_ascii_digit();
    let letter = |b: u8| b.is_ascii_uppercase();
    let either = |b: u8| b.is_ascii_uppercase() || b.is_ascii_digit();
    let opq = |b: u8| b"OPQ".contains(&b);
    match id.len() {
        6 => {
            (opq(id[0]) && digit(id[1]) && either(id[2]) && either(id[3]) && either(id[4]) && digit(id[5]))
                || (letter(id[0]) && !opq(id[0]) && digit(id[1]) && letter(id[2]) && either(id[3]) && either(id[4]) && digit(id[5]))
        }
        10 => {
            letter(id[0])
                && !opq(id[0])
                && digit(id[1])
                && letter(id[2])
                && either(id[3])
                && either(id[4])
                && digit(id[5])
                && letter(id[6])
                && either(id[7])
                && either(id[8])
                && digit(id[9])
        }
        _ => false,
    }
}

/// The record as a document, named after its accession and version. A stretch or a reverse
/// complement says so in the name, so a file of it is not taken for the whole record.
fn finish(text: &str, accession: &str, request: &Request) -> Result<Document> {
    let mut docs =
        io::read_bytes(text.as_bytes(), Some(Format::GenBank)).map_err(|e| Error::Parse(format!("the record {accession} could not be read: {e}")))?;
    if docs.is_empty() {
        return Err(Error::NotFound(format!("NCBI sent no record for {accession}")));
    }
    let mut doc = docs.swap_remove(0);
    let mut name = doc.meta.version.clone().or_else(|| doc.meta.accession.clone()).unwrap_or_else(|| accession.to_string());
    if let Some((start, end)) = request.range {
        name.push_str(&format!("_{start}-{end}"));
    }
    if request.revcomp {
        name.push_str("_rc");
    }
    doc.name = name;
    Ok(doc)
}

/// GET a URL on a thread of its own with a roomy stack. A TLS handshake in a debug build takes
/// more stack than a main thread has, so the request runs where there is enough whoever calls.
fn get(url: &str) -> Result<Answer> {
    let url = url.to_string();
    let worker = std::thread::Builder::new()
        .stack_size(32 << 20)
        .spawn(move || request(&url))
        .map_err(|e| Error::Network(format!("could not start the request to NCBI: {e}")))?;
    worker.join().unwrap_or_else(|_| Err(Error::Network("the request to NCBI failed".into())))
}

/// GET a URL. A failed status is an answer, since it is how NCBI says an id is unknown. A
/// broken connection is an error.
fn request(url: &str) -> Result<Answer> {
    let agent = ureq::AgentBuilder::new()
        .timeout_connect(Duration::from_secs(15))
        .timeout_read(Duration::from_secs(120))
        .user_agent(&format!("slopgene/{} (+{})", env!("CARGO_PKG_VERSION"), env!("CARGO_PKG_REPOSITORY")))
        .build();
    match agent.get(url).call() {
        Ok(response) => Ok(Answer::Text(response.into_string().map_err(|e| Error::Network(format!("could not read the answer from NCBI: {e}")))?)),
        // 400 and 404 are how NCBI says it has no such id; 429 and the 5xx range are its own
        // trouble, and the two must not be told apart by guesswork further up.
        Err(ureq::Error::Status(status, _)) if status == 429 || status >= 500 => Ok(Answer::Busy(status)),
        Err(ureq::Error::Status(_, _)) => Ok(Answer::Missing),
        Err(other) => Err(Error::Network(format!("could not reach NCBI: {other}"))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Read, Write};
    use std::net::TcpListener;

    const NUCLEOTIDE: &str = "LOCUS       TESTPLAS                  60 bp    DNA     circular SYN 01-JAN-2026
DEFINITION  A test plasmid.
ACCESSION   TEST1 X99999
VERSION     TEST1.1
FEATURES             Location/Qualifiers
     promoter        1..20
                     /label=\"pTest\"
     CDS             21..50
                     /label=\"orf\"
ORIGIN
        1 atgcatgcat gcatgcatgc atgcatgcat gcatgcatgc atgcatgcat gcatgcatgc
//
";

    const PROTEIN: &str = "LOCUS       PROT1                     12 aa            linear   SYN 01-JAN-2026
DEFINITION  A test protein.
ACCESSION   PROT1
VERSION     PROT1.1
FEATURES             Location/Qualifiers
     Region          1..6
                     /label=\"head\"
ORIGIN
        1 mskgeelftg vv
//
";

    const STRETCH: &str = "LOCUS       TESTPLAS                  10 bp    DNA     linear   SYN 01-JAN-2026
DEFINITION  A test plasmid.
ACCESSION   TEST1 REGION: 11..20
VERSION     TEST1.1
ORIGIN
        1 gcatgcatgc
//
";

    /// A server on a thread that answers E-utilities requests the way NCBI does: a record for
    /// the ids it knows, each in one database, and a sentence of apology for the rest.
    fn serve() -> String {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let base = format!("http://{}", listener.local_addr().unwrap());
        std::thread::spawn(move || {
            for stream in listener.incoming() {
                let Ok(mut stream) = stream else { break };
                let mut buffer = [0u8; 4096];
                let n = stream.read(&mut buffer).unwrap_or(0);
                let request = String::from_utf8_lossy(&buffer[..n]).to_string();
                let path = request.split_whitespace().nth(1).unwrap_or("/").to_string();
                let (status, body) = if path.contains("db=nuccore&id=TEST1&") && path.contains("seq_start=11&seq_stop=20") {
                    ("200 OK", STRETCH.to_string())
                } else if path.contains("db=nuccore&id=TEST1&") {
                    ("200 OK", NUCLEOTIDE.to_string())
                } else if path.contains("db=protein&id=PROT1&") {
                    ("200 OK", PROTEIN.to_string())
                } else if path.contains("db=protein") {
                    ("400 Bad Request", String::new())
                } else {
                    ("200 OK", "Error: Failed to understand id".to_string())
                };
                let _ = write!(stream, "HTTP/1.1 {status}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n", body.len());
                let _ = stream.write_all(body.as_bytes());
            }
        });
        base
    }

    #[test]
    fn a_nucleotide_record_is_read_with_its_features() {
        let base = serve();
        let doc = fetch_from(&base, &Request { accession: "TEST1".into(), ..Request::default() }).unwrap();
        assert_eq!((doc.name.as_str(), doc.len(), doc.is_circular()), ("TEST1.1", 60, true));
        assert_eq!(doc.features.iter().map(|f| f.name.as_str()).collect::<Vec<_>>(), ["pTest", "orf"]);
        assert_eq!(doc.meta.description, "A test plasmid");
    }

    #[test]
    fn a_stretch_and_its_reverse_complement_say_so_in_the_name() {
        let base = serve();
        let request = Request { accession: "TEST1".into(), range: Some((11, 20)), revcomp: true };
        let doc = fetch_from(&base, &request).unwrap();
        assert_eq!((doc.name.as_str(), doc.len()), ("TEST1.1_11-20_rc", 10));
        assert_eq!(parse_range("1,000..2500").unwrap(), (1000, 2500));
        assert!(parse_range("2500..1000").is_err());
        assert!(parse_range("0..10").is_err());
        assert!(parse_range("abc").is_err());
    }

    #[test]
    fn a_protein_is_found_in_the_protein_database() {
        let base = serve();
        // PROT1 is not shaped like a protein accession, so the nucleotide database is asked
        // first and apologises, and the protein database answers.
        assert!(!looks_like_protein("PROT1"));
        let doc = fetch_from(&base, &Request { accession: "PROT1".into(), ..Request::default() }).unwrap();
        assert_eq!((doc.name.as_str(), doc.len(), doc.molecule), ("PROT1.1", 12, crate::model::Molecule::Protein));
        assert_eq!(doc.features[0].name, "head");
    }

    #[test]
    fn an_unknown_accession_is_not_found() {
        let base = serve();
        let error = fetch_from(&base, &Request { accession: "NOPE1".into(), ..Request::default() }).unwrap_err();
        assert!(matches!(error, Error::NotFound(_)), "{error}");
        let error = fetch_from(&base, &Request { accession: "bad id".into(), ..Request::default() }).unwrap_err();
        assert!(matches!(error, Error::Invalid(_)), "{error}");
    }

    #[test]
    fn a_bare_number_is_refused_rather_than_fetched() {
        // A GI number or a Gene ID is a number, and NCBI answers a GI with a real record of
        // something else entirely. Fetching one would hand back the wrong molecule in silence,
        // so it is refused before the request goes out, with the reason said.
        let base = serve();
        for id in ["7157", "000546", "12"] {
            let error = fetch_from(&base, &Request { accession: id.into(), ..Request::default() }).unwrap_err();
            assert!(matches!(error, Error::Invalid(_)), "{id}: {error}");
            assert!(error.to_string().contains("bare number"), "{id}: {error}");
        }
        // An accession that merely holds digits is still an accession.
        assert!(!matches!(fetch_from(&base, &Request { accession: "TEST1".into(), ..Request::default() }), Err(Error::Invalid(_))));
    }

    /// Against NCBI itself, so it needs the network: `cargo test -p slopgene-core ncbi -- --ignored`.
    #[test]
    #[ignore]
    fn pbr322_comes_from_ncbi_with_its_features() {
        let doc = fetch(&Request { accession: "J01749".into(), ..Request::default() }).unwrap();
        assert_eq!((doc.name.as_str(), doc.len(), doc.is_circular()), ("J01749.1", 4361, true));
        let names: Vec<&str> = doc.features.iter().map(|f| f.name.as_str()).collect();
        assert!(names.iter().any(|n| n.contains("bla")) && names.iter().any(|n| n.contains("tet")), "{names:?}");
    }

    #[test]
    fn accession_shapes_tell_proteins_from_nucleotides() {
        for protein in ["NP_000537.3", "XP_011520018", "AAA59172.1", "CAA00000", "P04637", "Q9UBK2", "A0A024R161", "O15552"] {
            assert!(looks_like_protein(protein), "{protein}");
        }
        for nucleotide in ["U55762", "L09137.2", "NM_000546.6", "NC_000913.3", "AF043303", "MN908947.3", "J01749", "CP000000"] {
            assert!(!looks_like_protein(nucleotide), "{nucleotide}");
        }
    }
}
