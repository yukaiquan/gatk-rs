//! The checks HTSJDK makes on each record it reads: `SAMRecord.isValid`, and
//! `SAMUtils.validateCigar` when the CIGAR of a mapped read is first decoded.
//! GATK reads with `VALIDATION_STRINGENCY=STRICT` by default, which stops at
//! the first problem; `LENIENT` prints each one and goes on, `SILENT` checks
//! nothing.
use super::header::{Header, latin1};
use super::record::{
    FLAG_FIRST, FLAG_MATE_UNMAPPED, FLAG_PAIRED, FLAG_SECONDARY, FLAG_SUPPLEMENTARY, FLAG_UNMAPPED,
    Record,
};
use crate::Failure;

const FLAG_PROPER_PAIR: u16 = 0x2;
const FLAG_MATE_REVERSE: u16 = 0x20;
const FLAG_SECOND: u16 = 0x80;

/// `ValidationStringency`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Stringency {
    Strict,
    Lenient,
    Silent,
}

/// One `SAMValidationError`.
struct Problem {
    warning: bool,
    kind: &'static str,
    /// The record number goes into the message; HTSJDK leaves it out for
    /// problems found while decoding the CIGAR.
    numbered: bool,
    message: String,
}

impl Problem {
    fn error(kind: &'static str, message: impl Into<String>) -> Self {
        Self {
            warning: false,
            kind,
            numbered: true,
            message: message.into(),
        }
    }

    /// `SAMValidationError.toString`.
    fn text(&self, record: i64, name: &str) -> String {
        let severity = if self.warning { "WARNING" } else { "ERROR" };
        let number = if self.numbered && record > 0 {
            format!("Record {record}, ")
        } else {
            String::new()
        };
        format!(
            "{severity}::{}:{number}Read name {name}, {}",
            self.kind, self.message
        )
    }
}

/// Check `record`, the `number`th of the file (from 1). An error under
/// `STRICT`; printed under `LENIENT`.
/// `group` is the record's `RG` value.
pub(super) fn check(
    record: &Record,
    group: Option<&[u8]>,
    header: &Header,
    number: i64,
    stringency: Stringency,
) -> Result<(), Failure> {
    // HTSJDK cannot even build such a record.
    for (what, index) in [("", record.reference()), ("mate ", record.mate_reference())] {
        if index < -1 || index as i64 >= header.sequences.len() as i64 {
            return Err(Failure::malformed(format!(
                "read {}: {what}reference index {index} not found in sequence dictionary",
                latin1(record.name())
            )));
        }
    }
    if stringency == Stringency::Silent {
        return Ok(());
    }
    let problems = problems(record, group, header);
    if problems.is_empty() {
        return Ok(());
    }
    let name = latin1(record.name());
    if stringency == Stringency::Strict {
        return Err(Failure::malformed(format!(
            "SAM validation error: {}",
            problems[0].text(number, &name)
        )));
    }
    for p in &problems {
        eprintln!("Ignoring SAM validation error: {}", p.text(number, &name));
    }
    Ok(())
}

/// Every problem of `record`, in the order HTSJDK finds them.
fn problems(record: &Record, group: Option<&[u8]>, header: &Header) -> Vec<Problem> {
    let mut out = Vec::new();
    let flags = record.flags();
    let has = |bit: u16| flags & bit != 0;
    if !has(FLAG_PAIRED) {
        for (bit, kind, message) in [
            (
                FLAG_PROPER_PAIR,
                "INVALID_FLAG_PROPER_PAIR",
                "Proper pair flag should not be set for unpaired read.",
            ),
            (
                FLAG_MATE_UNMAPPED,
                "INVALID_FLAG_MATE_UNMAPPED",
                "Mate unmapped flag should not be set for unpaired read.",
            ),
            (
                FLAG_MATE_REVERSE,
                "INVALID_FLAG_MATE_NEG_STRAND",
                "Mate negative strand flag should not be set for unpaired read.",
            ),
            (
                FLAG_FIRST,
                "INVALID_FLAG_FIRST_OF_PAIR",
                "First of pair flag should not be set for unpaired read.",
            ),
            (
                FLAG_SECOND,
                "INVALID_FLAG_SECOND_OF_PAIR",
                "Second of pair flag should not be set for unpaired read.",
            ),
        ] {
            if has(bit) {
                out.push(Problem::error(kind, message));
            }
        }
        if record.mate_reference() != -1 {
            out.push(Problem::error(
                "INVALID_MATE_REF_INDEX",
                "MRNM should not be set for unpaired read.",
            ));
            out.push(Problem::error(
                "INVALID_UNPAIRED_MATE_REFERENCE",
                format!(
                    "Unpaired read mate reference is {} not * for unpaired read",
                    header.sequences[record.mate_reference() as usize].name
                ),
            ));
        }
    } else {
        position(
            &mut out,
            header,
            record.mate_reference(),
            record.mate_position() + 1,
            true,
        );
        if record.mate_reference() == -1 && !has(FLAG_MATE_UNMAPPED) {
            out.push(Problem::error(
                "INVALID_FLAG_MATE_UNMAPPED",
                "Mapped mate should have mate reference name",
            ));
        }
        if !has(FLAG_FIRST) && !has(FLAG_SECOND) {
            out.push(Problem {
                warning: true,
                ..Problem::error(
                    "PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND",
                    "Paired read should be marked as first of pair or second of pair.",
                )
            });
        }
    }
    if record.template_length() == i32::MIN {
        out.push(Problem::error(
            "INVALID_INSERT_SIZE",
            "Insert size out of range",
        ));
    }
    let cigar = Cigar(record);
    if has(FLAG_UNMAPPED) {
        if has(FLAG_SECONDARY) {
            out.push(Problem::error(
                "INVALID_FLAG_NOT_PRIM_ALIGNMENT",
                "Secondary alignment flag should not be set for unmapped read.",
            ));
        }
        if has(FLAG_SUPPLEMENTARY) {
            out.push(Problem::error(
                "INVALID_FLAG_SUPPLEMENTARY_ALIGNMENT",
                "Supplementary alignment flag should not be set for unmapped read.",
            ));
        }
        if record.mapping_quality() != 0 {
            out.push(Problem::error(
                "INVALID_MAPPING_QUALITY",
                "MAPQ should be 0 for unmapped read.",
            ));
        }
    } else {
        // Decoding the CIGAR checks it first.
        cigar_problems(&mut out, record, &cigar, header);
        if cigar.len() == 0 {
            out.push(Problem::error(
                "INVALID_CIGAR",
                "CIGAR should have > zero elements for mapped read.",
            ));
        }
        if header.sequences.is_empty() {
            out.push(Problem::error(
                "MISSING_SEQUENCE_DICTIONARY",
                "Empty sequence dictionary.",
            ));
        }
        if record.reference() == -1 {
            out.push(Problem::error(
                "INVALID_FLAG_READ_UNMAPPED",
                "Mapped read should have valid reference name",
            ));
        }
    }
    if let Some(group) = group {
        let group = latin1(group);
        if header.read_group(&group).is_none() {
            out.push(Problem::error(
                "READ_GROUP_NOT_FOUND",
                format!("RG ID on SAMRecord not found in header: {group}"),
            ));
        }
    }
    position(
        &mut out,
        header,
        record.reference(),
        record.position() + 1,
        false,
    );
    if record.mate_reference() == -1 && record.mate_position() + 1 != 0 {
        out.push(Problem::error(
            "INVALID_UNALIGNED_MATE_START",
            format!(
                "The unaligned mate start position is {}, should be 0",
                record.position() + 1
            ),
        ));
    }
    let length = record.sequence_length() as i64;
    let covered: i64 = (0..cigar.len())
        .map(|i| cigar.at(i))
        .filter(|&c| matches!(c & 15, 0 | 1 | 4 | 7 | 8))
        .map(|c| i64::from(c >> 4))
        .sum();
    if length != 0 && covered != 0 && covered != length {
        out.push(Problem::error(
            "MISMATCH_CIGAR_SEQ_LENGTH",
            format!("CIGAR covers {covered} bases but the sequence is {length} read bases "),
        ));
    }
    out
}

/// `isValidReferenceIndexAndPosition`; `start` is 1-based, 0 for none.
fn position(out: &mut Vec<Problem>, header: &Header, reference: i32, start: i32, mate: bool) {
    let message = |text: String| if mate { format!("Mate {text}") } else { text };
    if reference == -1 {
        if start != 0 {
            out.push(Problem::error(
                "INVALID_ALIGNMENT_START",
                message("Alignment start should be 0 because reference name = *.".into()),
            ));
        }
        return;
    }
    if start == 0 {
        out.push(Problem::error(
            "INVALID_ALIGNMENT_START",
            message("Alignment start should != 0 because reference name != *.".into()),
        ));
    }
    let sequence = &header.sequences[reference as usize];
    if start > sequence.length {
        out.push(Problem::error(
            "INVALID_ALIGNMENT_START",
            message(format!(
                "Alignment start ({start}) must be <= reference sequence length ({}) on reference {}",
                sequence.length, sequence.name
            )),
        ));
    }
}

const M: u32 = 0;
const I: u32 = 1;
const D: u32 = 2;
const N: u32 = 3;
const S: u32 = 4;
const H: u32 = 5;
const P: u32 = 6;
const EQ: u32 = 7;
const X: u32 = 8;

/// The CIGAR of a record, as HTSJDK decodes it.
struct Cigar<'r, 'a>(&'r Record<'a>);

impl Cigar<'_, '_> {
    fn len(&self) -> usize {
        self.0.operations()
    }
    fn at(&self, i: usize) -> u32 {
        self.0.operation(i)
    }
}

fn real(op: u32) -> bool {
    matches!(op, M | EQ | X | I | D | N)
}

/// `Cigar.isValid`, then whether an aligned block runs past the reference.
fn cigar_problems(out: &mut Vec<Problem>, record: &Record, cigar: &Cigar, header: &Header) {
    let cigar_error = |kind: &'static str, warning: bool, message: &str| Problem {
        warning,
        kind,
        numbered: false,
        message: message.to_owned(),
    };
    if cigar.len() != 0 {
        let last = cigar.len() - 1;
        let op = |i: usize| cigar.at(i) & 15;
        let mut seen_real = false;
        for i in 0..cigar.len() {
            if cigar.at(i) >> 4 == 0 {
                out.push(cigar_error(
                    "INVALID_CIGAR",
                    false,
                    "CIGAR element with zero length",
                ));
            }
            match op(i) {
                H => {
                    if i != 0 && i != last {
                        out.push(cigar_error(
                            "INVALID_CIGAR",
                            false,
                            "Hard clipping operator not at start or end of CIGAR",
                        ));
                    }
                }
                S => {
                    let inside_hard =
                        "Soft clipping CIGAR operator can only be inside of hard clipping operator";
                    if i == 0 || i == last {
                    } else if i == 1 {
                        if !(cigar.len() == 3 && op(2) == H) && op(0) != H {
                            out.push(cigar_error("INVALID_CIGAR", false, inside_hard));
                        }
                    } else if i == last - 1 {
                        if op(last) != H {
                            out.push(cigar_error("INVALID_CIGAR", false, inside_hard));
                        }
                    } else {
                        out.push(cigar_error(
                            "INVALID_CIGAR",
                            false,
                            "Soft clipping CIGAR operator can at start or end of read, or be inside of hard clipping operator",
                        ));
                    }
                }
                o if real(o) => {
                    seen_real = true;
                    if matches!(o, I | D) {
                        for j in i + 1..cigar.len() {
                            let next = op(j);
                            if (real(next) && !matches!(next, I | D)) || next == P {
                                break;
                            }
                            if next == o {
                                out.push(cigar_error(
                                    "ADJACENT_INDEL_IN_CIGAR",
                                    true,
                                    &format!(
                                        "No M or N operator between pair of {} operators in CIGAR",
                                        if o == I { "I" } else { "D" }
                                    ),
                                ));
                            }
                        }
                    }
                }
                _ => {
                    // P
                    if i == 0 {
                    } else if i == last {
                        out.push(cigar_error(
                            "INVALID_CIGAR",
                            false,
                            "Padding operator not valid at end of CIGAR",
                        ));
                    } else if !real(op(i - 1)) || !real(op(i + 1)) {
                        out.push(cigar_error(
                            "INVALID_CIGAR",
                            false,
                            "Padding operator not between real operators in CIGAR",
                        ));
                    }
                }
            }
        }
        if !seen_real {
            out.push(cigar_error(
                "INVALID_CIGAR",
                false,
                "No real operator (M|I|D|N) in CIGAR",
            ));
        }
    }
    let reference = record.reference();
    if reference < 0 {
        return;
    }
    let length = i64::from(header.sequences[reference as usize].length);
    let mut at = i64::from(record.position()) + 1;
    for i in 0..cigar.len() {
        let c = cigar.at(i);
        let n = i64::from(c >> 4);
        match c & 15 {
            M | EQ | X => {
                if at + n - 1 > length {
                    out.push(cigar_error(
                        "CIGAR_MAPS_OFF_REFERENCE",
                        false,
                        "Read CIGAR M operator maps off end of reference",
                    ));
                    break;
                }
                at += n;
            }
            D | N => at += n,
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn header() -> Header {
        Header::parse(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:1000\n@RG\tID:g\tSM:s\n",
            vec![("c1".into(), 1000)],
        )
        .unwrap()
    }

    /// A record: flags, position, MAPQ, CIGAR as (length, op) and read length.
    fn record(flags: u16, pos: i32, mapq: u8, cigar: &[(u32, u32)], length: i32) -> Vec<u8> {
        let mut data = Vec::new();
        let reference: i32 = if pos < 0 { -1 } else { 0 };
        data.extend_from_slice(&reference.to_le_bytes());
        data.extend_from_slice(&pos.to_le_bytes());
        data.extend_from_slice(&[2, mapq, 0, 0]);
        data.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        data.extend_from_slice(&flags.to_le_bytes());
        data.extend_from_slice(&length.to_le_bytes());
        data.extend_from_slice(&(-1i32).to_le_bytes());
        data.extend_from_slice(&(-1i32).to_le_bytes());
        data.extend_from_slice(&0i32.to_le_bytes());
        data.extend_from_slice(b"r\0");
        for &(n, op) in cigar {
            data.extend_from_slice(&(n << 4 | op).to_le_bytes());
        }
        data.extend(std::iter::repeat_n(0x11, (length as usize).div_ceil(2)));
        data.extend(std::iter::repeat_n(30, length as usize));
        data
    }

    fn first(data: &[u8]) -> Option<String> {
        let r = Record::parse(data).unwrap();
        problems(&r, None, &header())
            .first()
            .map(|p| p.kind.to_owned())
    }

    #[test]
    fn finds_what_htsjdk_finds() {
        assert_eq!(first(&record(0, 10, 60, &[(10, M)], 10)), None);
        assert_eq!(
            first(&record(0, 10, 60, &[(5, M), (5, S), (5, M)], 15)).as_deref(),
            Some("INVALID_CIGAR")
        );
        assert_eq!(
            first(&record(0, 10, 60, &[(2, H), (5, S), (5, M)], 10)),
            None
        );
        assert_eq!(
            first(&record(0, 10, 60, &[(2, I), (3, I), (5, M)], 10)).as_deref(),
            Some("ADJACENT_INDEL_IN_CIGAR")
        );
        assert_eq!(
            first(&record(0, 10, 60, &[(2, I), (3, M), (3, I), (2, M)], 10)),
            None
        );
        assert_eq!(
            first(&record(0, 995, 60, &[(10, M)], 10)).as_deref(),
            Some("CIGAR_MAPS_OFF_REFERENCE")
        );
        assert_eq!(
            first(&record(0, 10, 60, &[(10, S)], 10)).as_deref(),
            Some("INVALID_CIGAR")
        );
        assert_eq!(
            first(&record(4, 10, 3, &[], 10)).as_deref(),
            Some("INVALID_MAPPING_QUALITY")
        );
        assert_eq!(
            first(&record(2, 10, 60, &[(10, M)], 10)).as_deref(),
            Some("INVALID_FLAG_PROPER_PAIR")
        );
        assert_eq!(
            first(&record(0, 10, 60, &[(8, M)], 10)).as_deref(),
            Some("MISMATCH_CIGAR_SEQ_LENGTH")
        );
        assert_eq!(
            first(&record(4, 1000, 0, &[], 10)).as_deref(),
            Some("INVALID_ALIGNMENT_START")
        );
        assert_eq!(first(&record(4, -1, 0, &[], 10)), None);
    }
}
