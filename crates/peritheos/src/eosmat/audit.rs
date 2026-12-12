//! EOSMAT v5 record `check` headlines and per-material audit sidecars.
//!
//! This mirrors `peritheos/_eosmat_audit.py`. A bundled material is stored as
//! a record file (`<id>.eosmat`, whose records end with a short `check` block)
//! and an audit sidecar (`<id>.audit.json`) holding each record's evidence,
//! detailed `pressure_calibration` and other audit-only blocks. Merging the
//! sidecar restores the complete inline v5 document. Nothing here reclassifies
//! a record: `check.reproduction` is a fixed mapping of the stored assessment
//! status, `check.compared` a fixed mapping of its status and scope,
//! `check.why` is composed only from the stored coefficient comparison table,
//! `check.source_check` is a fixed renaming of the stored source-validation
//! status and `check.warning` is built only from stored coded restrictions.
//! Two curated texts are copied, never composed: `check.source_note` is the
//! per-record `primary_source_check.record_note` when one is written and the
//! verbatim `primary_source_check.finding` otherwise, and
//! `check.warning_reason` copies `scientific_validation.warning_reason`.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::{self, Display, Formatter};
use std::path::Path;

use serde_json::{Map, Value};

use super::parameter_units::{
    COMMON_PARAMETER_UNITS, MODEL_PARAMETER_UNITS, PARAMETER_DISPLAY_NAMES,
};
use super::{invalid_document, EosmatError};

/// Format discriminator of an EOSMAT v5 audit sidecar.
pub const EOSMAT_AUDIT_FORMAT: &str = "peritheos.eosmat-audit";

/// Record keys that describe how a record was checked, not what it is.
///
/// Bundled record files store these in the audit sidecar; every other record
/// key stays in the record file.
pub const AUDIT_RECORD_KEYS: &[&str] = &[
    "evidence",
    "pressure_calibration",
    "fit_input_inventory",
    "network_reconstruction_audit",
    "reproduction_audit",
    "numerical_reproduction",
    "validation_selection",
    "migration_corrections",
    "scope_history",
    "author_input_followup",
    "range_evidence",
    "superseded_record_text",
    "statement_corrections",
];

/// Keys of one `statement_corrections` entry, all required.
const STATEMENT_CORRECTION_KEYS: &[&str] = &[
    "corrected_on",
    "superseded_statement",
    "fields",
    "correction",
    "revision",
    "contradicted_by",
];

/// Audit blocks a correction never names: itself, and stored originals.
const UNCORRECTED_AUDIT_BLOCKS: &[&str] = &["statement_corrections", "superseded_record_text"];

/// Whether `path` is dotted keys, list positions written as integers.
fn is_dotted_path(path: &str) -> bool {
    let identifier = |text: &str| {
        text.chars()
            .next()
            .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
            && text.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')
    };
    let mut segments = path.split('.');
    identifier(segments.next().unwrap_or_default())
        && segments.all(|segment| {
            identifier(segment)
                || (!segment.is_empty() && segment.bytes().all(|b| b.is_ascii_digit()))
        })
}

/// A non-empty array of distinct strings, or `None`.
fn distinct_strings(value: Option<&Value>) -> Option<Vec<&str>> {
    let items: Vec<&str> = value?
        .as_array()?
        .iter()
        .map(Value::as_str)
        .collect::<Option<_>>()?;
    (!items.is_empty() && items.iter().collect::<BTreeSet<_>>().len() == items.len())
        .then_some(items)
}

/// How the endpoints of a stated pressure range were obtained: a record's
/// `validity.pressure_basis`, the `pressure_basis` of its `range_evidence`
/// block and the legacy top-level `pressure_range_status`.
pub const PRESSURE_BASIS_VALUES: &[&str] = &[
    "reported_exactly",
    "reported_qualitatively",
    "theoretical",
    "reference_parameterization",
];

/// Fields of a record's `range_evidence` audit block: the span of the data
/// behind the fit (the former experimental ranges, verbatim) and, where it
/// describes that span rather than `validity.pressure_gpa`, its pressure basis.
///
/// `legacy_validity` is export bookkeeping, not science: what a v3 export
/// needs to write the record as it was before the single-range migration
/// (`created: true`, or a dropped non-thermal `temperature_k`, verbatim).
const RANGE_EVIDENCE_FIELDS: &[&str] = &[
    "data_pressure_gpa",
    "data_temperature_k",
    "pressure_basis",
    "legacy_validity",
];

/// Free-text record fields whose replaced original text a record keeps in its
/// `superseded_record_text` audit block: `label`, `notes`, `validity_notes`
/// (`validity.notes`) and `thermal_notes` (`thermal.notes`). `null` means the
/// field was absent before.
const SUPERSEDED_TEXT_FIELDS: &[&str] = &["label", "notes", "validity_notes", "thermal_notes"];

const CHECK_KEYS: &[&str] = &[
    "reproduction",
    "compared",
    "why",
    "warning",
    "warning_reason",
    "source_check",
    "source_checked_on",
    "source_note",
    "audit",
];
/// Earlier names of v5 `check` fields. They are rejected, never reinterpreted.
const RENAMED_CHECK_KEYS: &[(&str, &str)] =
    &[("finding", "source_note"), ("source", "source_check")];
/// Maximum length of a `check.why` line, in characters.
pub const WHY_MAX_LENGTH: usize = 160;
/// Maximum length, in characters, of the curated per-record source note
/// `scientific_validation.primary_source_check.record_note`.
pub const RECORD_NOTE_MAX_LENGTH: usize = 300;
/// Maximum length, in characters, of `scientific_validation.warning_reason`
/// and its copy `check.warning_reason`.
pub const WARNING_REASON_MAX_LENGTH: usize = 140;

const REPORT_LEDGER: &str = "docs/data/primary-eos-refits.json";

const DO_NOT_USE_WARNING: &str = "Do not use.";
const HOLD_WARNING: &str = "Default selection on hold pending review.";
const EXPLICIT_SELECTION_WARNING: &str = "Never chosen automatically; select it explicitly.";

/// Headline outcome of a record's reconstruction assessment (`check.reproduction`).
///
/// This is a fixed mapping of `evidence.reproduction.assessment.status`:
/// `parity` is [`Reproduction::Reproduced`], `similar` is
/// [`Reproduction::Close`], `not_reproduced` is [`Reproduction::Disagrees`],
/// and every other or absent status is [`Reproduction::Untested`]. What was
/// compared is [`Compared`]. It is not a physical validation or a
/// recommendation for use.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Reproduction {
    /// The comparison named by [`Compared`] passed (`parity`).
    Reproduced,
    /// The comparison agreed within the stated similarity scope (`similar`).
    Close,
    /// The comparison did not agree (`not_reproduced`).
    Disagrees,
    /// No comparison gave a result, or none could be attempted.
    Untested,
}

impl Reproduction {
    /// The EOSMAT `check.reproduction` spelling.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Reproduced => "reproduced",
            Self::Close => "close",
            Self::Disagrees => "disagrees",
            Self::Untested => "untested",
        }
    }

    /// Parse a `check.reproduction` value.
    #[must_use]
    pub fn from_check(value: &str) -> Option<Self> {
        match value {
            "reproduced" => Some(Self::Reproduced),
            "close" => Some(Self::Close),
            "disagrees" => Some(Self::Disagrees),
            "untested" => Some(Self::Untested),
            _ => None,
        }
    }

    /// Map a stored `evidence.reproduction.assessment.status`.
    ///
    /// Unknown statuses are [`Reproduction::Untested`]; nothing is inferred.
    #[must_use]
    pub fn from_assessment_status(status: &str) -> Self {
        match status {
            "parity" => Self::Reproduced,
            "similar" => Self::Close,
            "not_reproduced" => Self::Disagrees,
            _ => Self::Untested,
        }
    }
}

impl Display for Reproduction {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.as_str())
    }
}

/// What a record's [`Reproduction`] headline refers to (`check.compared`).
///
/// A fixed mapping of the stored assessment status and scope: no assessment,
/// or status `not_refittable` or `not_assessed`, is [`Compared::Nothing`];
/// status `source_reconstruction` is [`Compared::SourceEquation`]; otherwise
/// scope `parameter_agreement` or `author_workflow` is
/// [`Compared::PublishedFit`], `independent_refit` is
/// [`Compared::PeritheosRefit`] and `source_equation` is
/// [`Compared::SourceEquation`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Compared {
    /// A refit of the source data compared with the published coefficients.
    PublishedFit,
    /// A rerun of a stored Peritheos refit under its own inputs; it says
    /// nothing about the original paper's coefficients.
    PeritheosRefit,
    /// The source equation or its calculated checkpoints were rebuilt.
    SourceEquation,
    /// Nothing could be compared (`none`).
    Nothing,
}

impl Compared {
    /// The EOSMAT `check.compared` spelling.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::PublishedFit => "published_fit",
            Self::PeritheosRefit => "peritheos_refit",
            Self::SourceEquation => "source_equation",
            Self::Nothing => "none",
        }
    }

    /// Parse a `check.compared` value.
    #[must_use]
    pub fn from_check(value: &str) -> Option<Self> {
        match value {
            "published_fit" => Some(Self::PublishedFit),
            "peritheos_refit" => Some(Self::PeritheosRefit),
            "source_equation" => Some(Self::SourceEquation),
            "none" => Some(Self::Nothing),
            _ => None,
        }
    }
}

impl Display for Compared {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.as_str())
    }
}

/// Primary-source review of a record (`check.source_check`).
///
/// A fixed renaming of `scientific_validation.status`, whose original codes
/// the audit sidecar and v3 exports keep.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SourceCheck {
    /// The values were checked against the primary source
    /// (`primary_source_validated`).
    Verified,
    /// The primary-source check is outstanding (`pending_primary_source_check`).
    Pending,
    /// The check found a discrepancy that is not resolved (`not_reproduced`).
    Unresolved,
    /// The check was deliberately deferred (`deferred`).
    Deferred,
}

impl SourceCheck {
    const ALL: [Self; 4] = [
        Self::Verified,
        Self::Pending,
        Self::Unresolved,
        Self::Deferred,
    ];

    /// The EOSMAT `check.source_check` spelling.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Verified => "verified",
            Self::Pending => "pending",
            Self::Unresolved => "unresolved",
            Self::Deferred => "deferred",
        }
    }

    /// The `scientific_validation.status` code this value renames.
    #[must_use]
    pub const fn status_code(self) -> &'static str {
        match self {
            Self::Verified => "primary_source_validated",
            Self::Pending => "pending_primary_source_check",
            Self::Unresolved => "not_reproduced",
            Self::Deferred => "deferred",
        }
    }

    /// Parse a `check.source_check` value.
    #[must_use]
    pub fn from_check(value: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|check| check.as_str() == value)
    }

    /// Rename a stored `scientific_validation.status` code.
    #[must_use]
    pub fn from_status_code(code: &str) -> Option<Self> {
        Self::ALL
            .into_iter()
            .find(|check| check.status_code() == code)
    }
}

impl Display for SourceCheck {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.as_str())
    }
}

/// Evidence object of a native record, or the flattened v3 record itself.
fn evidence(record: &Value) -> &Value {
    match record.get("evidence") {
        Some(value) if value.is_object() => value,
        _ => record,
    }
}

fn section<'a>(value: &'a Value, key: &str) -> Option<&'a Map<String, Value>> {
    value.get(key).and_then(Value::as_object)
}

fn assessment(record: &Value) -> Option<&Map<String, Value>> {
    evidence(record)
        .get("reproduction")
        .and_then(|reproduction| section(reproduction, "assessment"))
}

fn assessment_status(record: &Value) -> Option<String> {
    // Python maps `str(status)`; only string statuses can match a known value.
    assessment(record)
        .and_then(|assessment| assessment.get("status"))
        .map(|status| match status {
            Value::String(text) => text.clone(),
            other => other.to_string(),
        })
}

/// Map the stored assessment status of a record; anything else is untested.
pub(super) fn reproduction_headline(record: &Value) -> Reproduction {
    assessment_status(record).map_or(Reproduction::Untested, |status| {
        Reproduction::from_assessment_status(&status)
    })
}

/// Map the stored assessment status and scope (see [`Compared`]).
pub(super) fn compared_scope(record: &Value) -> Compared {
    let Some(assessment) = assessment(record) else {
        return Compared::Nothing;
    };
    let status = match assessment.get("status") {
        None | Some(Value::Null) => return Compared::Nothing,
        Some(Value::String(text)) => text.as_str(),
        // Python maps `str(status)`; no other value is a known status.
        Some(_) => "",
    };
    match status {
        "not_refittable" | "not_assessed" => Compared::Nothing,
        "source_reconstruction" => Compared::SourceEquation,
        _ => match assessment.get("scope").and_then(Value::as_str) {
            Some("parameter_agreement" | "author_workflow") => Compared::PublishedFit,
            Some("independent_refit") => Compared::PeritheosRefit,
            Some("source_equation") => Compared::SourceEquation,
            _ => Compared::Nothing,
        },
    }
}

/// Units `why` prints, as the record text standard writes them. EOSMAT stores
/// every volume per conventional cell in Å³ and every pressure in gigapascal; other
/// coefficient units come from [`parameter_unit`].
const WHY_VOLUME_UNIT: &str = "Å³";
const WHY_PRESSURE_UNIT: &str = "GPa";
/// The criterion flags of an assessment row and what a `false` one means: the
/// refit and published values differ by more than this.
const WHY_CRITERIA: [(&str, &str); 3] = [
    ("within_combined_2sigma", "twice the combined error"),
    ("similar", "the agreement limit"),
    ("within_reported_error", "the published error"),
];
/// From this relative difference (in percent) on, `why` gives the refit and
/// published values instead of a percentage.
const WHY_LARGE_PERCENT: f64 = 99.95;
/// The largest coefficients named when a line counts the failing ones.
const WHY_LARGEST: usize = 3;
/// With more failing coefficients than this, the line counts them.
const WHY_NAMED_AT_MOST: usize = 4;
/// A published value printed with more significant digits than this (a
/// computed conversion) is not repeated in full; the percentage is given.
const WHY_PRINTED_DIGITS: usize = 6;

/// Documented unit of one stored coefficient, or `None` when not stated.
///
/// This mirrors `parameter_unit` in `peritheos/_overview.py`; the tables are
/// generated from it (see [`parameter_units`](super::parameter_units)).
fn parameter_unit(
    model: &str,
    name: &str,
    volume_unit: &str,
    pressure_unit: &str,
) -> Option<String> {
    match name {
        "V0" => return Some(volume_unit.to_owned()),
        "K0" | "P0" => return Some(pressure_unit.to_owned()),
        "K0_double_prime" => return Some(format!("{pressure_unit}^-1")),
        _ => {}
    }
    MODEL_PARAMETER_UNITS
        .iter()
        .find(|(owner, parameter, _)| *owner == model && *parameter == name)
        .map(|(_, _, unit)| *unit)
        .or_else(|| {
            COMMON_PARAMETER_UNITS
                .iter()
                .find(|(parameter, _)| *parameter == name)
                .map(|(_, unit)| *unit)
        })
        .map(str::to_owned)
}

/// The coefficient's unit with a leading space; empty when dimensionless.
///
/// The owning model is the reference (`rt_eos.`) model unless the record's
/// thermal parameters hold the name. Native records name the models in
/// `model` and `thermal.model`, v3 exports in `eos.type` and `thermal.type`.
fn why_unit(record: &Value, parameter: &str) -> String {
    let mut model = match record.get("eos") {
        Some(Value::Object(eos)) => eos.get("type"),
        _ => record.get("model"),
    };
    let name = parameter.strip_prefix("rt_eos.").unwrap_or(parameter);
    if !parameter.starts_with("rt_eos.") {
        if let Some(Value::Object(thermal)) = record.get("thermal") {
            if let Some(Value::Object(parameters)) = thermal.get("parameters") {
                if parameters.contains_key(name) {
                    model = if thermal.contains_key("type") {
                        thermal.get("type")
                    } else {
                        thermal.get("model")
                    };
                }
            }
        }
    }
    let model = model.and_then(Value::as_str).unwrap_or("");
    match parameter_unit(model, name, WHY_VOLUME_UNIT, WHY_PRESSURE_UNIT) {
        Some(unit) if unit != "1" => format!(" {unit}"),
        _ => String::new(),
    }
}

fn parameter_text(row: &Map<String, Value>) -> String {
    match row.get("parameter") {
        Some(Value::String(text)) => text.clone(),
        Some(other) => other.to_string(),
        None => "None".to_owned(),
    }
}

/// The coefficient as the record summary shows it (`K0'`, `dK/dT`).
fn parameter_name(name: &str) -> String {
    let name = name.strip_prefix("rt_eos.").unwrap_or(name);
    PARAMETER_DISPLAY_NAMES
        .iter()
        .find(|(stored, _)| *stored == name)
        .map_or(name, |(_, shown)| *shown)
        .to_owned()
}

fn number(value: Option<&Value>) -> Option<f64> {
    value
        .and_then(Value::as_number)
        .and_then(serde_json::Number::as_f64)
}

/// Python's exponent spelling: a sign and at least two digits.
fn python_exponent(text: &str) -> String {
    let Some((mantissa, exponent)) = text.split_once('e') else {
        return text.to_owned();
    };
    let value: i32 = exponent.parse().unwrap_or_default();
    let sign = if value < 0 { '-' } else { '+' };
    format!("{mantissa}e{sign}{:02}", value.unsigned_abs())
}

/// A stored number as Python's `json.dumps` prints it, without a spurious
/// trailing `.0` for an integral float.
fn printed(value: &Value) -> String {
    let Some(number) = value.as_number() else {
        return value.to_string();
    };
    if !number.is_f64() {
        return number.to_string();
    }
    let float = number.as_f64().unwrap_or_default();
    if float.fract() == 0.0 && float.abs() < 1e15 {
        // Exact: an integral float below 1e15 converts without loss.
        #[allow(clippy::cast_possible_truncation)]
        return format!("{}", float as i64);
    }
    // Python's repr: shortest round-trip digits, scientific below 1e-4 and
    // from 1e16.
    let scientific = format!("{float:e}");
    let exponent: i32 = scientific
        .split_once('e')
        .and_then(|(_, exponent)| exponent.parse().ok())
        .unwrap_or_default();
    if (-4..16).contains(&exponent) {
        let text = format!("{float}");
        if text.contains('.') {
            text
        } else {
            format!("{text}.0")
        }
    } else {
        python_exponent(&scientific)
    }
}

/// A number as the record summary prints it: Python's `format(value, ".6g")`
/// (`format_number` in `peritheos/_overview.py`).
fn summary_number(value: f64) -> String {
    const SIGNIFICANT: i32 = 6;
    if value == 0.0 {
        return if value.is_sign_negative() { "-0" } else { "0" }.to_owned();
    }
    let scientific = format!("{value:.prec$e}", prec = SIGNIFICANT as usize - 1);
    let (mantissa, exponent) = scientific.split_once('e').unwrap_or((&scientific, "0"));
    let exponent: i32 = exponent.parse().unwrap_or_default();
    if !(-4..SIGNIFICANT).contains(&exponent) {
        let mantissa = mantissa.trim_end_matches('0').trim_end_matches('.');
        return python_exponent(&format!("{mantissa}e{exponent}"));
    }
    let decimals = usize::try_from(SIGNIFICANT - 1 - exponent).unwrap_or_default();
    let text = format!("{value:.decimals$}");
    if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.').to_owned()
    } else {
        text
    }
}

/// Significant digits of a printed number's mantissa.
fn significant_digits(printed: &str) -> usize {
    let lower = printed.to_lowercase();
    let mantissa = lower.split_once('e').map_or(lower.as_str(), |(m, _)| m);
    mantissa
        .chars()
        .filter(|c| *c != '-' && *c != '.')
        .skip_while(|c| *c == '0')
        .count()
}

/// Round to at most one digit more than the printed published value.
///
/// A published value in e-notation gives the refit one more significant
/// digit. Otherwise the refit gets one more decimal, without trailing zeros,
/// and is written in e-notation where the record summary would write it (an
/// exponent below -4 or from 6 on; `9.224e-05`, not `0.00009224`).
fn rounded_refit(refit: f64, published: &str) -> String {
    let lower = published.to_lowercase();
    if lower.contains('e') {
        let digits = significant_digits(&lower);
        return python_exponent(&format!("{refit:.digits$e}"));
    }
    let decimals = lower
        .split_once('.')
        .map_or(0, |(_, fraction)| fraction.len());
    let text = format!("{refit:.prec$}", prec = decimals + 1);
    let text = if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.')
    } else {
        &text
    };
    if text == "0" || text == "-0" {
        return "0".to_owned();
    }
    // The decimal exponent of the rounded text, read from its digits.
    let unsigned = text.trim_start_matches('-');
    let (whole, fraction) = unsigned.split_once('.').unwrap_or((unsigned, ""));
    let whole = whole.trim_start_matches('0');
    #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
    let power = if whole.is_empty() {
        -((fraction.len() - fraction.trim_start_matches('0').len()) as i32) - 1
    } else {
        whole.len() as i32 - 1
    };
    if (-4..6).contains(&power) {
        return text.to_owned();
    }
    let digits = unsigned
        .chars()
        .filter(char::is_ascii_digit)
        .collect::<String>()
        .trim_start_matches('0')
        .trim_end_matches('0')
        .len();
    let value: f64 = text.parse().unwrap_or(refit);
    python_exponent(&format!("{value:.prec$e}", prec = digits.saturating_sub(1)))
}

/// `a`, `a and b`, `a, b and c` (or another final word).
fn join_with(items: &[String], word: &str) -> String {
    match items {
        [] => String::new(),
        [only] => only.clone(),
        [rest @ .., last] => format!("{} {word} {last}", rest.join(", ")),
    }
}

fn join(items: &[String]) -> String {
    join_with(items, "and")
}

/// `similar_criterion` of one coefficient of a joint fit, judged with the
/// whole fit (docs/eos-labels.md).
const JOINT_FIT: &str = "joint_fit";
/// The verdict of a joint fit none of whose coefficients in this record fails
/// a criterion of its own.
const JOINT_VERDICT: &str = "the joint fit does not reproduce the published coefficients";
/// `similar_criterion` of a refit whose coefficients the data do not
/// determine: `similar` is the objective-minimum verdict
/// (docs/eos-labels.md), not an exceedance of a coefficient.
const OBJECTIVE_MINIMUM: &str = "objective_minimum";
const UNDETERMINED: &str = "the data do not determine the coefficients";

/// `value` to `digits` significant digits, trailing zeros dropped. Mirrors
/// `_significant` in `peritheos/_eosmat_audit.py`.
fn significant(value: f64, digits: i32) -> String {
    if value == 0.0 {
        return "0".to_owned();
    }
    // The decimal exponent of a finite f64 fits an i32, and `max(0)` makes the
    // count non-negative.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let decimals = (digits - 1 - value.abs().log10().floor() as i32).max(0) as usize;
    let text = format!("{value:.decimals$}");
    if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.').to_owned()
    } else {
        text
    }
}

/// The objective-minimum verdict line: the pressure RMSE at the published
/// coefficients and at the refit minimum. Mirrors `_objective_lines` in
/// `peritheos/_eosmat_audit.py`.
fn objective_lines(record: &Value) -> Vec<String> {
    let fit = assessment(record).and_then(|a| a.get("fit"));
    let published = number(fit.and_then(|f| f.get("published_rmse_gpa")));
    let minimum = number(fit.and_then(|f| f.get("rmse_gpa")));
    match (published, minimum) {
        (Some(published), Some(minimum)) => vec![format!(
            "Refit vs published: the published coefficients give an RMSE of {} GPa \
             against {} GPa at the refit minimum; {UNDETERMINED}",
            significant(published, 3),
            significant(minimum, 3)
        )],
        _ => Vec::new(),
    }
}

/// `0.05` as `5%`: six decimals at most, trailing zeros dropped.
fn limit_percent(limit: f64) -> String {
    let text = format!("{:.6}", limit * 100.0);
    let text = text.trim_end_matches('0').trim_end_matches('.');
    format!("{text}%")
}

/// What the row's `similar` flag was decided by, as `why` names it: "the
/// published error" for `published_error` (and a reproduced `joint_fit`),
/// "the audit's N% limit" for `relative_limit` with its
/// `similar_relative_limit`, otherwise "the agreement limit". Mirrors
/// `_similar_phrase` in `peritheos/_eosmat_audit.py`.
fn similar_phrase(row: &Map<String, Value>) -> String {
    match row.get("similar_criterion").and_then(Value::as_str) {
        Some("published_error" | JOINT_FIT) => "the published error".to_owned(),
        Some("relative_limit") => match number(row.get("similar_relative_limit")) {
            Some(limit) if limit > 0.0 => format!("the audit's {} limit", limit_percent(limit)),
            _ => "the agreement limit".to_owned(),
        },
        _ => "the agreement limit".to_owned(),
    }
}

/// What the refit exceeds, for each stored criterion flag that is `false`.
///
/// `similar` is the audit's own agreement screen, named by
/// [`similar_phrase`]. A `joint_fit` flag is the joint fit's verdict and
/// names no exceedance. A criterion failed through two flags is named once.
fn failed_criteria(row: &Map<String, Value>) -> Vec<String> {
    let mut failed: Vec<String> = Vec::new();
    for (flag, phrase) in WHY_CRITERIA {
        if row.get(flag) != Some(&Value::Bool(false)) {
            continue;
        }
        let phrase = if flag == "similar" {
            if matches!(
                row.get("similar_criterion").and_then(Value::as_str),
                Some(JOINT_FIT | OBJECTIVE_MINIMUM)
            ) {
                continue;
            }
            similar_phrase(row)
        } else {
            phrase.to_owned()
        };
        if !failed.contains(&phrase) {
            failed.push(phrase);
        }
    }
    failed
}

/// The distinct `phrases` in the order `why` names criteria: twice the
/// combined error, the agreement limit, any audit-specific relative limit,
/// the published error.
fn criteria_order(phrases: &[String]) -> Vec<String> {
    let base: Vec<&str> = WHY_CRITERIA.iter().map(|(_, phrase)| *phrase).collect();
    let extra: BTreeSet<&String> = phrases
        .iter()
        .filter(|phrase| !base.contains(&phrase.as_str()))
        .collect();
    let mut order: Vec<String> = base[..2].iter().map(|p| (*p).to_owned()).collect();
    order.extend(extra.into_iter().cloned());
    order.push(base[2].to_owned());
    order
        .into_iter()
        .filter(|phrase| phrases.contains(phrase))
        .collect()
}

fn failed_phrases(items: &[&Item]) -> Vec<String> {
    items.iter().flat_map(|item| item.failed.clone()).collect()
}

fn relative_change(row: &Map<String, Value>) -> Option<f64> {
    let refit = number(row.get("refit"))?;
    let base = number(row.get("published"))?;
    (base != 0.0).then(|| (refit - base) / base.abs())
}

/// The relative difference, unless missing or too large to read as one.
fn percent(row: &Map<String, Value>) -> Option<String> {
    relative_change(row)
        .filter(|relative| relative.abs() * 100.0 < WHY_LARGE_PERCENT)
        .map(|relative| format!("{:+.1}%", relative * 100.0))
}

/// Rounded refit and published value as the summary prints it, when both
/// are numbers.
fn values(row: &Map<String, Value>) -> Option<(String, String)> {
    let refit = number(row.get("refit"))?;
    let shown = summary_number(number(row.get("published"))?);
    Some((rounded_refit(refit, &shown), shown))
}

/// One failing coefficient in the forms `why` can print it.
///
/// `full` gives both values, the unit and the percentage; `short` the
/// percentage alone, or both values when the difference is 100% or more;
/// `name` the coefficient alone.
struct Item {
    name: String,
    failed: Vec<String>,
    size: f64,
    full: String,
    short: String,
}

impl Item {
    fn new(record: &Value, row: &Map<String, Value>) -> Self {
        let parameter = parameter_text(row);
        let name = parameter_name(&parameter);
        let failed = failed_criteria(row);
        let size = relative_change(row).map_or(-1.0, f64::abs);
        let percent = percent(row);
        let Some((refit, published)) = values(row) else {
            return Self {
                full: name.clone(),
                short: name.clone(),
                name,
                failed,
                size,
            };
        };
        let short = match &percent {
            Some(percent) => format!("{name} ({percent})"),
            None => format!("{name} ({refit} vs {published})"),
        };
        let stored = row
            .get("published")
            .map_or(0, |value| significant_digits(&printed(value)));
        let full = match percent {
            Some(_) if stored > WHY_PRINTED_DIGITS => short.clone(),
            Some(percent) => format!(
                "{name} {refit} vs {published}{} ({percent})",
                why_unit(record, &parameter)
            ),
            None => format!(
                "{name} {refit} vs {published}{}",
                why_unit(record, &parameter)
            ),
        };
        Self {
            name,
            failed,
            size,
            full,
            short,
        }
    }
}

/// Every criterion some item fails, once each, joined by "or".
fn union_criteria(items: &[&Item]) -> String {
    join_with(&criteria_order(&failed_phrases(items)), "or")
}

fn verb<'a>(count: usize, one: &'a str, several: &'a str) -> &'a str {
    if count == 1 {
        one
    } else {
        several
    }
}

/// Join `texts` (one per item) by what each item's difference exceeds.
///
/// Each criterion gets one clause naming the items that fail it; criteria
/// failed by the same items share a clause. The clause with the most items
/// comes first (ties in order of appearance, then of the criteria). An item
/// named in an earlier clause is not repeated: "K0 also by more than ...".
/// With `union` every item is listed in one clause that names each failed
/// criterion once, joined by "or".
fn grouped(items: &[&Item], texts: &[String], union: bool) -> String {
    let mut clauses: Vec<String> = Vec::new();
    if union {
        clauses.push(format!(
            "{} {} by more than {}",
            join(texts),
            verb(texts.len(), "differs", "differ"),
            union_criteria(items)
        ));
    } else {
        let mut groups: Vec<(Vec<String>, Vec<usize>)> = Vec::new();
        for phrase in criteria_order(&failed_phrases(items)) {
            let members: Vec<usize> = items
                .iter()
                .enumerate()
                .filter(|(_, item)| item.failed.contains(&phrase))
                .map(|(index, _)| index)
                .collect();
            if members.is_empty() {
                continue;
            }
            match groups.iter_mut().find(|(_, shared)| *shared == members) {
                Some((phrases, _)) => phrases.push(phrase),
                None => groups.push((vec![phrase], members)),
            }
        }
        // Stable, like Python's sort.
        groups.sort_by_key(|(_, members)| (std::cmp::Reverse(members.len()), members[0]));
        let mut named: BTreeSet<usize> = BTreeSet::new();
        for (phrases, members) in &groups {
            let criterion = join(phrases);
            let fresh: Vec<String> = members
                .iter()
                .filter(|index| !named.contains(index))
                .map(|index| texts[*index].clone())
                .collect();
            let seen: Vec<String> = members
                .iter()
                .filter(|index| named.contains(index))
                .map(|index| items[*index].name.clone())
                .collect();
            if fresh.is_empty() {
                clauses.push(format!("{} also by more than {criterion}", join(&seen)));
            } else {
                let also = if seen.is_empty() {
                    String::new()
                } else {
                    format!(", as {} {}", verb(seen.len(), "does", "do"), join(&seen))
                };
                clauses.push(format!(
                    "{} {} by more than {criterion}{also}",
                    join(&fresh),
                    verb(fresh.len(), "differs", "differ")
                ));
            }
            named.extend(members.iter().copied());
        }
    }
    let text = clauses.join("; ");
    if items
        .iter()
        .zip(texts)
        .all(|(item, text)| *text == item.name)
    {
        text
    } else {
        format!("Refit vs published: {text}")
    }
}

/// The failing coefficients counted, with the largest named.
///
/// The largest keep their values or percentage while the line fits, the
/// smaller of them first giving way to their name.
fn counted_lines(items: &[&Item], ordered: &[&Item]) -> Vec<String> {
    let count = format!(
        "{} coefficients differ by more than {}",
        items.len(),
        union_criteria(items)
    );
    let largest = &ordered[..WHY_LARGEST.min(ordered.len())];
    (0..=largest.len())
        .rev()
        .map(|shown| {
            let texts: Vec<String> = largest
                .iter()
                .enumerate()
                .map(|(position, item)| {
                    if position < shown {
                        item.short.clone()
                    } else {
                        item.name.clone()
                    }
                })
                .collect();
            let line = format!("{count}; largest: {}", join(&texts));
            if largest
                .iter()
                .zip(&texts)
                .all(|(item, text)| *text == item.name)
            {
                line
            } else {
                format!("Refit vs published: {line}")
            }
        })
        .collect()
}

/// Candidate texts for the failing coefficients, most detailed first.
///
/// Up to [`WHY_NAMED_AT_MOST`] coefficients: every coefficient with both
/// values, its unit and its percentage; every one with its percentage; when
/// the coefficients fail different criteria, every one with its percentage in
/// one clause; the largest differences with their percentage and the others
/// by name; names only. More coefficients, or when even the names do not
/// fit, are counted and the [`WHY_LARGEST`] largest named.
fn failing_lines(items: &[Item]) -> Vec<String> {
    let items: Vec<&Item> = items.iter().collect();
    // Largest first, so the coefficients that keep a percentage lead.
    let mut ordered = items.clone();
    ordered.sort_by(|left, right| right.size.total_cmp(&left.size));
    if items.len() > WHY_NAMED_AT_MOST {
        return counted_lines(&items, &ordered);
    }
    let mixed = items
        .iter()
        .map(|item| join(&item.failed))
        .collect::<BTreeSet<_>>()
        .len()
        > 1;
    let full: Vec<String> = items.iter().map(|item| item.full.clone()).collect();
    let short: Vec<String> = items.iter().map(|item| item.short.clone()).collect();
    let mut candidates = vec![
        grouped(&items, &full, false),
        grouped(&items, &short, false),
    ];
    if mixed {
        candidates.push(grouped(&items, &short, true));
    }
    for shown in (0..items.len()).rev() {
        let texts: Vec<String> = ordered
            .iter()
            .enumerate()
            .map(|(position, item)| {
                if position < shown {
                    item.short.clone()
                } else {
                    item.name.clone()
                }
            })
            .collect();
        candidates.push(grouped(&ordered, &texts, false));
        if mixed {
            candidates.push(grouped(&ordered, &texts, true));
        }
    }
    if items.len() > WHY_LARGEST {
        candidates.extend(counted_lines(&items, &ordered));
    }
    candidates
}

/// Which error the row lacks: `published`, `refit`, `both` or `unknown`.
///
/// An error counts as missing only when the row stores it as `null`
/// (`published_error`/`published_sigma`, `refit_error`/`refit_sigma`).
fn missing_error(row: &Map<String, Value>) -> &'static str {
    let missing = |side: &str| {
        [format!("{side}_error"), format!("{side}_sigma")]
            .iter()
            .find_map(|key| row.get(key))
            .is_some_and(Value::is_null)
    };
    match (missing("published"), missing("refit")) {
        (true, true) => "both",
        (true, false) => "published",
        (false, true) => "refit",
        (false, false) => "unknown",
    }
}

/// Why a coefficient was not tested against the combined error, by the
/// missing error: a sentence opening when one reason covers every such
/// coefficient, and what the coefficient has (or lacks) to list several
/// reasons.
fn untested_reason(reason: &str) -> (&'static str, &'static str) {
    match reason {
        "published" => ("the paper gives no error for", "no published error"),
        "refit" => ("the refit gives no error for", "no refit error"),
        "both" => (
            "neither the paper nor the refit gives an error for",
            "no published or refit error",
        ),
        _ => (
            "no error comparison is recorded for",
            "no recorded error comparison",
        ),
    }
}

/// Candidate texts for coefficients without a combined-error result.
///
/// One reason: "the paper gives no error for V0 and K0, so they could not be
/// tested ...", or shorter "no published error for V0 and K0, so ...".
/// Several: "K0 has no published or refit error and `alpha_KT` no refit
/// error, so neither could be tested ...". `within` names the criteria every
/// coefficient meets ("the agreement limit"), if any.
fn untested_lines(rows: &[&Map<String, Value>], within: Option<&str>) -> Vec<String> {
    let mut reasons: Vec<(&str, Vec<String>)> = Vec::new();
    for row in rows {
        let reason = missing_error(row);
        let name = parameter_name(&parameter_text(row));
        match reasons.iter_mut().find(|(key, _)| *key == reason) {
            Some((_, names)) => names.push(name),
            None => reasons.push((reason, vec![name])),
        }
    }
    let head = within.map_or_else(String::new, |criteria| {
        format!("All coefficients are within {criteria}; ")
    });
    let (result, bodies) = if let [(reason, names)] = reasons.as_slice() {
        let (opening, lacking) = untested_reason(reason);
        let pronoun = if rows.len() == 1 { "it" } else { "they" };
        (
            format!("{pronoun} could not be tested"),
            vec![
                format!("{opening} {}", join(names)),
                format!("{lacking} for {}", join(names)),
            ],
        )
    } else {
        // Starts with a coefficient name, which keeps its case.
        let listed: Vec<String> = reasons
            .iter()
            .enumerate()
            .map(|(position, (reason, names))| {
                let has = if position == 0 {
                    format!("{} ", verb(names.len(), "has", "have"))
                } else {
                    String::new()
                };
                format!("{} {has}{}", join(names), untested_reason(reason).1)
            })
            .collect();
        let pronoun = if rows.len() == 2 { "neither" } else { "none" };
        (format!("{pronoun} could be tested"), vec![join(&listed)])
    };
    let tail = format!(", so {result} against twice the combined error");
    let mut texts: Vec<String> = bodies
        .iter()
        .map(|body| format!("{head}{body}{tail}"))
        .collect();
    if within.is_some() {
        if let Some(last) = bodies.last() {
            texts.push(format!("{last}{tail}"));
        }
    }
    if reasons.len() != 1 {
        return texts;
    }
    texts
        .into_iter()
        .map(|text| {
            let mut characters = text.chars();
            characters.next().map_or_else(String::new, |first| {
                first.to_uppercase().collect::<String>() + characters.as_str()
            })
        })
        .collect()
}

/// Whether the record holds the coefficient fixed.
///
/// A native record marks it `"fixed": true` in `parameters` (or
/// `thermal.parameters`), a v3 export lists it in `fixed_parameters` (or
/// `thermal.fixed_parameters`). The reference (`rt_eos.`) model owns the
/// name unless the record's thermal parameters hold it. This mirrors
/// `_is_fixed` in `peritheos/_eosmat_audit.py`.
fn is_fixed(record: &Value, parameter: &str) -> bool {
    let name = parameter.strip_prefix("rt_eos.").unwrap_or(parameter);
    let mut owner = record;
    if !parameter.starts_with("rt_eos.") {
        if let Some(thermal @ Value::Object(fields)) = record.get("thermal") {
            if let Some(Value::Object(parameters)) = fields.get("parameters") {
                if parameters.contains_key(name) {
                    owner = thermal;
                }
            }
        }
    }
    if let Some(Value::Array(listed)) = owner.get("fixed_parameters") {
        if listed.iter().any(|item| item.as_str() == Some(name)) {
            return true;
        }
    }
    let parameters = match record.get("eos") {
        Some(eos @ Value::Object(_)) if std::ptr::eq(owner, record) => eos.get("parameters"),
        _ => owner.get("parameters"),
    };
    parameters
        .and_then(|parameters| parameters.get(name))
        .and_then(|entry| entry.get("fixed"))
        == Some(&Value::Bool(true))
}

/// One generated line saying why a refit missed parity, in plain words.
///
/// Only for [`Reproduction::Close`] and [`Reproduction::Disagrees`]. Built
/// from the stored `assessment.parameters` rows and their criterion flags
/// (`within_combined_2sigma`, `similar` with its `similar_criterion`,
/// `within_reported_error`) and the stored errors; no prose is interpreted. Failing coefficients are named
/// with their refit and published values, unit and relative difference (a
/// difference of 100% or more by the two values alone), grouped by what the
/// difference exceeds; a too-long line falls back to percentages, then names.
/// More than four failing coefficients, or names that do not fit, are counted
/// with the three largest named. Names and published values print as the
/// record summary prints them. A close record without failing coefficients
/// names those that could not be tested against the combined error and which
/// error is missing; a coefficient the record holds fixed is left out. `None`
/// when the table supports no
/// statement within [`WHY_MAX_LENGTH`] characters. This mirrors
/// `reproduction_why` in `peritheos/_eosmat_audit.py`.
pub(super) fn reproduction_why(record: &Value) -> Option<String> {
    let headline = reproduction_headline(record);
    if !matches!(headline, Reproduction::Close | Reproduction::Disagrees) {
        return None;
    }
    let rows: Vec<&Map<String, Value>> = assessment(record)?
        .get("parameters")?
        .as_array()?
        .iter()
        .filter_map(Value::as_object)
        .filter(|row| row.contains_key("parameter"))
        .collect();
    let items: Vec<Item> = rows
        .iter()
        .filter(|row| !failed_criteria(row).is_empty())
        .map(|row| Item::new(record, row))
        .collect();
    let candidates = if !items.is_empty() {
        failing_lines(&items)
    } else if headline == Reproduction::Close {
        let untested: Vec<&Map<String, Value>> = rows
            .iter()
            .copied()
            .filter(|row| {
                row.get("within_combined_2sigma") == Some(&Value::Null)
                    && !is_fixed(record, &parameter_text(row))
            })
            .collect();
        if untested.is_empty() {
            return None;
        }
        let within = (!rows.is_empty()
            && rows
                .iter()
                .all(|row| row.get("similar") == Some(&Value::Bool(true))))
        .then(|| {
            let phrases: Vec<String> = rows.iter().map(|row| similar_phrase(row)).collect();
            join_with(&criteria_order(&phrases), "or")
        });
        untested_lines(&untested, within.as_deref())
    } else if rows.iter().any(|row| {
        row.get("similar_criterion").and_then(Value::as_str) == Some(OBJECTIVE_MINIMUM)
            && row.get("similar") == Some(&Value::Bool(false))
    }) {
        objective_lines(record)
    } else {
        let joint: Vec<&Map<String, Value>> = rows
            .iter()
            .copied()
            .filter(|row| {
                row.get("similar_criterion").and_then(Value::as_str) == Some(JOINT_FIT)
                    && row.get("similar") == Some(&Value::Bool(false))
            })
            .collect();
        if joint.is_empty() {
            return None;
        }
        joint_lines(record, &joint)
    };
    candidates
        .into_iter()
        .find(|text| text.chars().count() < WHY_MAX_LENGTH)
        .map(|text| text + ".")
}

/// Candidate texts for a disagreeing coefficient set of a joint fit: each
/// coefficient passed its own criteria; when every one lies within its
/// published error the line says so before the joint verdict. Mirrors
/// `_joint_lines` in `peritheos/_eosmat_audit.py`.
fn joint_lines(record: &Value, rows: &[&Map<String, Value>]) -> Vec<String> {
    let mut characters = JOINT_VERDICT.chars();
    let verdict = characters.next().map_or_else(String::new, |first| {
        first.to_uppercase().collect::<String>() + characters.as_str()
    });
    if !rows
        .iter()
        .all(|row| row.get("within_reported_error") == Some(&Value::Bool(true)))
    {
        return vec![verdict];
    }
    let items: Vec<Item> = rows.iter().map(|row| Item::new(record, row)).collect();
    let full: Vec<String> = items.iter().map(|item| item.full.clone()).collect();
    let short: Vec<String> = items.iter().map(|item| item.short.clone()).collect();
    let mut candidates: Vec<String> = [full, short]
        .iter()
        .map(|texts| {
            format!(
                "Refit vs published: {} {} within the published error, but {JOINT_VERDICT}",
                join(texts),
                verb(texts.len(), "is", "are")
            )
        })
        .collect();
    candidates.push(verdict);
    candidates
}

fn hold_covers(hold: &Value, identifier: &str) -> bool {
    if hold.get("status").and_then(Value::as_str) != Some("on_hold") {
        return false;
    }
    match hold.get("records") {
        Some(Value::Array(records)) => records.iter().any(|record| record == identifier),
        _ => hold.get("record").and_then(Value::as_str) == Some(identifier),
    }
}

fn record_identifier(record: &Value) -> String {
    match record.get("identifier") {
        Some(Value::String(text)) => text.clone(),
        Some(other) => other.to_string(),
        None => "None".to_owned(),
    }
}

/// Whether a usage recommendation is a coded lower-snake-case value.
fn is_coded(recommendation: &str) -> bool {
    let letters: String = recommendation.chars().filter(|c| *c != '_').collect();
    !letters.is_empty()
        && letters.chars().all(char::is_alphabetic)
        && recommendation.chars().any(char::is_lowercase)
        && !recommendation.chars().any(char::is_uppercase)
}

fn recommendation_warning(recommendation: &str) -> String {
    match recommendation {
        "not_recommended" => "Not recommended for use.".to_owned(),
        "not_recommended_for_quantitative_use" => {
            "Not recommended for quantitative use.".to_owned()
        }
        "consult_source_audit_before_quantitative_use" => {
            "Consult the source audit before quantitative use.".to_owned()
        }
        "qualified_use" => "Qualified use only; see the audit.".to_owned(),
        "on_hold_not_recommended_pending_source_mapping_review" => {
            "On hold; not recommended pending source mapping review.".to_owned()
        }
        other => {
            let words = other.replace('_', " ");
            let mut characters = words.chars();
            let first = characters
                .next()
                .map(|c| c.to_uppercase().collect::<String>())
                .unwrap_or_default();
            format!("{first}{}.", characters.as_str())
        }
    }
}

/// Join the fixed phrases for stored, coded usage restrictions of a record.
///
/// Sources, in order: `evidence.reproduction.do_not_use` (true), a coded
/// `scientific_validation.usage_recommendation`, a material-level
/// `recommendation_hold` naming the record, and `catalog_access:
/// explicit_selection`. Prose fields are never interpreted.
pub(super) fn usage_warning(record: &Value, material: Option<&Value>) -> Option<String> {
    let evidence = evidence(record);
    let mut phrases: Vec<String> = Vec::new();
    if section(evidence, "reproduction")
        .and_then(|reproduction| reproduction.get("do_not_use"))
        .and_then(Value::as_bool)
        == Some(true)
    {
        phrases.push(DO_NOT_USE_WARNING.to_owned());
    }
    let recommendation = section(evidence, "scientific_validation")
        .and_then(|validation| validation.get("usage_recommendation"))
        .and_then(Value::as_str)
        .unwrap_or("");
    let coded = is_coded(recommendation);
    if coded {
        phrases.push(recommendation_warning(recommendation));
    }
    let on_hold_code = coded && recommendation.starts_with("on_hold");
    if let Some(material) = material {
        if !on_hold_code
            && material
                .get("recommendation_hold")
                .is_some_and(|hold| hold_covers(hold, &record_identifier(record)))
        {
            phrases.push(HOLD_WARNING.to_owned());
        }
    }
    if record.get("catalog_access").and_then(Value::as_str) == Some("explicit_selection") {
        phrases.push(EXPLICIT_SELECTION_WARNING.to_owned());
    }
    if phrases.is_empty() {
        None
    } else {
        Some(phrases.join(" "))
    }
}

fn validation(record: &Value) -> Option<&Map<String, Value>> {
    section(evidence(record), "scientific_validation")
}

fn source_text<'a>(validation: Option<&'a Map<String, Value>>, key: &str) -> Option<&'a str> {
    validation?
        .get("primary_source_check")?
        .as_object()?
        .get(key)?
        .as_str()
        .filter(|text| !text.is_empty())
}

/// `check.source_note`: the per-record `record_note`, else the verbatim finding.
fn source_note(validation: Option<&Map<String, Value>>) -> Option<&str> {
    source_text(validation, "record_note").or_else(|| source_text(validation, "finding"))
}

/// The stored `scientific_validation.warning_reason`, if any.
fn warning_reason(validation: Option<&Map<String, Value>>) -> Option<&str> {
    validation?
        .get("warning_reason")?
        .as_str()
        .filter(|text| !text.is_empty())
}

/// Derive a record's `check` block from its inline evidence.
pub(super) fn check_block(record: &Value, material: Option<&Value>, audit: Option<&str>) -> Value {
    let validation = validation(record);
    let mut result = Map::new();
    result.insert(
        "reproduction".into(),
        Value::String(reproduction_headline(record).as_str().to_owned()),
    );
    result.insert(
        "compared".into(),
        Value::String(compared_scope(record).as_str().to_owned()),
    );
    if let Some(why) = reproduction_why(record) {
        result.insert("why".into(), Value::String(why));
    }
    result.insert(
        "warning".into(),
        usage_warning(record, material).map_or(Value::Null, Value::String),
    );
    // Copied whenever stored: a reason without a warning is invalid and is
    // reported by validation, never silently dropped.
    if let Some(reason) = warning_reason(validation) {
        result.insert("warning_reason".into(), Value::String(reason.to_owned()));
    }
    if let Some(validation) = validation {
        if let Some(check) = validation
            .get("status")
            .and_then(Value::as_str)
            .and_then(SourceCheck::from_status_code)
        {
            result.insert("source_check".into(), Value::String(check.as_str().into()));
        }
        if let Some(date) = validation.get("audit_date") {
            result.insert("source_checked_on".into(), date.clone());
        }
    }
    if let Some(note) = source_note(validation) {
        result.insert("source_note".into(), Value::String(note.to_owned()));
    }
    if let Some(audit) = audit {
        result.insert("audit".into(), Value::String(audit.to_owned()));
    }
    Value::Object(result)
}

/// Effective `check` fields of a record, stored or derived.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Headline {
    pub(super) reproduction: Reproduction,
    pub(super) compared: Compared,
    pub(super) why: Option<String>,
    pub(super) warning: Option<String>,
    pub(super) warning_reason: Option<String>,
    pub(super) source_check: Option<SourceCheck>,
    pub(super) source_note: Option<String>,
}

impl Default for Headline {
    fn default() -> Self {
        Self {
            reproduction: Reproduction::Untested,
            compared: Compared::Nothing,
            why: None,
            warning: None,
            warning_reason: None,
            source_check: None,
            source_note: None,
        }
    }
}

/// Effective `check` fields of a record.
///
/// A stored `check` value wins; otherwise the value is derived from inline
/// evidence exactly as [`check_block`] would. No assessment means
/// [`Reproduction::Untested`] and [`Compared::Nothing`].
pub(super) fn headline(record: &Value, material: Option<&Value>) -> Headline {
    let check = record.get("check").and_then(Value::as_object);
    let stored = |key: &str| {
        check
            .and_then(|check| check.get(key))
            .and_then(Value::as_str)
            .filter(|value| !value.is_empty())
    };
    let validation = validation(record);
    let warning = match check.and_then(|check| check.get("warning")) {
        Some(value) => value.as_str().map(str::to_owned),
        None => usage_warning(record, material),
    };
    let reason = warning.as_ref().and_then(|_| {
        stored("warning_reason")
            .or_else(|| warning_reason(validation))
            .map(str::to_owned)
    });
    Headline {
        reproduction: stored("reproduction")
            .and_then(Reproduction::from_check)
            .unwrap_or_else(|| reproduction_headline(record)),
        compared: stored("compared")
            .and_then(Compared::from_check)
            .unwrap_or_else(|| compared_scope(record)),
        why: match check.and_then(|check| check.get("why")) {
            Some(value) => value.as_str().map(str::to_owned),
            None => reproduction_why(record),
        },
        warning,
        warning_reason: reason,
        source_check: stored("source_check")
            .and_then(SourceCheck::from_check)
            .or_else(|| {
                validation
                    .and_then(|validation| validation.get("status"))
                    .and_then(Value::as_str)
                    .and_then(SourceCheck::from_status_code)
            }),
        source_note: stored("source_note")
            .or_else(|| source_note(validation))
            .map(str::to_owned),
    }
}

/// Validate the structure of an optional record `check` block.
#[allow(clippy::too_many_lines)]
pub(super) fn validate_check(check: &Value, location: &str) -> Result<(), EosmatError> {
    let check = check
        .as_object()
        .ok_or_else(|| invalid_document(format!("{location}.check must be an object")))?;
    for (old, new) in RENAMED_CHECK_KEYS {
        if check.contains_key(*old) {
            let codes = if *old == "source" {
                format!(
                    " ({})",
                    SourceCheck::ALL
                        .map(|value| format!("{} -> {}", value.status_code(), value.as_str()))
                        .join(", ")
                )
            } else {
                String::new()
            };
            return Err(invalid_document(format!(
                "{location}.check.{old} is no longer read; EOSMAT v5 names this field check.{new}{codes}"
            )));
        }
    }
    let unknown: BTreeSet<&str> = check
        .keys()
        .map(String::as_str)
        .filter(|key| !CHECK_KEYS.contains(key))
        .collect();
    if !unknown.is_empty() {
        return Err(invalid_document(format!(
            "{location}.check has unknown fields {unknown:?}"
        )));
    }
    let reproduction = match check.get("reproduction") {
        Some(value) => Some(value.as_str().and_then(Reproduction::from_check).ok_or_else(
            || {
                invalid_document(format!(
                    "{location}.check.reproduction must be one of reproduced, close, disagrees, untested"
                ))
            },
        )?),
        None => None,
    };
    let compared = match check.get("compared") {
        Some(value) => Some(value.as_str().and_then(Compared::from_check).ok_or_else(|| {
            invalid_document(format!(
                "{location}.check.compared must be one of published_fit, peritheos_refit, source_equation, none"
            ))
        })?),
        None => None,
    };
    if let (Some(reproduction), Some(compared)) = (reproduction, compared) {
        // Only an assessed comparison can give a result; `untested` has none
        // or only a rebuilt source equation.
        let allowed = if reproduction == Reproduction::Untested {
            matches!(compared, Compared::Nothing | Compared::SourceEquation)
        } else {
            compared != Compared::Nothing
        };
        if !allowed {
            return Err(invalid_document(format!(
                "{location}.check.compared {:?} cannot accompany reproduction {:?}",
                compared.as_str(),
                reproduction.as_str()
            )));
        }
    }
    if let Some(value) = check.get("source_check") {
        if value.as_str().and_then(SourceCheck::from_check).is_none() {
            return Err(invalid_document(format!(
                "{location}.check.source_check must be one of verified, pending, unresolved, deferred"
            )));
        }
    }
    if let Some(value) = check.get("warning") {
        if !value.is_null() && value.as_str().is_none_or(|text| text.trim().is_empty()) {
            return Err(invalid_document(format!(
                "{location}.check.warning must be null or text"
            )));
        }
    }
    for key in [
        "why",
        "warning_reason",
        "source_note",
        "source_checked_on",
        "audit",
    ] {
        if let Some(value) = check.get(key) {
            if value.as_str().is_none_or(str::is_empty) {
                return Err(invalid_document(format!(
                    "{location}.check.{key} must be a non-empty string"
                )));
            }
        }
    }
    // Only Unicode White_Space (`str::trim`, the set Python strips) is blank.
    for key in ["warning_reason", "source_note"] {
        if check
            .get(key)
            .and_then(Value::as_str)
            .is_some_and(|text| text.trim().is_empty())
        {
            return Err(invalid_document(format!(
                "{location}.check.{key} must be a non-empty string"
            )));
        }
    }
    if let Some(reason) = check.get("warning_reason").and_then(Value::as_str) {
        if reason.chars().count() > WARNING_REASON_MAX_LENGTH {
            return Err(invalid_document(format!(
                "{location}.check.warning_reason must be at most {WARNING_REASON_MAX_LENGTH} characters"
            )));
        }
        if check.get("warning").is_none_or(Value::is_null) {
            return Err(invalid_document(format!(
                "{location}.check.warning_reason is only given with a warning"
            )));
        }
    }
    if let Some(why) = check.get("why").and_then(Value::as_str) {
        if why.chars().count() > WHY_MAX_LENGTH {
            return Err(invalid_document(format!(
                "{location}.check.why must be at most {WHY_MAX_LENGTH} characters"
            )));
        }
        if !matches!(
            reproduction.unwrap_or(Reproduction::Close),
            Reproduction::Close | Reproduction::Disagrees
        ) {
            return Err(invalid_document(format!(
                "{location}.check.why is only given for reproduction close or disagrees"
            )));
        }
    }
    Ok(())
}

/// A `check` headline must agree with the inline evidence it summarizes.
pub(super) fn validate_check_consistency(
    record: &Value,
    location: &str,
) -> Result<(), EosmatError> {
    let Some(check) = record.get("check").and_then(Value::as_object) else {
        return Ok(());
    };
    let status = assessment_status(record);
    if let (Some(stored), Some(status)) = (check.get("reproduction"), &status) {
        let expected = match status.as_str() {
            "parity"
            | "similar"
            | "not_reproduced"
            | "not_refittable"
            | "source_reconstruction"
            | "not_assessed" => Some(Reproduction::from_assessment_status(status).as_str()),
            _ => None,
        };
        if stored.as_str() != expected {
            return Err(invalid_document(format!(
                "{location}.check.reproduction {stored} contradicts assessment status {status:?}"
            )));
        }
    }
    if let (Some(stored), Some(status)) = (check.get("compared"), &status) {
        let expected = compared_scope(record);
        if stored.as_str() != Some(expected.as_str()) {
            let scope = assessment(record)
                .and_then(|assessment| assessment.get("scope"))
                .unwrap_or(&Value::Null);
            return Err(invalid_document(format!(
                "{location}.check.compared {stored} contradicts assessment status {status:?} and scope {scope} (expected {:?})",
                expected.as_str()
            )));
        }
    }
    if let (Some(stored), Some(status)) = (
        check.get("source_check"),
        validation(record).and_then(|validation| validation.get("status")),
    ) {
        let expected = status
            .as_str()
            .and_then(SourceCheck::from_status_code)
            .map(SourceCheck::as_str);
        if stored.as_str() != expected {
            return Err(invalid_document(format!(
                "{location}.check.source_check {stored} contradicts scientific_validation.status {status}"
            )));
        }
    }
    // The curated texts are copies: with the evidence inline (or merged from
    // the sidecar) a stored copy must equal its derivation.
    let validation = validation(record);
    if let Some(stored) = check.get("source_note") {
        let holds_source_check = validation
            .and_then(|validation| validation.get("primary_source_check"))
            .and_then(Value::as_object)
            .is_some_and(|source| !source.is_empty());
        if holds_source_check && stored.as_str() != source_note(validation) {
            return Err(invalid_document(format!(
                "{location}.check.source_note differs from the evidence (scientific_validation.primary_source_check.record_note, else its finding)"
            )));
        }
    }
    if let Some(stored) = check.get("warning_reason") {
        if validation.is_some_and(|validation| !validation.is_empty())
            && stored.as_str() != warning_reason(validation)
        {
            return Err(invalid_document(format!(
                "{location}.check.warning_reason differs from the evidence (scientific_validation.warning_reason)"
            )));
        }
    }
    Ok(())
}

/// Validate the curated texts a record's `check` copies from its evidence.
///
/// `scientific_validation.primary_source_check.record_note` and
/// `scientific_validation.warning_reason` are optional non-empty strings of at
/// most [`RECORD_NOTE_MAX_LENGTH`] and [`WARNING_REASON_MAX_LENGTH`]
/// characters. A `warning_reason` needs a warning: it is an error on a record
/// whose derived `check.warning` is null. Records without inline evidence are
/// not checked here.
pub(super) fn validate_check_text(
    record: &Value,
    material: Option<&Value>,
    location: &str,
) -> Result<(), EosmatError> {
    let Some(evidence) = record.get("evidence").filter(|value| value.is_object()) else {
        return Ok(());
    };
    let validation = section(evidence, "scientific_validation");
    let source = validation
        .and_then(|validation| validation.get("primary_source_check"))
        .and_then(Value::as_object);
    let place = format!("{location}.evidence.scientific_validation");
    for (container, key, limit, prefix) in [
        (
            source,
            "record_note",
            RECORD_NOTE_MAX_LENGTH,
            "primary_source_check.",
        ),
        (validation, "warning_reason", WARNING_REASON_MAX_LENGTH, ""),
    ] {
        let Some(value) = container.and_then(|container| container.get(key)) else {
            continue;
        };
        // `str::trim` removes Unicode White_Space, the set Python strips.
        let Some(text) = value.as_str().filter(|text| !text.trim().is_empty()) else {
            return Err(invalid_document(format!(
                "{place}.{prefix}{key} must be a non-empty string"
            )));
        };
        if text.chars().count() > limit {
            return Err(invalid_document(format!(
                "{place}.{prefix}{key} must be at most {limit} characters"
            )));
        }
    }
    if validation.is_some_and(|validation| validation.contains_key("warning_reason"))
        && usage_warning(record, material).is_none()
    {
        return Err(invalid_document(format!(
            "{place}.warning_reason is given but the record has no warning (no coded restriction)"
        )));
    }
    Ok(())
}

/// Validate one pressure-basis code (see [`PRESSURE_BASIS_VALUES`]).
pub(super) fn validate_pressure_basis(value: &Value, place: &str) -> Result<(), EosmatError> {
    if value
        .as_str()
        .is_some_and(|code| PRESSURE_BASIS_VALUES.contains(&code))
    {
        Ok(())
    } else {
        Err(invalid_document(format!(
            "{place} must be one of {}",
            PRESSURE_BASIS_VALUES.join(", ")
        )))
    }
}

fn validate_range_pair(value: &Value, place: &str) -> Result<(), EosmatError> {
    let pair = value
        .as_array()
        .filter(|items| items.len() == 2)
        .and_then(|items| {
            let low = items[0].as_f64().filter(|v| v.is_finite())?;
            let high = items[1].as_f64().filter(|v| v.is_finite())?;
            Some((low, high))
        })
        .ok_or_else(|| invalid_document(format!("{place} must be two finite numbers")))?;
    if pair.0 > pair.1 {
        return Err(invalid_document(format!("{place} must be ordered")));
    }
    Ok(())
}

/// Validate a record's `range_evidence` audit block.
///
/// It keeps the span of the data behind the fit (`data_pressure_gpa`,
/// `data_temperature_k`) and, where it describes that span, the
/// `pressure_basis`. It never changes how the record is read: the enforced
/// range is `validity`.
pub(super) fn validate_range_evidence(value: &Value, location: &str) -> Result<(), EosmatError> {
    let place = format!("{location}.range_evidence");
    let object = value
        .as_object()
        .ok_or_else(|| invalid_document(format!("{place} must be an object")))?;
    let unknown: BTreeSet<&str> = object
        .keys()
        .map(String::as_str)
        .filter(|key| !RANGE_EVIDENCE_FIELDS.contains(key))
        .collect();
    if !unknown.is_empty() {
        return Err(invalid_document(format!(
            "{place} has unknown fields {unknown:?}"
        )));
    }
    if object.is_empty() {
        return Err(invalid_document(format!("{place} must not be empty")));
    }
    for key in ["data_pressure_gpa", "data_temperature_k"] {
        if let Some(value) = object.get(key) {
            validate_range_pair(value, &format!("{place}.{key}"))?;
        }
    }
    if let Some(value) = object.get("pressure_basis") {
        validate_pressure_basis(value, &format!("{place}.pressure_basis"))?;
    }
    if let Some(value) = object.get("legacy_validity") {
        let within = format!("{place}.legacy_validity");
        let legacy = value
            .as_object()
            .filter(|legacy| legacy.len() == 1)
            .ok_or_else(|| {
                invalid_document(format!(
                    "{within} must hold exactly one of created and temperature_k"
                ))
            })?;
        if let Some(created) = legacy.get("created") {
            if created != &Value::Bool(true) {
                return Err(invalid_document(format!("{within}.created must be true")));
            }
        } else if let Some(bound) = legacy.get("temperature_k") {
            validate_range_pair(bound, &format!("{within}.temperature_k"))?;
        } else {
            return Err(invalid_document(format!(
                "{within} has unknown fields {:?}",
                legacy.keys().collect::<Vec<_>>()
            )));
        }
    }
    Ok(())
}

/// Validate a record's `superseded_record_text` audit block.
///
/// The block keeps the original value of every free-text field replaced by a
/// text revision (see [`SUPERSEDED_TEXT_FIELDS`]) and the ISO date
/// `superseded_on`. It never changes how the record is read.
pub(super) fn validate_superseded_record_text(
    value: &Value,
    location: &str,
) -> Result<(), EosmatError> {
    let place = format!("{location}.superseded_record_text");
    let object = value
        .as_object()
        .ok_or_else(|| invalid_document(format!("{place} must be an object")))?;
    let unknown: BTreeSet<&str> = object
        .keys()
        .map(String::as_str)
        .filter(|key| *key != "superseded_on" && !SUPERSEDED_TEXT_FIELDS.contains(key))
        .collect();
    if !unknown.is_empty() {
        return Err(invalid_document(format!(
            "{place} has unknown fields {unknown:?}"
        )));
    }
    if !SUPERSEDED_TEXT_FIELDS
        .iter()
        .any(|key| object.contains_key(*key))
    {
        return Err(invalid_document(format!(
            "{place} names no superseded field"
        )));
    }
    if !object
        .get("superseded_on")
        .and_then(Value::as_str)
        .is_some_and(is_iso_date)
    {
        return Err(invalid_document(format!(
            "{place}.superseded_on must be an ISO date (YYYY-MM-DD)"
        )));
    }
    for key in ["label", "notes", "thermal_notes"] {
        if object
            .get(key)
            .is_some_and(|value| !value.is_null() && !value.is_string())
        {
            return Err(invalid_document(format!(
                "{place}.{key} must be a string or null"
            )));
        }
    }
    if object.get("validity_notes").is_some_and(|value| {
        !value.is_null()
            && !value
                .as_array()
                .is_some_and(|notes| notes.iter().all(Value::is_string))
    }) {
        return Err(invalid_document(format!(
            "{place}.validity_notes must be an array of strings or null"
        )));
    }
    Ok(())
}

/// Validate a record's `statement_corrections` audit block.
///
/// A non-empty array of entries, each with exactly the keys of
/// [`STATEMENT_CORRECTION_KEYS`]: `corrected_on` (ISO date),
/// `superseded_statement`, `correction` and `revision` (non-empty text) and
/// `fields`, a non-empty array of distinct dotted paths into the record's
/// audit blocks (list positions as integers, never `statement_corrections`
/// itself). It corrects statements without editing them and never changes how
/// the record is read.
pub(super) fn validate_statement_corrections(
    value: &Value,
    location: &str,
) -> Result<(), EosmatError> {
    let place = format!("{location}.statement_corrections");
    let entries = value
        .as_array()
        .filter(|entries| !entries.is_empty())
        .ok_or_else(|| invalid_document(format!("{place} must be a non-empty array")))?;
    let mut statements = BTreeSet::new();
    for (index, entry) in entries.iter().enumerate() {
        let at = format!("{place}[{index}]");
        let entry = entry
            .as_object()
            .ok_or_else(|| invalid_document(format!("{at} must be an object")))?;
        let keys: BTreeSet<&str> = entry.keys().map(String::as_str).collect();
        let expected: BTreeSet<&str> = STATEMENT_CORRECTION_KEYS.iter().copied().collect();
        if keys != expected {
            return Err(invalid_document(format!(
                "{at} must have exactly the keys {}",
                STATEMENT_CORRECTION_KEYS.join(", ")
            )));
        }
        if !entry
            .get("corrected_on")
            .and_then(Value::as_str)
            .is_some_and(is_iso_date)
        {
            return Err(invalid_document(format!(
                "{at}.corrected_on must be an ISO date (YYYY-MM-DD)"
            )));
        }
        for key in ["superseded_statement", "correction", "revision"] {
            let text = entry.get(key).and_then(Value::as_str).unwrap_or_default();
            if text.trim().is_empty() {
                return Err(invalid_document(format!(
                    "{at}.{key} must be a non-empty string"
                )));
            }
        }
        let fields = distinct_strings(entry.get("fields")).ok_or_else(|| {
            invalid_document(format!(
                "{at}.fields must be a non-empty array of distinct paths"
            ))
        })?;
        for path in fields {
            let head = path.split('.').next().unwrap_or_default();
            if !is_dotted_path(path)
                || !AUDIT_RECORD_KEYS.contains(&head)
                || UNCORRECTED_AUDIT_BLOCKS.contains(&head)
            {
                return Err(invalid_document(format!(
                    "{at}.fields: {path:?} is not a dotted path into the record's audit blocks"
                )));
            }
        }
        if !distinct_strings(entry.get("contradicted_by"))
            .is_some_and(|paths| paths.iter().all(|path| is_dotted_path(path)))
        {
            return Err(invalid_document(format!(
                "{at}.contradicted_by must be a non-empty array of distinct dotted record field paths"
            )));
        }
        if !statements.insert(entry["superseded_statement"].as_str().unwrap_or_default()) {
            return Err(invalid_document(format!(
                "{place} corrects one statement twice"
            )));
        }
    }
    Ok(())
}

/// Fields of the material-level `superseded_material_text` block besides
/// `superseded_on`.
const SUPERSEDED_MATERIAL_TEXT_FIELDS: &[&str] = &["notes", "source", "datasets"];

/// Free-text fields of the material's `source` object whose original the
/// material block keeps under `source`.
const SUPERSEDED_SOURCE_TEXT_FIELDS: &[&str] = &["pattern_qualification"];

/// Free-text dataset fields whose original the material block keeps under
/// `datasets.<dataset identifier>`.
const SUPERSEDED_DATASET_TEXT_FIELDS: &[&str] = &["description", "notes"];

/// Validate a material's `superseded_material_text` audit block.
///
/// The block keeps the original top-level `notes` of a material replaced by a
/// text revision (`null`: absent before) with the ISO date `superseded_on` of
/// that revision, under `source` the original of a rewritten field of
/// [`SUPERSEDED_SOURCE_TEXT_FIELDS`] (a string) with its own `superseded_on`,
/// and under `datasets` the originals of replaced dataset text:
/// a non-empty object of dataset identifiers, each holding one or more of
/// [`SUPERSEDED_DATASET_TEXT_FIELDS`] (a string or `null`), its own
/// `superseded_on` and optionally `declaration_sha256`, the hash of the whole
/// declaration before the first rewrite. The block-level date belongs to the
/// notes and is present exactly when they are. It never changes how the
/// material is read.
pub(super) fn validate_superseded_material_text(
    value: &Value,
    location: &str,
) -> Result<(), EosmatError> {
    let place = format!("{location}.superseded_material_text");
    let object = value
        .as_object()
        .ok_or_else(|| invalid_document(format!("{place} must be an object")))?;
    let unknown: BTreeSet<&str> = object
        .keys()
        .map(String::as_str)
        .filter(|key| *key != "superseded_on" && !SUPERSEDED_MATERIAL_TEXT_FIELDS.contains(key))
        .collect();
    if !unknown.is_empty() {
        return Err(invalid_document(format!(
            "{place} has unknown fields {unknown:?}"
        )));
    }
    if !SUPERSEDED_MATERIAL_TEXT_FIELDS
        .iter()
        .any(|key| object.contains_key(*key))
    {
        return Err(invalid_document(format!(
            "{place} names no superseded field"
        )));
    }
    if object.contains_key("notes") || object.contains_key("superseded_on") {
        if !object.contains_key("notes") {
            return Err(invalid_document(format!(
                "{place}.superseded_on dates the notes; none are kept"
            )));
        }
        validate_superseded_on(object, &place)?;
    }
    if object
        .get("notes")
        .is_some_and(|value| !value.is_null() && !value.is_string())
    {
        return Err(invalid_document(format!(
            "{place}.notes must be a string or null"
        )));
    }
    if let Some(source) = object.get("source") {
        validate_superseded_source_text(source, &format!("{place}.source"))?;
    }
    let Some(datasets) = object.get("datasets") else {
        return Ok(());
    };
    let datasets = datasets
        .as_object()
        .filter(|datasets| !datasets.is_empty())
        .ok_or_else(|| invalid_document(format!("{place}.datasets must be a non-empty object")))?;
    for (identifier, fields) in datasets {
        let at = format!("{place}.datasets.{identifier}");
        let fields = fields
            .as_object()
            .filter(|fields| !fields.is_empty())
            .ok_or_else(|| invalid_document(format!("{at} must be a non-empty object")))?;
        let unknown: BTreeSet<&str> = fields
            .keys()
            .map(String::as_str)
            .filter(|key| {
                *key != "superseded_on"
                    && *key != "declaration_sha256"
                    && !SUPERSEDED_DATASET_TEXT_FIELDS.contains(key)
            })
            .collect();
        if !unknown.is_empty() {
            return Err(invalid_document(format!(
                "{at} has unknown fields {unknown:?}"
            )));
        }
        if fields.get("declaration_sha256").is_some_and(|digest| {
            !digest.as_str().is_some_and(|text| {
                text.len() == 64
                    && text
                        .bytes()
                        .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
            })
        }) {
            return Err(invalid_document(format!(
                "{at}.declaration_sha256 must be a lowercase hexadecimal SHA-256"
            )));
        }
        if !SUPERSEDED_DATASET_TEXT_FIELDS
            .iter()
            .any(|key| fields.contains_key(*key))
        {
            return Err(invalid_document(format!("{at} names no superseded field")));
        }
        validate_superseded_on(fields, &at)?;
        for key in SUPERSEDED_DATASET_TEXT_FIELDS {
            if fields
                .get(*key)
                .is_some_and(|text| !text.is_null() && !text.is_string())
            {
                return Err(invalid_document(format!(
                    "{at}.{key} must be a string or null"
                )));
            }
        }
    }
    Ok(())
}

/// The `source` entry of a `superseded_material_text` block: the original of
/// each rewritten field of [`SUPERSEDED_SOURCE_TEXT_FIELDS`] (a string; only a
/// present field is rewritten) and its own `superseded_on`.
fn validate_superseded_source_text(source: &Value, at: &str) -> Result<(), EosmatError> {
    let fields = source
        .as_object()
        .ok_or_else(|| invalid_document(format!("{at} must be an object")))?;
    let unknown: BTreeSet<&str> = fields
        .keys()
        .map(String::as_str)
        .filter(|key| *key != "superseded_on" && !SUPERSEDED_SOURCE_TEXT_FIELDS.contains(key))
        .collect();
    if !unknown.is_empty() {
        return Err(invalid_document(format!(
            "{at} has unknown fields {unknown:?}"
        )));
    }
    if !SUPERSEDED_SOURCE_TEXT_FIELDS
        .iter()
        .any(|key| fields.contains_key(*key))
    {
        return Err(invalid_document(format!("{at} names no superseded field")));
    }
    validate_superseded_on(fields, at)?;
    for key in SUPERSEDED_SOURCE_TEXT_FIELDS {
        if fields.get(*key).is_some_and(|text| !text.is_string()) {
            return Err(invalid_document(format!("{at}.{key} must be a string")));
        }
    }
    Ok(())
}

/// `superseded_on` of a block must be a calendar date written `YYYY-MM-DD`.
fn validate_superseded_on(
    object: &serde_json::Map<String, Value>,
    place: &str,
) -> Result<(), EosmatError> {
    if object
        .get("superseded_on")
        .and_then(Value::as_str)
        .is_some_and(is_iso_date)
    {
        Ok(())
    } else {
        Err(invalid_document(format!(
            "{place}.superseded_on must be an ISO date (YYYY-MM-DD)"
        )))
    }
}

/// Whether `text` is a calendar date written `YYYY-MM-DD`.
fn is_iso_date(text: &str) -> bool {
    let bytes = text.as_bytes();
    if bytes.len() != 10
        || bytes[4] != b'-'
        || bytes[7] != b'-'
        || !bytes
            .iter()
            .enumerate()
            .all(|(index, byte)| index == 4 || index == 7 || byte.is_ascii_digit())
    {
        return false;
    }
    let number = |range: std::ops::Range<usize>| text[range].parse::<u32>().unwrap_or(0);
    let (year, month, day) = (number(0..4), number(5..7), number(8..10));
    let leap = (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
    let days = match month {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 if leap => 29,
        2 => 28,
        _ => return false,
    };
    year >= 1 && (1..=days).contains(&day)
}

/// Whether a record names a sidecar entry and carries no inline audit.
pub(super) fn is_external(record: &Value) -> bool {
    record
        .get("check")
        .and_then(|check| check.get("audit"))
        .is_some_and(Value::is_string)
        && !AUDIT_RECORD_KEYS
            .iter()
            .any(|key| record.get(*key).is_some())
}

/// Reconstruction-report links implied by the material and record identifiers.
fn derived_report_links(material: &str, record: &str) -> [(&'static str, String); 3] {
    [
        (
            "report_url",
            format!(
                "https://peritheos.readthedocs.io/en/latest/reconstruction-reports/{material}/#record-{record}"
            ),
        ),
        (
            "report_path",
            format!("docs/reconstruction-reports/{material}.md#record-{record}"),
        ),
        ("report", REPORT_LEDGER.to_owned()),
    ]
}

/// Regenerate the identifier-derived report links of a bundled entry.
fn expand_entry(entry: &Map<String, Value>, material: &str, record: &str) -> Map<String, Value> {
    let mut result = entry.clone();
    if let Some(assessment) = result
        .get_mut("evidence")
        .and_then(Value::as_object_mut)
        .and_then(|evidence| evidence.get_mut("reproduction"))
        .and_then(Value::as_object_mut)
        .and_then(|reproduction| reproduction.get_mut("assessment"))
        .and_then(Value::as_object_mut)
        .filter(|assessment| !assessment.is_empty())
    {
        for (key, value) in derived_report_links(material, record) {
            assessment
                .entry(key.to_owned())
                .or_insert(Value::String(value));
        }
    }
    result
}

fn identifier_text(value: Option<&Value>) -> String {
    match value {
        Some(Value::String(text)) => text.clone(),
        Some(other) => other.to_string(),
        None => "None".to_owned(),
    }
}

/// Validate the envelope and entry keys of an audit sidecar.
pub(super) fn validate_sidecar(sidecar: &Value, material: &str) -> Result<(), EosmatError> {
    let object = sidecar
        .as_object()
        .ok_or_else(|| invalid_document("an EOSMAT audit sidecar must be a JSON object"))?;
    if object.get("format").and_then(Value::as_str) != Some(EOSMAT_AUDIT_FORMAT)
        || object.get("format_version").and_then(Value::as_u64) != Some(5)
    {
        return Err(invalid_document(format!(
            "audit sidecar for {material:?} must declare format {EOSMAT_AUDIT_FORMAT:?} and format_version 5"
        )));
    }
    if object.get("material").and_then(Value::as_str) != Some(material) {
        return Err(invalid_document(format!(
            "audit sidecar names material {}, expected {material:?}",
            object.get("material").unwrap_or(&Value::Null)
        )));
    }
    let records = object
        .get("records")
        .and_then(Value::as_object)
        .ok_or_else(|| invalid_document("audit sidecar records must be an object"))?;
    for (identifier, entry) in records {
        if !entry.as_object().is_some_and(|entry| {
            entry
                .keys()
                .all(|key| AUDIT_RECORD_KEYS.contains(&key.as_str()))
        }) {
            return Err(invalid_document(format!(
                "audit sidecar entry {identifier:?} may contain only {}",
                AUDIT_RECORD_KEYS.join(", ")
            )));
        }
        if let Some(block) = entry.get("superseded_record_text") {
            validate_superseded_record_text(block, &format!("audit sidecar entry {identifier:?}"))?;
        }
        if let Some(block) = entry.get("statement_corrections") {
            validate_statement_corrections(block, &format!("audit sidecar entry {identifier:?}"))?;
        }
        if let Some(block) = entry.get("range_evidence") {
            validate_range_evidence(block, &format!("audit sidecar entry {identifier:?}"))?;
        }
    }
    if let Some(block) = object.get("superseded_material_text") {
        validate_superseded_material_text(block, &format!("audit sidecar for {material:?}"))?;
    }
    Ok(())
}

/// Return the complete inline document: record file plus sidecar entries.
pub(super) fn merge(document: &Value, sidecar: &Value) -> Result<Value, EosmatError> {
    let material = identifier_text(document.get("identifier"));
    validate_sidecar(sidecar, &material)?;
    let entries = sidecar["records"]
        .as_object()
        .expect("validated sidecar records");
    let mut result = document.clone();
    let records = result
        .get_mut("eos_records")
        .and_then(Value::as_array_mut)
        .ok_or_else(|| invalid_document("eos_records must be an array"))?;
    let mut seen = BTreeSet::new();
    for record in records {
        let identifier = identifier_text(record.get("identifier"));
        let Some(entry) = entries.get(&identifier).and_then(Value::as_object) else {
            continue;
        };
        let record = record
            .as_object_mut()
            .ok_or_else(|| invalid_document("EOS record must be an object"))?;
        let collision: BTreeSet<&str> = entry
            .keys()
            .filter(|key| record.contains_key(*key))
            .map(String::as_str)
            .collect();
        if !collision.is_empty() {
            return Err(invalid_document(format!(
                "record {identifier:?} holds {collision:?} both inline and in its audit sidecar"
            )));
        }
        record.extend(expand_entry(entry, &material, &identifier));
        seen.insert(identifier);
    }
    let unknown: BTreeSet<&str> = entries
        .keys()
        .filter(|key| !seen.contains(*key))
        .map(String::as_str)
        .collect();
    if !unknown.is_empty() {
        return Err(invalid_document(format!(
            "audit sidecar for {material:?} names unknown records {unknown:?}"
        )));
    }
    // The material-level block becomes a top-level key of the complete document.
    if let Some(block) = sidecar.get("superseded_material_text") {
        let top = result
            .as_object_mut()
            .ok_or_else(|| invalid_document("an EOSMAT document must be a JSON object"))?;
        if top.contains_key("superseded_material_text") {
            return Err(invalid_document(format!(
                "material {material:?} holds superseded_material_text both inline and in its audit sidecar"
            )));
        }
        top.insert("superseded_material_text".into(), block.clone());
    }
    Ok(result)
}

/// Merge the sidecars named by `check.audit` references, relative to `base`.
pub(super) fn merge_referenced(document: &Value, base: &Path) -> Result<Value, EosmatError> {
    let Some(records) = document.get("eos_records").and_then(Value::as_array) else {
        return Ok(document.clone());
    };
    let mut files: BTreeMap<String, Value> = BTreeMap::new();
    for record in records.iter().filter(|record| is_external(record)) {
        let reference = record["check"]["audit"].as_str().unwrap_or_default();
        let (relative, fragment) = reference.split_once('#').unwrap_or((reference, ""));
        let identifier = identifier_text(record.get("identifier"));
        if !fragment.is_empty() && fragment != identifier {
            return Err(invalid_document(format!(
                "check.audit {reference:?} does not name record {identifier:?}"
            )));
        }
        if files.contains_key(relative) {
            continue;
        }
        let path = base.join(relative);
        let text = std::fs::read_to_string(&path).map_err(|source| {
            if source.kind() == std::io::ErrorKind::NotFound {
                EosmatError::MissingAudit {
                    path: path.clone(),
                    record: identifier.clone(),
                    source,
                }
            } else {
                EosmatError::Io(std::io::Error::new(
                    source.kind(),
                    format!("{}: {source}", path.display()),
                ))
            }
        })?;
        files.insert(relative.to_owned(), serde_json::from_str(&text)?);
    }
    let material = identifier_text(document.get("identifier"));
    let present: BTreeSet<String> = records
        .iter()
        .map(|record| identifier_text(record.get("identifier")))
        .collect();
    let mut result = document.clone();
    for sidecar in files.values() {
        validate_sidecar(sidecar, &material)?;
        let mut selected = sidecar.clone();
        selected["records"]
            .as_object_mut()
            .expect("validated sidecar records")
            .retain(|key, _| present.contains(key));
        result = merge(&result, &selected)?;
    }
    Ok(result)
}
