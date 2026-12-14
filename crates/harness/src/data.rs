//! Reading reference datasets: JSON Lines, schema 1 (see `docs/data-format.md`).

use std::collections::BTreeMap;
use std::fmt;
use std::path::Path;

use serde::Deserialize;

/// The only schema version this harness understands.
const SCHEMA: u32 = 1;

/// A malformed or unreadable dataset.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DataError(pub String);

impl fmt::Display for DataError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for DataError {}

/// A rule-assigned label on a point (assigned by the generator, never by hand).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Tag {
    /// The function has a pole or is undefined here; mpmath is not evaluated.
    Pole,
    /// The true value is finite but larger in magnitude than `f64::MAX`.
    Overflow,
    /// mpmath gave different doubles at its two precisions; point not judged.
    UnstableReference,
    /// An exact index output rests on a comparison of a computed quantity
    /// with a threshold, within rounding of it; point not judged.
    NearThreshold,
}

/// Accuracy demanded of every implementation of a function.
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct Tolerance {
    /// Maximum relative error (see [`crate::rel_error`]).
    pub rel: f64,
    /// Why this tolerance is right for this function.
    pub reason: String,
}

/// Version of a reference tool.
#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
pub struct ToolVersion {
    /// Version string, e.g. `1.4.1`.
    pub version: String,
}

/// The first line of a dataset: what it contains and how it was made.
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct Header {
    /// Format version.
    pub schema: u32,
    /// Dataset name, e.g. `erfcx`.
    pub function: String,
    /// What the function is.
    pub description: String,
    /// Input names, in order.
    pub inputs: Vec<String>,
    /// Output names, in order.
    pub outputs: Vec<String>,
    /// Number of point records that follow.
    pub points: usize,
    /// Accuracy every implementation must meet.
    pub tolerance: Tolerance,
    /// How the inputs were chosen.
    pub grid: String,
    /// mpmath version used as the arbiter.
    pub mpmath: ToolVersion,
    /// SciPy version used as the practical reference.
    pub scipy: ToolVersion,
    /// Array outputs compared exactly (index outputs such as peak positions).
    #[serde(default)]
    pub exact: Vec<String>,
    /// Array outputs judged by rule C, each with the formula of its scale.
    #[serde(default)]
    pub scale: BTreeMap<String, String>,
    /// Scaled outputs whose elements are complex numbers, stored as the real
    /// and imaginary parts in turn and judged by the modulus of the error.
    #[serde(default)]
    pub complex: Vec<String>,
    /// Complex outputs that are sets (roots, zeros, poles): the crate's
    /// elements are paired with mpmath's by the matching that makes the
    /// largest element error smallest, whatever order either lists them in.
    #[serde(default)]
    pub unordered: Vec<String>,
}

impl Header {
    /// Whether output `name` is an array (exact or scaled) rather than a scalar.
    #[must_use]
    pub fn is_array(&self, name: &str) -> bool {
        self.exact.iter().any(|n| n == name) || self.scale.contains_key(name)
    }

    /// Whether output `name` holds complex elements (real and imaginary
    /// parts in turn).
    #[must_use]
    pub fn is_complex(&self, name: &str) -> bool {
        self.complex.iter().any(|n| n == name)
    }

    /// Whether output `name` is a set, compared in any order (shared array
    /// rule 8 in `docs/conventions.md`).
    #[must_use]
    pub fn is_unordered(&self, name: &str) -> bool {
        self.unordered.iter().any(|n| n == name)
    }

    /// Whether any output is an array.
    #[must_use]
    pub fn has_arrays(&self) -> bool {
        !self.exact.is_empty() || !self.scale.is_empty()
    }

    /// The exact and scaled outputs must be outputs, no output both, and
    /// every complex output a scaled one, every unordered output a complex one.
    fn validate(&self) -> Result<(), DataError> {
        let unknown = self
            .exact
            .iter()
            .chain(self.scale.keys())
            .find(|n| !self.outputs.contains(n));
        if let Some(n) = unknown {
            return Err(DataError(format!("header: {n:?} is not an output")));
        }
        if let Some(n) = self.exact.iter().find(|n| self.scale.contains_key(*n)) {
            return Err(DataError(format!("header: {n:?} is both exact and scaled")));
        }
        if let Some(n) = self.complex.iter().find(|n| !self.scale.contains_key(*n)) {
            return Err(DataError(format!(
                "header: complex {n:?} is not a scaled output"
            )));
        }
        if let Some(n) = self.unordered.iter().find(|n| !self.is_complex(n)) {
            return Err(DataError(format!(
                "header: unordered {n:?} is not a complex output"
            )));
        }
        Ok(())
    }
}

/// A value in the data: a JSON number, or `"nan"`, `"inf"`, `"-inf"`.
#[derive(Deserialize)]
#[serde(untagged)]
enum Num {
    Finite(f64),
    Special(String),
}

impl Num {
    fn value(&self) -> Result<f64, DataError> {
        match self {
            Self::Finite(v) => Ok(*v),
            Self::Special(s) => match s.as_str() {
                "nan" => Ok(f64::NAN),
                "inf" => Ok(f64::INFINITY),
                "-inf" => Ok(f64::NEG_INFINITY),
                other => Err(DataError(format!("bad number {other:?}"))),
            },
        }
    }
}

type RawValues = BTreeMap<String, Vec<Num>>;

#[derive(Deserialize)]
struct RawPoint {
    #[serde(rename = "in")]
    inputs: RawValues,
    mpmath: RawValues,
    scipy: RawValues,
    #[serde(default)]
    scale: RawValues,
    #[serde(default)]
    tags: Vec<Tag>,
}

/// Named values: each name maps to a list (length 1 for scalars).
pub type Values = BTreeMap<String, Vec<f64>>;

/// One reference point.
#[derive(Debug, Clone, PartialEq)]
pub struct Point {
    /// Input values by name.
    pub inputs: Values,
    /// mpmath (arbiter) outputs by name, correctly rounded to `f64`.
    pub mpmath: Values,
    /// SciPy outputs by name.
    pub scipy: Values,
    /// Rule C's scale s_i per element of each scaled output (empty for
    /// datasets without scaled outputs).
    pub scale: Values,
    /// Rule-assigned tags.
    pub tags: Vec<Tag>,
}

impl Point {
    /// The scalar input `name`.
    ///
    /// # Panics
    ///
    /// If `name` is not an input of length 1 (a bug in the check crate).
    #[must_use]
    pub fn scalar(&self, name: &str) -> f64 {
        match self.inputs.get(name).map(Vec::as_slice) {
            Some([v]) => *v,
            _ => panic!("no scalar input {name:?}"),
        }
    }

    /// All inputs flattened in the header's input order.
    #[must_use]
    pub fn flat_inputs(&self, header: &Header) -> Vec<f64> {
        header
            .inputs
            .iter()
            .flat_map(|n| self.inputs[n].iter().copied())
            .collect()
    }
}

/// A parsed, validated dataset.
#[derive(Debug, Clone, PartialEq)]
pub struct Dataset {
    /// Metadata line.
    pub header: Header,
    /// Point records, in file order.
    pub points: Vec<Point>,
}

fn convert(raw: &RawValues, names: &[String], what: &str) -> Result<Values, DataError> {
    if raw.len() != names.len() || names.iter().any(|n| !raw.contains_key(n)) {
        return Err(DataError(format!("{what}: expected names {names:?}")));
    }
    raw.iter()
        .map(|(k, v)| {
            Ok((
                k.clone(),
                v.iter().map(Num::value).collect::<Result<_, _>>()?,
            ))
        })
        .collect()
}

/// A scalar output has one mpmath value; a complex output an even number
/// (two parts per element); a scaled output one finite, non-negative scale
/// per mpmath element.
fn check_shapes(header: &Header, point: &Point) -> Result<(), String> {
    for name in &header.outputs {
        let n = point.mpmath[name].len();
        if !header.is_array(name) && n != 1 {
            return Err(format!("scalar output {name:?} has {n} values"));
        }
        if header.is_complex(name) && !n.is_multiple_of(2) {
            return Err(format!("complex output {name:?} has {n} parts"));
        }
    }
    for (name, s) in &point.scale {
        let parts = if header.is_complex(name) { 2 } else { 1 };
        if s.len() * parts != point.mpmath[name].len() {
            return Err(format!("scale of {name:?} has {} values", s.len()));
        }
        if !s.iter().all(|v| v.is_finite() && *v >= 0.0) {
            return Err(format!("scale of {name:?} is not finite and non-negative"));
        }
    }
    Ok(())
}

impl Dataset {
    /// Parses and validates dataset text.
    ///
    /// # Errors
    ///
    /// On malformed JSON, an unknown schema, a wrong point count, missing
    /// names, a non-finite mpmath value at an untagged point, or array
    /// outputs that break the rules of [`Header::exact`] and
    /// [`Header::scale`].
    pub fn parse(text: &str) -> Result<Self, DataError> {
        let mut lines = text.lines();
        let first = lines
            .next()
            .ok_or_else(|| DataError("empty dataset".into()))?;
        let header: Header =
            serde_json::from_str(first).map_err(|e| DataError(format!("header: {e}")))?;
        if header.schema != SCHEMA {
            return Err(DataError(format!("unsupported schema {}", header.schema)));
        }
        header.validate()?;
        let mut points = Vec::new();
        for (i, line) in lines.enumerate() {
            let at = |m: String| DataError(format!("{} point {i}: {m}", header.function));
            let raw: RawPoint = serde_json::from_str(line).map_err(|e| at(e.to_string()))?;
            let scaled: Vec<String> = header.scale.keys().cloned().collect();
            let point = Point {
                inputs: convert(&raw.inputs, &header.inputs, "inputs").map_err(|e| at(e.0))?,
                mpmath: convert(&raw.mpmath, &header.outputs, "mpmath").map_err(|e| at(e.0))?,
                scipy: convert(&raw.scipy, &header.outputs, "scipy").map_err(|e| at(e.0))?,
                scale: convert(&raw.scale, &scaled, "scale").map_err(|e| at(e.0))?,
                tags: raw.tags,
            };
            let finite = point.mpmath.values().flatten().all(|v| v.is_finite());
            if !finite && point.tags.is_empty() {
                return Err(at("non-finite mpmath value at an untagged point".into()));
            }
            check_shapes(&header, &point).map_err(at)?;
            points.push(point);
        }
        if points.len() != header.points {
            return Err(DataError(format!(
                "header says {} points, found {}",
                header.points,
                points.len()
            )));
        }
        Ok(Self { header, points })
    }

    /// Loads `reference/data/<name>.jsonl` from `root`.
    ///
    /// # Errors
    ///
    /// If the file cannot be read or fails [`Dataset::parse`].
    pub fn load(root: &Path, name: &str) -> Result<Self, DataError> {
        let path = root.join("reference/data").join(format!("{name}.jsonl"));
        let text = std::fs::read_to_string(&path)
            .map_err(|e| DataError(format!("{}: {e}", path.display())))?;
        Self::parse(&text)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub(crate) const HEADER: &str = r#"{"schema":1,"function":"f","description":"d","inputs":["x"],"outputs":["y"],"points":2,"tolerance":{"rel":1e-13,"reason":"r"},"grid":"g","mpmath":{"version":"1.4.1","dps":[50,100]},"scipy":{"version":"1.18.1","function":"s"},"numpy":"2","python":"3.13"}"#;

    pub(crate) fn sample() -> String {
        format!(
            "{HEADER}\n{}\n{}\n",
            r#"{"in":{"x":[0.5]},"mpmath":{"y":[0.1]},"scipy":{"y":[0.1]}}"#,
            r#"{"in":{"x":[-30]},"mpmath":{"y":["inf"]},"scipy":{"y":["-inf"]},"tags":["overflow"]}"#
        )
    }

    #[test]
    fn parses_numbers_specials_and_tags() {
        let d = Dataset::parse(&sample()).unwrap();
        assert_eq!(d.header.function, "f");
        assert_eq!(d.points.len(), 2);
        assert_eq!(d.points[0].scalar("x").to_bits(), 0.5f64.to_bits());
        assert_eq!(d.points[1].mpmath["y"], vec![f64::INFINITY]);
        assert_eq!(d.points[1].scipy["y"], vec![f64::NEG_INFINITY]);
        assert_eq!(d.points[1].tags, vec![Tag::Overflow]);
        assert_eq!(d.points[1].flat_inputs(&d.header), vec![-30.0]);
    }

    #[test]
    fn parses_decimals_exactly() {
        // 0.1 must become the nearest double; float_roundtrip guarantees it.
        let text = sample().replace("0.1]", "2.2250738585072011e-308]");
        let d = Dataset::parse(&text).unwrap();
        assert_eq!(
            d.points[0].mpmath["y"][0].to_bits(),
            2.225_073_858_507_201e-308_f64.to_bits()
        );
    }

    #[test]
    fn nan_string_parses() {
        let text = sample().replace(r#""inf"]"#, r#""nan"]"#);
        assert!(Dataset::parse(&text).unwrap().points[1].mpmath["y"][0].is_nan());
    }

    fn err(text: &str) -> String {
        Dataset::parse(text).unwrap_err().to_string()
    }

    #[test]
    fn rejects_malformed_data() {
        assert_eq!(err(""), "empty dataset");
        assert!(err("{").starts_with("header:"));
        assert!(err(&sample().replace(r#""schema":1"#, r#""schema":2"#)).contains("schema 2"));
        assert!(err(&sample().replace(r#""points":2"#, r#""points":3"#)).contains("found 2"));
        assert!(err(&sample().replace(r#""inf"]"#, r#""big"]"#)).contains("bad number"));
        assert!(err(&sample().replace(r#""x":[0.5]"#, r#""z":[0.5]"#)).contains("inputs"));
        assert!(
            err(&sample().replace(r#"{"y":[0.1]},"scipy""#, r#"{},"scipy""#)).contains("mpmath")
        );
        assert!(
            err(&sample().replace(r#""scipy":{"y":[0.1]}"#, r#""scipy":{}"#)).contains("scipy")
        );
        assert!(err(&sample().replace(r#","tags":["overflow"]"#, "")).contains("untagged"));
        assert!(err(&format!("{HEADER}\nnot json\n")).contains("point 0"));
    }

    /// One point with an exact output `i` and a scaled output `p`.
    pub(crate) fn array_text(point: &str) -> String {
        let head = HEADER
            .replace(
                r#""outputs":["y"]"#,
                r#""outputs":["i","p"],"exact":["i"],"scale":{"p":"s"}"#,
            )
            .replace(r#""points":2"#, r#""points":1"#);
        format!("{head}\n{point}\n")
    }

    pub(crate) const ARRAY_POINT: &str = r#"{"in":{"x":[0.5]},"mpmath":{"i":[1,4],"p":[0.5,2]},"scipy":{"i":[1],"p":[0.5]},"scale":{"p":[1,2]}}"#;

    #[test]
    fn parses_array_outputs_and_scales() {
        let d = Dataset::parse(&array_text(ARRAY_POINT)).unwrap();
        let h = &d.header;
        assert_eq!(h.exact, vec!["i".to_string()]);
        assert_eq!(h.scale["p"], "s");
        assert!(h.is_array("i") && h.is_array("p") && h.has_arrays());
        assert_eq!(d.points[0].mpmath["i"], vec![1.0, 4.0]);
        assert_eq!(d.points[0].scale["p"], vec![1.0, 2.0]);
        // SciPy may disagree on the shape; only mpmath and the scale must agree.
        assert_eq!(d.points[0].scipy["p"], vec![0.5]);
        // Empty arrays are valid.
        let empty = r#"{"in":{"x":[0.5]},"mpmath":{"i":[],"p":[]},"scipy":{"i":[],"p":[]},"scale":{"p":[]}}"#;
        assert!(Dataset::parse(&array_text(empty)).unwrap().points[0].mpmath["i"].is_empty());
        // Exact outputs alone, or scaled outputs alone, make an array dataset.
        let exact_only = Dataset::parse(&array_text(ARRAY_POINT)).unwrap().header;
        let mut h = exact_only.clone();
        h.scale.clear();
        assert!(h.has_arrays());
        let mut h = exact_only;
        h.exact.clear();
        assert!(h.has_arrays());
        // Scalar datasets have no array outputs.
        let s = Dataset::parse(&sample()).unwrap();
        assert!(!s.header.has_arrays() && !s.header.is_array("y"));
        assert!(s.points[0].scale.is_empty());
    }

    #[test]
    fn rejects_broken_array_data() {
        let bad_head = |from: &str, to: &str| err(&array_text(ARRAY_POINT).replacen(from, to, 1));
        assert!(
            bad_head(r#""exact":["i"]"#, r#""exact":["q"]"#).contains("\"q\" is not an output")
        );
        assert!(bad_head(r#""scale":{"p":"s"}"#, r#""scale":{"z":"s"}"#).contains("not an output"));
        assert!(
            bad_head(r#""exact":["i"]"#, r#""exact":["i","p"]"#).contains("both exact and scaled")
        );
        let bad = |from: &str, to: &str| err(&array_text(&ARRAY_POINT.replace(from, to)));
        assert!(bad(r#","scale":{"p":[1,2]}"#, "").contains("scale"));
        assert!(bad("[1,2]}", "[1]}").contains("scale of \"p\" has 1 values"));
        assert!(bad("[1,2]}", r#"[1,"inf"]}"#).contains("not finite and non-negative"));
        assert!(bad("[1,2]}", "[1,-2]}").contains("not finite and non-negative"));
        assert!(
            err(&sample().replace(r#"{"y":[0.1]},"scipy""#, r#"{"y":[0.1,0.2]},"scipy""#))
                .contains("scalar output \"y\" has 2 values")
        );
    }

    /// One point with a complex output `z` (two elements).
    pub(crate) fn complex_text(point: &str) -> String {
        let head = HEADER
            .replace(
                r#""outputs":["y"]"#,
                r#""outputs":["z"],"scale":{"z":"s"},"complex":["z"]"#,
            )
            .replace(r#""points":2"#, r#""points":1"#);
        format!("{head}\n{point}\n")
    }

    pub(crate) const COMPLEX_POINT: &str = r#"{"in":{"x":[0.5]},"mpmath":{"z":[3,4,0,1]},"scipy":{"z":[3,4,0,1]},"scale":{"z":[1,2]}}"#;

    #[test]
    fn parses_complex_outputs_as_parts_with_one_scale_per_element() {
        let d = Dataset::parse(&complex_text(COMPLEX_POINT)).unwrap();
        assert!(d.header.is_complex("z") && d.header.is_array("z"));
        assert_eq!(d.points[0].mpmath["z"], vec![3.0, 4.0, 0.0, 1.0]);
        assert_eq!(d.points[0].scale["z"], vec![1.0, 2.0]);
        assert!(!Dataset::parse(&sample()).unwrap().header.is_complex("y"));
        let bad = |from: &str, to: &str| err(&complex_text(&COMPLEX_POINT.replace(from, to)));
        assert!(bad("[3,4,0,1]},", "[3,4,0]},").contains("complex output \"z\" has 3 parts"));
        assert!(bad("[1,2]}", "[1,2,3,4]}").contains("scale of \"z\" has 4 values"));
        assert!(bad("[1,2]}", "[1]}").contains("scale of \"z\" has 1 values"));
        let unscaled =
            complex_text(COMPLEX_POINT).replace(r#""complex":["z"]"#, r#""complex":["w"]"#);
        assert!(err(&unscaled).contains("complex \"w\" is not a scaled output"));
    }

    #[test]
    fn parses_unordered_outputs_only_when_complex() {
        let set = complex_text(COMPLEX_POINT)
            .replace(r#""complex":["z"]"#, r#""complex":["z"],"unordered":["z"]"#);
        let d = Dataset::parse(&set).unwrap();
        assert!(d.header.is_unordered("z"));
        assert!(
            !Dataset::parse(&complex_text(COMPLEX_POINT))
                .unwrap()
                .header
                .is_unordered("z")
        );
        let not_complex = complex_text(COMPLEX_POINT)
            .replace(r#""complex":["z"]"#, r#""complex":[],"unordered":["z"]"#);
        assert!(err(&not_complex).contains("unordered \"z\" is not a complex output"));
    }

    #[test]
    #[should_panic(expected = "no scalar input \"q\"")]
    fn scalar_panics_on_unknown_input() {
        let d = Dataset::parse(&sample()).unwrap();
        let _ = d.points[0].scalar("q");
    }

    #[test]
    fn load_reads_from_reference_dir_and_reports_missing_files() {
        let dir = std::env::temp_dir().join(format!("rsv-load-{}", std::process::id()));
        std::fs::create_dir_all(dir.join("reference/data")).unwrap();
        std::fs::write(dir.join("reference/data/f.jsonl"), sample()).unwrap();
        assert_eq!(Dataset::load(&dir, "f").unwrap().points.len(), 2);
        assert!(
            Dataset::load(&dir, "missing")
                .unwrap_err()
                .0
                .contains("missing.jsonl")
        );
        std::fs::remove_dir_all(dir).unwrap();
    }
}
