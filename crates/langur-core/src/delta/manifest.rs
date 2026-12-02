//! Deterministic, zero-dependency `<out>.manifest.json` (`schema_version: 1`)
//! read/write and atomic update helpers uniting all Langur differential modalities
//! (`.diff.gz`, `.gene.diff.gz`, `.dge.diff.gz`, `.annotated.diff.gz`, `cohort_qc.tsv`,
//! and reserved `v1.5.0` `apa` slot) for downstream consumers such as `langur annotate`
//! and `langur report`.

use crate::error::{LangurError, Result};
use std::collections::BTreeMap;
use std::fmt::Write as FmtWrite;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Component, Path, PathBuf};

pub const MANIFEST_SCHEMA_VERSION: u32 = 1;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ManifestSample {
    pub sample: String,
    pub group: String,
    pub psi_file: String,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ManifestDesign {
    /// `"two_group"` or `"glm"`
    pub mode: String,
    pub formula: Option<String>,
    pub test_label: String,
    pub is_omnibus: bool,
    pub n_samples: usize,
    pub samples: Vec<ManifestSample>,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ManifestFiles {
    pub diff: Option<String>,
    pub gene: Option<String>,
    pub dge: Option<String>,
    pub annotated: Option<String>,
    pub qc: Option<String>,
    /// Reserved for v1.5.0 PAS-anchored APA table.
    pub apa: Option<String>,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ManifestModalities {
    pub splicing: bool,
    pub eb_posterior: bool,
    pub gene_summary: bool,
    pub dge: bool,
    pub annotated: bool,
    pub qc: bool,
    /// Reserved for v1.5.0 PAS-anchored APA modality.
    pub apa: bool,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ManifestSummary {
    pub events_tested: usize,
    pub events_fdr_05: usize,
    pub genes_tested_dge: usize,
    pub genes_dge_fdr_05: usize,
    pub genes_splicing_fdr_05: usize,
    pub events_nmd_inc: usize,
    pub events_nmd_exc: usize,
    pub apa_tested: usize,
    pub apa_fdr_05: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DeltaManifest {
    pub schema_version: u32,
    pub langur_version: String,
    pub design: ManifestDesign,
    pub files: ManifestFiles,
    pub modalities: ManifestModalities,
    pub summary: ManifestSummary,
}

/// Compute a portable relative path from `base_dir` to `target` without touching the filesystem
/// (falls back to `target` verbatim if roots differ, e.g. different drives).
pub fn relative_path_string(base_dir: &Path, target: &Path) -> String {
    fn norm(p: &Path) -> Vec<Component<'_>> {
        let mut out = Vec::new();
        for c in p.components() {
            match c {
                Component::CurDir => {}
                Component::ParentDir => {
                    if matches!(out.last(), Some(Component::Normal(_))) {
                        out.pop();
                    } else if !matches!(out.last(), Some(Component::RootDir | Component::Prefix(_))) {
                        out.push(c);
                    }
                }
                other => out.push(other),
            }
        }
        out
    }

    let b = norm(base_dir);
    let t = norm(target);

    // Only compute a relative path when both are absolute or both are relative.
    let b_abs = matches!(b.first(), Some(Component::RootDir | Component::Prefix(_)));
    let t_abs = matches!(t.first(), Some(Component::RootDir | Component::Prefix(_)));
    if b_abs != t_abs {
        return target.to_string_lossy().replace('\\', "/");
    }
    if b_abs && b.first() != t.first() {
        return target.to_string_lossy().replace('\\', "/");
    }

    let mut common = 0usize;
    while common < b.len() && common < t.len() && b[common] == t[common] {
        common += 1;
    }

    // If a relative `base_dir` still has unmatched leading `..` components, we cannot
    // reconstruct the traversed directory names without touching the filesystem.
    if b[common..]
        .iter()
        .any(|c| matches!(c, Component::ParentDir))
    {
        return target.to_string_lossy().replace('\\', "/");
    }

    let mut rel = PathBuf::new();
    for _ in common..b.len() {
        rel.push("..");
    }
    for c in &t[common..] {
        rel.push(c.as_os_str());
    }
    if rel.as_os_str().is_empty() {
        ".".to_owned()
    } else {
        rel.to_string_lossy().replace('\\', "/")
    }
}

/// Resolve a file path recorded inside a manifest against the manifest's parent directory.
pub fn resolve_manifest_member(manifest_path: &Path, member: &str) -> PathBuf {
    let p = Path::new(member);
    if p.is_absolute() {
        p.to_path_buf()
    } else {
        let parent = manifest_path
            .parent()
            .filter(|d| !d.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        parent.join(p)
    }
}

/// Strip known Langur differential output suffixes to obtain the canonical output stem.
pub fn strip_delta_output_suffix(out: &Path) -> String {
    let raw = out.to_string_lossy();
    let stem = raw
        .strip_suffix(".annotated.diff.gz")
        .or_else(|| raw.strip_suffix(".annotated.diff"))
        .or_else(|| raw.strip_suffix(".gene.diff.gz"))
        .or_else(|| raw.strip_suffix(".gene.diff"))
        .or_else(|| raw.strip_suffix(".dge.diff.gz"))
        .or_else(|| raw.strip_suffix(".dge.diff"))
        .or_else(|| raw.strip_suffix(".apa.diff.gz"))
        .or_else(|| raw.strip_suffix(".apa.diff"))
        .or_else(|| raw.strip_suffix(".manifest.json"))
        .or_else(|| raw.strip_suffix(".diff.gz"))
        .or_else(|| raw.strip_suffix(".diff"))
        .unwrap_or(&raw);
    stem.to_owned()
}

/// Escape a Rust string as a valid RFC 8259 JSON string literal (including surrounding quotes).
pub fn json_escape_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\u{08}' => out.push_str("\\b"),
            '\u{0C}' => out.push_str("\\f"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn json_opt_str(v: &Option<String>) -> String {
    match v {
        Some(s) => json_escape_str(s),
        None => "null".to_owned(),
    }
}

impl DeltaManifest {
    /// Render strictly deterministic, pretty-printed JSON (no timestamps, fixed key order).
    pub fn to_json_pretty(&self) -> String {
        let mut s = String::with_capacity(1024);
        s.push_str("{\n");
        let _ = writeln!(s, "  \"schema_version\": {},", self.schema_version);
        let _ = writeln!(
            s,
            "  \"langur_version\": {},",
            json_escape_str(&self.langur_version)
        );
        s.push_str("  \"design\": {\n");
        let _ = writeln!(s, "    \"mode\": {},", json_escape_str(&self.design.mode));
        let _ = writeln!(s, "    \"formula\": {},", json_opt_str(&self.design.formula));
        let _ = writeln!(
            s,
            "    \"test_label\": {},",
            json_escape_str(&self.design.test_label)
        );
        let _ = writeln!(s, "    \"is_omnibus\": {},", self.design.is_omnibus);
        let _ = writeln!(s, "    \"n_samples\": {},", self.design.n_samples);
        if self.design.samples.is_empty() {
            s.push_str("    \"samples\": []\n");
        } else {
            s.push_str("    \"samples\": [\n");
            for (i, sm) in self.design.samples.iter().enumerate() {
                let comma = if i + 1 < self.design.samples.len() { "," } else { "" };
                let _ = writeln!(
                    s,
                    "      {{\"sample\": {}, \"group\": {}, \"psi_file\": {}}}{comma}",
                    json_escape_str(&sm.sample),
                    json_escape_str(&sm.group),
                    json_escape_str(&sm.psi_file)
                );
            }
            s.push_str("    ]\n");
        }
        s.push_str("  },\n");

        s.push_str("  \"files\": {\n");
        let _ = writeln!(s, "    \"diff\": {},", json_opt_str(&self.files.diff));
        let _ = writeln!(s, "    \"gene\": {},", json_opt_str(&self.files.gene));
        let _ = writeln!(s, "    \"dge\": {},", json_opt_str(&self.files.dge));
        let _ = writeln!(
            s,
            "    \"annotated\": {},",
            json_opt_str(&self.files.annotated)
        );
        let _ = writeln!(s, "    \"qc\": {},", json_opt_str(&self.files.qc));
        let _ = writeln!(s, "    \"apa\": {}", json_opt_str(&self.files.apa));
        s.push_str("  },\n");

        s.push_str("  \"modalities\": {\n");
        let _ = writeln!(s, "    \"splicing\": {},", self.modalities.splicing);
        let _ = writeln!(s, "    \"eb_posterior\": {},", self.modalities.eb_posterior);
        let _ = writeln!(s, "    \"gene_summary\": {},", self.modalities.gene_summary);
        let _ = writeln!(s, "    \"dge\": {},", self.modalities.dge);
        let _ = writeln!(s, "    \"annotated\": {},", self.modalities.annotated);
        let _ = writeln!(s, "    \"qc\": {},", self.modalities.qc);
        let _ = writeln!(s, "    \"apa\": {}", self.modalities.apa);
        s.push_str("  },\n");

        s.push_str("  \"summary\": {\n");
        let _ = writeln!(s, "    \"events_tested\": {},", self.summary.events_tested);
        let _ = writeln!(s, "    \"events_fdr_05\": {},", self.summary.events_fdr_05);
        let _ = writeln!(
            s,
            "    \"genes_tested_dge\": {},",
            self.summary.genes_tested_dge
        );
        let _ = writeln!(
            s,
            "    \"genes_dge_fdr_05\": {},",
            self.summary.genes_dge_fdr_05
        );
        let _ = writeln!(
            s,
            "    \"genes_splicing_fdr_05\": {},",
            self.summary.genes_splicing_fdr_05
        );
        let _ = writeln!(s, "    \"events_nmd_inc\": {},", self.summary.events_nmd_inc);
        let _ = writeln!(s, "    \"events_nmd_exc\": {},", self.summary.events_nmd_exc);
        let _ = writeln!(s, "    \"apa_tested\": {},", self.summary.apa_tested);
        let _ = writeln!(s, "    \"apa_fdr_05\": {}", self.summary.apa_fdr_05);
        s.push_str("  }\n");
        s.push_str("}\n");
        s
    }

    /// Atomically write the manifest to `path` via a sibling temp file + rename.
    pub fn write_atomic(&self, path: &Path) -> Result<()> {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent).map_err(|source| LangurError::IoPath {
                    path: parent.to_path_buf(),
                    source,
                })?;
            }
        }
        use std::sync::atomic::{AtomicU64, Ordering};
        static TMP_SEQ: AtomicU64 = AtomicU64::new(0);
        let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let fname = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("manifest.json");
        let tmp_name = format!(".{fname}.tmp.{}.{seq}", std::process::id());
        let tmp_path = match path.parent() {
            Some(p) if !p.as_os_str().is_empty() => p.join(tmp_name),
            _ => PathBuf::from(tmp_name),
        };
        let payload = self.to_json_pretty();
        let write_res: std::io::Result<()> = (|| {
            let file = File::create(&tmp_path)?;
            let mut bw = BufWriter::new(file);
            bw.write_all(payload.as_bytes())?;
            bw.flush()?;
            Ok(())
        })();
        if let Err(source) = write_res {
            let _ = fs::remove_file(&tmp_path);
            return Err(LangurError::IoPath {
                path: tmp_path,
                source,
            });
        }
        fs::rename(&tmp_path, path).map_err(|source| {
            let _ = fs::remove_file(&tmp_path);
            LangurError::IoPath {
                path: path.to_path_buf(),
                source,
            }
        })?;
        Ok(())
    }

    /// Parse a `DeltaManifest` from disk (handles leading UTF-8 BOM cleanly).
    pub fn read(path: &Path) -> Result<Self> {
        let raw = fs::read_to_string(path).map_err(|source| LangurError::IoPath {
            path: path.to_path_buf(),
            source,
        })?;
        let text = raw.strip_prefix('\u{FEFF}').unwrap_or(&raw);
        Self::parse_json(text).map_err(|msg| {
            LangurError::InvalidParam(format!(
                "invalid manifest JSON '{}': {msg}",
                path.display()
            ))
        })
    }

    pub fn parse_json(text: &str) -> std::result::Result<Self, String> {
        let mut p = JsonParser::new(text);
        let root = p.parse_value()?;
        p.skip_ws();
        if p.pos < p.bytes.len() {
            return Err("trailing characters after JSON document".into());
        }
        let obj = root
            .as_object()
            .ok_or_else(|| "root JSON value must be an object".to_owned())?;

        let schema_version_u64 = obj
            .get("schema_version")
            .and_then(JsonVal::as_u64)
            .ok_or_else(|| "missing non-negative integer 'schema_version'".to_owned())?;
        let schema_version = u32::try_from(schema_version_u64).map_err(|_| {
            format!("schema_version {schema_version_u64} out of u32 range")
        })?;
        if schema_version != MANIFEST_SCHEMA_VERSION {
            return Err(format!(
                "unsupported manifest schema_version {schema_version} (expected {MANIFEST_SCHEMA_VERSION})"
            ));
        }
        let langur_version = obj
            .get("langur_version")
            .and_then(JsonVal::as_str)
            .unwrap_or("unknown")
            .to_owned();

        let dobj = obj
            .get("design")
            .and_then(JsonVal::as_object)
            .ok_or_else(|| "missing object 'design'".to_owned())?;
        let mut samples = Vec::new();
        if let Some(arr) = dobj.get("samples").and_then(JsonVal::as_array) {
            for item in arr {
                if let Some(so) = item.as_object() {
                    samples.push(ManifestSample {
                        sample: so
                            .get("sample")
                            .and_then(JsonVal::as_str)
                            .unwrap_or("")
                            .to_owned(),
                        group: so
                            .get("group")
                            .and_then(JsonVal::as_str)
                            .unwrap_or("")
                            .to_owned(),
                        psi_file: so
                            .get("psi_file")
                            .and_then(JsonVal::as_str)
                            .unwrap_or("")
                            .to_owned(),
                    });
                }
            }
        }
        let design = ManifestDesign {
            mode: dobj
                .get("mode")
                .and_then(JsonVal::as_str)
                .unwrap_or("two_group")
                .to_owned(),
            formula: dobj
                .get("formula")
                .and_then(JsonVal::as_opt_str)
                .map(str::to_owned),
            test_label: dobj
                .get("test_label")
                .and_then(JsonVal::as_str)
                .unwrap_or("")
                .to_owned(),
            is_omnibus: dobj
                .get("is_omnibus")
                .and_then(JsonVal::as_bool)
                .unwrap_or(false),
            n_samples: dobj
                .get("n_samples")
                .and_then(JsonVal::as_u64)
                .unwrap_or(samples.len() as u64) as usize,
            samples,
        };

        let fobj = obj
            .get("files")
            .and_then(JsonVal::as_object)
            .ok_or_else(|| "missing object 'files'".to_owned())?;
        let files = ManifestFiles {
            diff: fobj
                .get("diff")
                .and_then(JsonVal::as_opt_str)
                .map(str::to_owned),
            gene: fobj
                .get("gene")
                .and_then(JsonVal::as_opt_str)
                .map(str::to_owned),
            dge: fobj
                .get("dge")
                .and_then(JsonVal::as_opt_str)
                .map(str::to_owned),
            annotated: fobj
                .get("annotated")
                .and_then(JsonVal::as_opt_str)
                .map(str::to_owned),
            qc: fobj
                .get("qc")
                .and_then(JsonVal::as_opt_str)
                .map(str::to_owned),
            apa: fobj
                .get("apa")
                .and_then(JsonVal::as_opt_str)
                .map(str::to_owned),
        };

        let mobj = obj
            .get("modalities")
            .and_then(JsonVal::as_object)
            .ok_or_else(|| "missing object 'modalities'".to_owned())?;
        let modalities = ManifestModalities {
            splicing: mobj
                .get("splicing")
                .and_then(JsonVal::as_bool)
                .unwrap_or(false),
            eb_posterior: mobj
                .get("eb_posterior")
                .and_then(JsonVal::as_bool)
                .unwrap_or(false),
            gene_summary: mobj
                .get("gene_summary")
                .and_then(JsonVal::as_bool)
                .unwrap_or(false),
            dge: mobj.get("dge").and_then(JsonVal::as_bool).unwrap_or(false),
            annotated: mobj
                .get("annotated")
                .and_then(JsonVal::as_bool)
                .unwrap_or(false),
            qc: mobj.get("qc").and_then(JsonVal::as_bool).unwrap_or(false),
            apa: mobj.get("apa").and_then(JsonVal::as_bool).unwrap_or(false),
        };

        let sobj = obj
            .get("summary")
            .and_then(JsonVal::as_object)
            .ok_or_else(|| "missing object 'summary'".to_owned())?;
        let summary = ManifestSummary {
            events_tested: sobj
                .get("events_tested")
                .and_then(JsonVal::as_u64)
                .unwrap_or(0) as usize,
            events_fdr_05: sobj
                .get("events_fdr_05")
                .and_then(JsonVal::as_u64)
                .unwrap_or(0) as usize,
            genes_tested_dge: sobj
                .get("genes_tested_dge")
                .and_then(JsonVal::as_u64)
                .unwrap_or(0) as usize,
            genes_dge_fdr_05: sobj
                .get("genes_dge_fdr_05")
                .and_then(JsonVal::as_u64)
                .unwrap_or(0) as usize,
            genes_splicing_fdr_05: sobj
                .get("genes_splicing_fdr_05")
                .and_then(JsonVal::as_u64)
                .unwrap_or(0) as usize,
            events_nmd_inc: sobj
                .get("events_nmd_inc")
                .and_then(JsonVal::as_u64)
                .unwrap_or(0) as usize,
            events_nmd_exc: sobj
                .get("events_nmd_exc")
                .and_then(JsonVal::as_u64)
                .unwrap_or(0) as usize,
            apa_tested: sobj
                .get("apa_tested")
                .and_then(JsonVal::as_u64)
                .unwrap_or(0) as usize,
            apa_fdr_05: sobj
                .get("apa_fdr_05")
                .and_then(JsonVal::as_u64)
                .unwrap_or(0) as usize,
        };

        Ok(DeltaManifest {
            schema_version,
            langur_version,
            design,
            files,
            modalities,
            summary,
        })
    }
}

// ---------------------------------------------------------------------------
// Minimal RFC 8259 JSON parser (zero external crate dependencies)
// ---------------------------------------------------------------------------

const MAX_JSON_DEPTH: usize = 64;

enum JsonVal {
    Null,
    Bool(bool),
    UInt(u64),
    Float,
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
}

impl JsonVal {
    fn as_object(&self) -> Option<&BTreeMap<String, JsonVal>> {
        match self {
            JsonVal::Obj(m) => Some(m),
            _ => None,
        }
    }
    fn as_array(&self) -> Option<&[JsonVal]> {
        match self {
            JsonVal::Arr(v) => Some(v),
            _ => None,
        }
    }
    fn as_str(&self) -> Option<&str> {
        match self {
            JsonVal::Str(s) => Some(s),
            _ => None,
        }
    }
    fn as_opt_str(&self) -> Option<&str> {
        match self {
            JsonVal::Str(s) => Some(s),
            JsonVal::Null => None,
            _ => None,
        }
    }
    fn as_bool(&self) -> Option<bool> {
        match self {
            JsonVal::Bool(b) => Some(*b),
            _ => None,
        }
    }
    fn as_u64(&self) -> Option<u64> {
        match self {
            JsonVal::UInt(n) => Some(*n),
            JsonVal::Float => None,
            _ => None,
        }
    }
}

struct JsonParser<'a> {
    s: &'a str,
    bytes: &'a [u8],
    pos: usize,
    depth: usize,
}

impl<'a> JsonParser<'a> {
    fn new(s: &'a str) -> Self {
        Self {
            s,
            bytes: s.as_bytes(),
            pos: 0,
            depth: 0,
        }
    }

    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len()
            && matches!(self.bytes[self.pos], b' ' | b'\t' | b'\r' | b'\n')
        {
            self.pos += 1;
        }
    }

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.pos).copied()
    }

    fn parse_value(&mut self) -> std::result::Result<JsonVal, String> {
        self.skip_ws();
        match self.peek() {
            Some(b'{') => self.parse_object(),
            Some(b'[') => self.parse_array(),
            Some(b'"') => self.parse_string().map(JsonVal::Str),
            Some(b't') => {
                if self.s[self.pos..].starts_with("true") {
                    self.pos += 4;
                    Ok(JsonVal::Bool(true))
                } else {
                    Err(format!("unexpected token at byte {}", self.pos))
                }
            }
            Some(b'f') => {
                if self.s[self.pos..].starts_with("false") {
                    self.pos += 5;
                    Ok(JsonVal::Bool(false))
                } else {
                    Err(format!("unexpected token at byte {}", self.pos))
                }
            }
            Some(b'n') => {
                if self.s[self.pos..].starts_with("null") {
                    self.pos += 4;
                    Ok(JsonVal::Null)
                } else {
                    Err(format!("unexpected token at byte {}", self.pos))
                }
            }
            Some(b'0'..=b'9' | b'-') => self.parse_number(),
            Some(c) => Err(format!("unexpected byte '{}' at {}", c as char, self.pos)),
            None => Err("unexpected EOF in JSON".into()),
        }
    }

    fn parse_object(&mut self) -> std::result::Result<JsonVal, String> {
        if self.depth >= MAX_JSON_DEPTH {
            return Err(format!("JSON nesting depth exceeded {MAX_JSON_DEPTH}"));
        }
        self.depth += 1;
        self.pos += 1; // '{'
        let mut map = BTreeMap::new();
        self.skip_ws();
        if self.peek() == Some(b'}') {
            self.pos += 1;
            self.depth -= 1;
            return Ok(JsonVal::Obj(map));
        }
        loop {
            self.skip_ws();
            if self.peek() != Some(b'"') {
                return Err(format!("expected string key at byte {}", self.pos));
            }
            let key = self.parse_string()?;
            self.skip_ws();
            if self.peek() != Some(b':') {
                return Err(format!("expected ':' at byte {}", self.pos));
            }
            self.pos += 1;
            let val = self.parse_value()?;
            map.insert(key, val);
            self.skip_ws();
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b'}') => {
                    self.pos += 1;
                    self.depth -= 1;
                    return Ok(JsonVal::Obj(map));
                }
                _ => return Err(format!("expected ',' or '}}' at byte {}", self.pos)),
            }
        }
    }

    fn parse_array(&mut self) -> std::result::Result<JsonVal, String> {
        if self.depth >= MAX_JSON_DEPTH {
            return Err(format!("JSON nesting depth exceeded {MAX_JSON_DEPTH}"));
        }
        self.depth += 1;
        self.pos += 1; // '['
        let mut arr = Vec::new();
        self.skip_ws();
        if self.peek() == Some(b']') {
            self.pos += 1;
            self.depth -= 1;
            return Ok(JsonVal::Arr(arr));
        }
        loop {
            let val = self.parse_value()?;
            arr.push(val);
            self.skip_ws();
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b']') => {
                    self.pos += 1;
                    self.depth -= 1;
                    return Ok(JsonVal::Arr(arr));
                }
                _ => return Err(format!("expected ',' or ']' at byte {}", self.pos)),
            }
        }
    }

    fn parse_string(&mut self) -> std::result::Result<String, String> {
        self.pos += 1; // '"'
        let mut out = String::new();
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            if b == b'"' {
                self.pos += 1;
                return Ok(out);
            }
            if b == b'\\' {
                self.pos += 1;
                if self.pos >= self.bytes.len() {
                    return Err("unterminated escape sequence".into());
                }
                let esc = self.bytes[self.pos];
                self.pos += 1;
                match esc {
                    b'"' => out.push('"'),
                    b'\\' => out.push('\\'),
                    b'/' => out.push('/'),
                    b'b' => out.push('\u{08}'),
                    b'f' => out.push('\u{0C}'),
                    b'n' => out.push('\n'),
                    b'r' => out.push('\r'),
                    b't' => out.push('\t'),
                    b'u' => {
                        let code = self.parse_hex4()?;
                        if (0xD800..=0xDBFF).contains(&code) {
                            let saved_pos = self.pos;
                            if self.bytes.get(self.pos..self.pos + 2) == Some(b"\\u") {
                                self.pos += 2;
                                let low = self.parse_hex4()?;
                                if (0xDC00..=0xDFFF).contains(&low) {
                                    let cp = 0x10000
                                        + (((code as u32 - 0xD800) << 10)
                                            | (low as u32 - 0xDC00));
                                    if let Some(ch) = char::from_u32(cp) {
                                        out.push(ch);
                                    }
                                } else {
                                    // Unpaired high surrogate: emit replacement char and rewind so
                                    // the next `\uXXXX` escape is parsed normally instead of dropped.
                                    out.push(char::REPLACEMENT_CHARACTER);
                                    self.pos = saved_pos;
                                }
                            } else {
                                out.push(char::REPLACEMENT_CHARACTER);
                            }
                        } else if (0xDC00..=0xDFFF).contains(&code) {
                            out.push(char::REPLACEMENT_CHARACTER);
                        } else if let Some(ch) = char::from_u32(code as u32) {
                            out.push(ch);
                        }
                    }
                    other => {
                        return Err(format!(
                            "invalid JSON escape '\\{}' at byte {}",
                            other as char, self.pos
                        ));
                    }
                }
            } else if b < 0x20 {
                return Err(format!(
                    "unescaped control character 0x{b:02X} in JSON string at byte {}",
                    self.pos
                ));
            } else {
                let ch = self.s[self.pos..]
                    .chars()
                    .next()
                    .ok_or_else(|| "invalid UTF-8 in JSON string".to_owned())?;
                out.push(ch);
                self.pos += ch.len_utf8();
            }
        }
        Err("unterminated JSON string".into())
    }

    fn parse_hex4(&mut self) -> std::result::Result<u16, String> {
        if self.pos + 4 > self.bytes.len() {
            return Err("truncated \\uXXXX escape".into());
        }
        let raw = &self.bytes[self.pos..self.pos + 4];
        if !raw.iter().all(u8::is_ascii_hexdigit) {
            return Err(format!("invalid hex escape at byte {}", self.pos));
        }
        let hex = &self.s[self.pos..self.pos + 4];
        self.pos += 4;
        u16::from_str_radix(hex, 16).map_err(|_| format!("invalid hex escape '{hex}'"))
    }

    fn parse_number(&mut self) -> std::result::Result<JsonVal, String> {
        let start = self.pos;
        if self.peek() == Some(b'-') {
            self.pos += 1;
        }
        while let Some(b) = self.peek() {
            if b.is_ascii_digit() || matches!(b, b'.' | b'e' | b'E' | b'+' | b'-') {
                self.pos += 1;
            } else {
                break;
            }
        }
        let tok = &self.s[start..self.pos];
        if tok.bytes().all(|b| b.is_ascii_digit()) && !tok.is_empty() {
            tok.parse::<u64>()
                .map(JsonVal::UInt)
                .map_err(|_| format!("integer overflow in JSON number '{tok}'"))
        } else if let Ok(f) = tok.parse::<f64>() {
            if f.is_finite() {
                Ok(JsonVal::Float)
            } else {
                Err(format!("non-finite JSON number '{tok}'"))
            }
        } else {
            Err(format!("invalid JSON number '{tok}'"))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_manifest_roundtrip_escaping_and_relative_paths() {
        let m = DeltaManifest {
            schema_version: MANIFEST_SCHEMA_VERSION,
            langur_version: "1.4.0".into(),
            design: ManifestDesign {
                mode: "glm".into(),
                formula: Some("~ batch + \"quoted\"\\condition".into()),
                test_label: "condition:KD_vs_Ctrl".into(),
                is_omnibus: false,
                n_samples: 2,
                samples: vec![
                    ManifestSample {
                        sample: "KD_1".into(),
                        group: "KD".into(),
                        psi_file: "samples/kd1.psi.gz".into(),
                    },
                    ManifestSample {
                        sample: "Ctrl_1".into(),
                        group: "Ctrl".into(),
                        psi_file: "samples/ctrl1.psi.gz".into(),
                    },
                ],
            },
            files: ManifestFiles {
                diff: Some("out.diff.gz".into()),
                gene: Some("out.gene.diff.gz".into()),
                dge: Some("out.dge.diff.gz".into()),
                annotated: None,
                qc: Some("../qc/cohort_qc.tsv".into()),
                apa: None,
            },
            modalities: ManifestModalities {
                splicing: true,
                eb_posterior: true,
                gene_summary: true,
                dge: true,
                annotated: false,
                qc: true,
                apa: false,
            },
            summary: ManifestSummary {
                events_tested: 100,
                events_fdr_05: 12,
                genes_tested_dge: 50,
                genes_dge_fdr_05: 5,
                genes_splicing_fdr_05: 8,
                events_nmd_inc: 0,
                events_nmd_exc: 0,
                apa_tested: 30,
                apa_fdr_05: 4,
            },
        };
        let j1 = m.to_json_pretty();
        let j2 = m.to_json_pretty();
        assert_eq!(j1, j2, "manifest JSON serialization must be strictly deterministic");
        let parsed = DeltaManifest::parse_json(&j1).unwrap();
        assert_eq!(parsed, m);

        assert_eq!(
            relative_path_string(Path::new("/a/b/out"), Path::new("/a/b/out/res.diff.gz")),
            "res.diff.gz"
        );
        assert_eq!(
            relative_path_string(Path::new("/a/b/out"), Path::new("/a/qc/cohort_qc.tsv")),
            "../../qc/cohort_qc.tsv"
        );
        // Relative base_dir with unmatched leading `..` must not emit bogus path
        assert_eq!(
            relative_path_string(Path::new("../a"), Path::new("b/out.diff.gz")),
            "b/out.diff.gz"
        );

        // Critical #1 regression: non-ASCII UTF-8 inside \uXXXX must return Err (never panic!)
        assert!(DeltaManifest::parse_json(r#"{"schema_version":1,"langur_version":"\u123é"}"#).is_err());
        // Illegal `+` inside \uXXXX must be rejected
        assert!(DeltaManifest::parse_json(r#"{"schema_version":1,"langur_version":"\u+041"}"#).is_err());
        // Float, negative, and overflowing u32 schema_version must be rejected
        assert!(DeltaManifest::parse_json(r#"{"schema_version":1.9,"design":{},"files":{},"modalities":{},"summary":{}}"#).is_err());
        assert!(DeltaManifest::parse_json(r#"{"schema_version":-5,"design":{},"files":{},"modalities":{},"summary":{}}"#).is_err());
        assert!(DeltaManifest::parse_json(r#"{"schema_version":4294967297,"design":{},"files":{},"modalities":{},"summary":{}}"#).is_err());
        // Excessive nesting depth must return Err cleanly (never stack-overflow)
        let deep = format!("{}{}", "[".repeat(100), "]".repeat(100));
        assert!(DeltaManifest::parse_json(&deep).is_err());
        // Unpaired high surrogate followed by valid \u0041 ('A') must preserve 'A'
        let sur_json = j1.replace("1.4.0", r"\uD800\u0041");
        let parsed_sur = DeltaManifest::parse_json(&sur_json).unwrap();
        assert_eq!(parsed_sur.langur_version, "\u{FFFD}A");
        // Raw unescaped control byte (< 0x20) inside JSON string must be rejected (RFC 8259 §7)
        assert!(DeltaManifest::parse_json("{\"schema_version\":1,\"langur_version\":\"bad\nstr\"}").is_err());
    }
}
