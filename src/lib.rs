use anyhow::{bail, Context, Result};
use rust_htslib::bam::index;
use rust_htslib::bam::record::{Aux, Cigar};
use rust_htslib::bam::{self, Read};
use serde::{Deserialize, Serialize};
use sled;
use std::collections::HashMap;
use std::collections::HashSet;
use std::ffi::OsStr;
use std::path::{Path, PathBuf};

// ── internal serialization types ─────────────────────────────────────────────

#[derive(Serialize, Deserialize, Debug)]
struct TagData {
    tags: HashMap<[u8; 2], SerializableAux>,
    /// SEQ length of the source record, used to validate base-modification tags.
    seq_len: u32,
}

/// Base-modification tags, whose MM positions are counted along SEQ. They are
/// only valid on a record whose SEQ has the same length as the source's
/// (`Mm`/`Ml` are the legacy names htslib still accepts).
const MOD_TAGS: [[u8; 2]; 5] = [*b"MM", *b"ML", *b"MN", *b"Mm", *b"Ml"];

/// How many length mismatches are logged individually before only counting.
const MAX_LENGTH_MISMATCH_WARNINGS: u64 = 5;

#[derive(Serialize, Deserialize, Debug, Clone)]
enum SerializableAux {
    String(String),
    Char(u8),
    I8(i8),
    U8(u8),
    I16(i16),
    U16(u16),
    I32(i32),
    U32(u32),
    Float(f32),
    Double(f64),
    ArrayU8(Vec<u8>),
    ArrayU16(Vec<u16>),
    ArrayU32(Vec<u32>),
    ArrayI8(Vec<i8>),
    ArrayI16(Vec<i16>),
    ArrayI32(Vec<i32>),
    ArrayFloat(Vec<f32>),
    HexByteArray(Vec<u8>),
}

// ── public API types ──────────────────────────────────────────────────────────

#[derive(clap::ValueEnum, Clone, Debug)]
pub enum IndexFormat {
    Bai,
    Csi,
}

#[derive(clap::ValueEnum, Clone, Debug)]
pub enum ConflictMode {
    /// Keep the existing tag on the aligned record; skip the source value
    Skip,
    /// Replace the existing tag with the source value
    Overwrite,
    /// Abort with an error on the first conflict
    Error,
}

#[derive(clap::ValueEnum, Clone, Debug)]
pub enum LengthMismatchMode {
    /// Drop the base-modification tags (MM/ML/MN) for that read; transfer the rest
    Skip,
    /// Abort with an error on the first mismatch
    Error,
}

/// Counts reported after a completed tag-transfer run. For a completed run the
/// three outcome buckets partition `total_aligned` (every alignment: primary,
/// secondary and supplementary) exactly:
/// `reads_tagged + reads_unmatched + reads_matched_no_new_tags == total_aligned`.
/// `tags_skipped_conflict`, `reads_secondary_supplementary` and the
/// length-mismatch counters are extra detail, not buckets of their own.
#[derive(Debug)]
pub struct TransferStats {
    pub total_aligned: u64,
    /// Alignments that received at least one new tag.
    pub reads_tagged: u64,
    /// Alignments with no matching source record in the DB.
    pub reads_unmatched: u64,
    /// Individual tags skipped because they already existed (`--on-conflict=skip`).
    pub tags_skipped_conflict: u64,
    /// Alignments matched in the DB but which received no new tag (every
    /// candidate tag already existed, or was dropped for a length mismatch).
    pub reads_matched_no_new_tags: u64,
    /// Secondary/supplementary alignments processed (already counted in the
    /// buckets above; they are tagged like primary alignments).
    pub reads_secondary_supplementary: u64,
    /// Primary alignments whose base-modification tags were dropped because the
    /// aligned SEQ length differs from the source's (or the source's MN does).
    /// `--on-length-mismatch=error` applies to these only.
    pub reads_length_mismatch: u64,
    /// Subset of `reads_length_mismatch` fully explained by hard clipping.
    pub reads_length_mismatch_hard_clipped: u64,
    /// Secondary/supplementary alignments whose base-modification tags were
    /// dropped for the same reason (a hard-clipped supplementary, or a secondary
    /// with SEQ `*`). Never an error: their other tags are still transferred.
    pub secondary_supplementary_mod_tags_dropped: u64,
}

// ── public functions ──────────────────────────────────────────────────────────

/// Fail if `output` is the same file as any of `inputs`. Opening the writer
/// truncates the output, so writing over an input destroys it — mid-read for the
/// aligned file, which yields a silently truncated result. Compares the files
/// themselves, not path strings, so aliases (`..`, symlinks, hard links) are caught.
pub fn ensure_output_distinct(output: &Path, inputs: &[&Path]) -> Result<()> {
    for input in inputs {
        if same_file(output, input)? {
            bail!(
                "Output '{}' is the same file as input '{}'; choose a different output path",
                output.display(),
                input.display()
            );
        }
    }
    Ok(())
}

/// Read all source BAMs and store the requested tags in a Sled database keyed
/// by read name.
pub fn collect_tags(
    source_bams: &[PathBuf],
    db_path: &Path,
    threads: usize,
    tags_to_collect: &[String],
    cache_mb: usize,
    reference: Option<&Path>,
) -> Result<()> {
    let db = sled::Config::default()
        .path(db_path)
        .cache_capacity((cache_mb * 1024 * 1024) as u64)
        .flush_every_ms(None)
        .mode(sled::Mode::HighThroughput)
        .open()
        .with_context(|| format!("opening Sled DB at '{}'", db_path.display()))?;

    let tag_bytes: Vec<[u8; 2]> = tags_to_collect
        .iter()
        .filter(|t| t.len() == 2)
        .map(|t| {
            let b = t.as_bytes();
            [b[0], b[1]]
        })
        .collect();

    let tags_set: HashSet<[u8; 2]> = tag_bytes.iter().copied().collect();

    let batch_size = 10_000;
    let use_direct_access = tag_bytes.len() <= 3;

    for path in source_bams {
        let mut bam_reader = bam::Reader::from_path(path)
            .with_context(|| format!("opening source BAM '{}'", path.display()))?;
        bam_reader.set_threads(threads)?;
        if let Some(reference) = reference {
            bam_reader
                .set_reference(reference)
                .with_context(|| format!("setting reference for '{}'", path.display()))?;
        }

        let mut batch_data: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(batch_size);
        let mut total_reads: u64 = 0;

        // Allocate once outside the loop and reuse via .clear() to avoid O(n) allocations.
        let mut found_tags: HashMap<[u8; 2], SerializableAux> =
            HashMap::with_capacity(tag_bytes.len());

        for result in bam_reader.records() {
            let record = result
                .with_context(|| format!("reading record from '{}'", path.display()))?;
            total_reads += 1;

            // Only primary alignments hold the canonical full-length read; skip
            // secondary/supplementary so their clipped tags can't overwrite it.
            if record.is_secondary() || record.is_supplementary() {
                continue;
            }

            found_tags.clear();

            if use_direct_access {
                for tag_arr in &tag_bytes {
                    if let Ok(value) = record.aux(tag_arr) {
                        found_tags.insert(*tag_arr, convert_aux_to_serializable(value));
                    }
                }
            } else {
                for aux in record.aux_iter() {
                    if found_tags.len() == tag_bytes.len() {
                        break;
                    }
                    if let Ok((tag, value)) = aux {
                        if tag.len() == 2 {
                            let tag_arr: [u8; 2] = [tag[0], tag[1]];
                            if tags_set.contains(&tag_arr) {
                                found_tags.insert(tag_arr, convert_aux_to_serializable(value));
                            }
                        }
                    }
                }
            }

            if !found_tags.is_empty() {
                let tag_data = TagData {
                    tags: found_tags.clone(),
                    seq_len: record.seq_len() as u32,
                };
                let encoded =
                    postcard::to_allocvec(&tag_data).context("serializing tag data")?;
                batch_data.push((record_key(&record), encoded));

                if batch_data.len() >= batch_size {
                    let mut batch = sled::Batch::default();
                    for (key, value) in batch_data.drain(..) {
                        batch.insert(key, value);
                    }
                    db.apply_batch(batch).context("writing batch to Sled DB")?;
                }
            }

            if total_reads % 100_000 == 0 {
                log::info!("Collected {} reads from {}", total_reads, path.display());
            }
        }

        if !batch_data.is_empty() {
            let mut batch = sled::Batch::default();
            for (key, value) in batch_data {
                batch.insert(key, value);
            }
            db.apply_batch(batch).context("writing final batch to Sled DB")?;
        }

        log::info!(
            "Finished collecting from {}: {} reads processed",
            path.display(),
            total_reads
        );
    }

    db.flush().context("flushing Sled DB")?;
    Ok(())
}

/// Transfer tags from the Sled database to an aligned BAM/CRAM/SAM file,
/// writing results to `output`. Returns transfer statistics.
pub fn write_new_bam(
    db_path: &Path,
    threads: usize,
    aligned_bam: PathBuf,
    output: &PathBuf,
    no_index: bool,
    index_format: IndexFormat,
    on_conflict: ConflictMode,
    on_length_mismatch: LengthMismatchMode,
    cache_mb: usize,
    reference: Option<&Path>,
) -> Result<TransferStats> {
    ensure_output_distinct(output, &[&aligned_bam])?;

    let db = sled::Config::default()
        .path(db_path)
        .cache_capacity((cache_mb * 1024 * 1024) as u64)
        .flush_every_ms(None)
        .mode(sled::Mode::HighThroughput)
        .open()
        .with_context(|| format!("opening Sled DB at '{}'", db_path.display()))?;

    let mut reader = bam::Reader::from_path(&aligned_bam)
        .with_context(|| format!("opening aligned file '{}'", aligned_bam.display()))?;
    reader.set_threads(threads)?;
    if let Some(reference) = reference {
        reader.set_reference(reference).with_context(|| {
            format!("setting reference for '{}'", aligned_bam.display())
        })?;
    }
    let header = bam::Header::from_template(reader.header());

    let out_fmt = match output.extension().and_then(OsStr::to_str) {
        Some("cram") => bam::Format::Cram,
        Some("sam") => bam::Format::Sam,
        _ => bam::Format::Bam,
    };

    let mut writer = bam::Writer::from_path(output, &header, out_fmt)
        .with_context(|| format!("creating output file '{}'", output.display()))?;
    writer.set_threads(threads)?;
    if let Some(reference) = reference {
        writer.set_reference(reference).with_context(|| {
            format!("setting reference for output '{}'", output.display())
        })?;
    }

    let mut stats = TransferStats {
        total_aligned: 0,
        reads_tagged: 0,
        reads_unmatched: 0,
        tags_skipped_conflict: 0,
        reads_matched_no_new_tags: 0,
        reads_secondary_supplementary: 0,
        reads_length_mismatch: 0,
        reads_length_mismatch_hard_clipped: 0,
        secondary_supplementary_mod_tags_dropped: 0,
    };

    for result in reader.records() {
        let mut record = result.context("reading aligned record")?;
        stats.total_aligned += 1;

        // Secondary/supplementary alignments share the primary's QNAME and are
        // tagged the same way. Whether they keep the base-modification tags is
        // decided by the SEQ-length check below, not by their flags: a soft-clipped
        // supplementary (minimap2 -Y) carries the full SEQ, so MM/ML stay valid.
        let is_primary = !(record.is_secondary() || record.is_supplementary());
        if !is_primary {
            stats.reads_secondary_supplementary += 1;
        }

        if let Some(bytes) = db
            .get(record_key(&record))
            .context("looking up read name in Sled DB")?
        {
            let mut data: TagData =
                postcard::from_bytes(&bytes).context("deserializing tag data from Sled DB")?;

            // MM positions index into SEQ, so they are wrong on a record whose
            // SEQ was clipped or trimmed relative to the source. Never transfer
            // them there; other requested tags are unaffected.
            if data.tags.keys().any(|t| MOD_TAGS.contains(t)) {
                let aligned_len = record.seq_len();
                let source_len = data.seq_len as usize;
                let source_mn_ok = data
                    .tags
                    .get(b"MN")
                    .and_then(aux_as_i64)
                    .map_or(true, |mn| mn == source_len as i64);

                if aligned_len != source_len || !source_mn_ok {
                    if is_primary {
                        let hard_clipped: usize = record
                            .cigar()
                            .iter()
                            .map(|op| match op {
                                Cigar::HardClip(n) => *n as usize,
                                _ => 0,
                            })
                            .sum();
                        let explained_by_clipping = source_mn_ok
                            && hard_clipped > 0
                            && aligned_len + hard_clipped == source_len;

                        if let LengthMismatchMode::Error = on_length_mismatch {
                            bail!(
                                "Read '{}' has SEQ length {} ({} hard-clipped) but its source \
                                 base-modification tags were made for length {}{} \
                                 (use --on-length-mismatch=skip to drop them instead)",
                                String::from_utf8_lossy(record.qname()),
                                aligned_len,
                                hard_clipped,
                                source_len,
                                if source_mn_ok { "" } else { " and disagree with its MN tag" }
                            );
                        }

                        stats.reads_length_mismatch += 1;
                        if explained_by_clipping {
                            stats.reads_length_mismatch_hard_clipped += 1;
                        }
                        if stats.reads_length_mismatch <= MAX_LENGTH_MISMATCH_WARNINGS {
                            log::warn!(
                                "Dropping base-modification tags for read '{}': SEQ length {} \
                                 ({} hard-clipped) vs source length {}{}",
                                String::from_utf8_lossy(record.qname()),
                                aligned_len,
                                hard_clipped,
                                source_len,
                                if source_mn_ok { "" } else { " (source MN disagrees)" }
                            );
                            if stats.reads_length_mismatch == MAX_LENGTH_MISMATCH_WARNINGS {
                                log::warn!("Further length mismatches are only counted");
                            }
                        }
                    } else {
                        // Expected for a hard-clipped supplementary (minimap2
                        // without -Y) or a secondary with SEQ `*`; the primary
                        // carries the full read. Count it but never abort.
                        stats.secondary_supplementary_mod_tags_dropped += 1;
                        log::debug!(
                            "Dropping base-modification tags for secondary/supplementary \
                             alignment of '{}': SEQ length {} vs source length {}{}",
                            String::from_utf8_lossy(record.qname()),
                            aligned_len,
                            source_len,
                            if source_mn_ok { "" } else { " (source MN disagrees)" }
                        );
                    }
                    data.tags.retain(|t, _| !MOD_TAGS.contains(t));
                }
            }

            let mut got_tag = false;

            for (tag_array, tag_value) in data.tags {
                let already_exists = record.aux(&tag_array).is_ok();
                if already_exists {
                    match on_conflict {
                        ConflictMode::Skip => {
                            stats.tags_skipped_conflict += 1;
                            continue;
                        }
                        ConflictMode::Overwrite => {
                            let _ = record.remove_aux(&tag_array);
                        }
                        ConflictMode::Error => {
                            bail!(
                                "Tag '{}' already exists on read '{}' \
                                 (use --on-conflict=skip or --on-conflict=overwrite)",
                                std::str::from_utf8(&tag_array).unwrap_or("??"),
                                String::from_utf8_lossy(record.qname())
                            );
                        }
                    }
                }

                let push_result = match tag_value {
                    SerializableAux::String(s) => record.push_aux(&tag_array, Aux::String(&s)),
                    SerializableAux::Char(c) => record.push_aux(&tag_array, Aux::Char(c)),
                    SerializableAux::I8(v) => record.push_aux(&tag_array, Aux::I8(v)),
                    SerializableAux::U8(v) => record.push_aux(&tag_array, Aux::U8(v)),
                    SerializableAux::I16(v) => record.push_aux(&tag_array, Aux::I16(v)),
                    SerializableAux::U16(v) => record.push_aux(&tag_array, Aux::U16(v)),
                    SerializableAux::I32(v) => record.push_aux(&tag_array, Aux::I32(v)),
                    SerializableAux::U32(v) => record.push_aux(&tag_array, Aux::U32(v)),
                    SerializableAux::Float(v) => record.push_aux(&tag_array, Aux::Float(v)),
                    SerializableAux::Double(v) => record.push_aux(&tag_array, Aux::Double(v)),
                    SerializableAux::ArrayU8(v) => {
                        record.push_aux(&tag_array, Aux::ArrayU8(v.as_slice().into()))
                    }
                    SerializableAux::ArrayU16(v) => {
                        record.push_aux(&tag_array, Aux::ArrayU16(v.as_slice().into()))
                    }
                    SerializableAux::ArrayU32(v) => {
                        record.push_aux(&tag_array, Aux::ArrayU32(v.as_slice().into()))
                    }
                    SerializableAux::ArrayI8(v) => {
                        record.push_aux(&tag_array, Aux::ArrayI8(v.as_slice().into()))
                    }
                    SerializableAux::ArrayI16(v) => {
                        record.push_aux(&tag_array, Aux::ArrayI16(v.as_slice().into()))
                    }
                    SerializableAux::ArrayI32(v) => {
                        record.push_aux(&tag_array, Aux::ArrayI32(v.as_slice().into()))
                    }
                    SerializableAux::ArrayFloat(v) => {
                        record.push_aux(&tag_array, Aux::ArrayFloat(v.as_slice().into()))
                    }
                    SerializableAux::HexByteArray(v) => {
                        let hex_string =
                            v.iter().map(|b| format!("{:02X}", b)).collect::<String>();
                        record.push_aux(&tag_array, Aux::HexByteArray(&hex_string))
                    }
                };
                push_result.with_context(|| {
                    format!(
                        "pushing tag '{}'",
                        std::str::from_utf8(&tag_array).unwrap_or("??")
                    )
                })?;
                got_tag = true;
            }

            if got_tag {
                stats.reads_tagged += 1;
            } else {
                // Matched in the DB but every candidate tag already existed and
                // was skipped, so nothing new was applied.
                stats.reads_matched_no_new_tags += 1;
            }
        } else {
            stats.reads_unmatched += 1;
        }

        if stats.total_aligned % 100_000 == 0 {
            log::info!("Processed {} aligned records", stats.total_aligned);
        }

        writer
            .write(&record)
            .context("writing record to output file")?;
    }
    drop(writer);

    if !no_index {
        if matches!(out_fmt, bam::Format::Sam) {
            log::warn!("Skipping index build: SAM output cannot be indexed (use BAM/CRAM output, or pass --no-index to silence this)");
        } else {
            log::info!("Building index...");
            let idx_type = match index_format {
                IndexFormat::Bai => index::Type::Bai,
                IndexFormat::Csi => index::Type::Csi(14),
            };
            index::build(output, None, idx_type, threads as u32).context("building index")?;
        }
    }

    // The temporary Sled DB directory is owned and removed by the caller.
    Ok(stats)
}

// ── private helpers ───────────────────────────────────────────────────────────

/// Whether two paths refer to the same existing file. A path that does not exist
/// yet (the usual case for the output) cannot be another file.
fn same_file(a: &Path, b: &Path) -> Result<bool> {
    let (Ok(meta_a), Ok(meta_b)) = (std::fs::metadata(a), std::fs::metadata(b)) else {
        return Ok(false);
    };
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        Ok(meta_a.dev() == meta_b.dev() && meta_a.ino() == meta_b.ino())
    }
    #[cfg(not(unix))]
    {
        let _ = (meta_a, meta_b);
        let canon = |p: &Path| {
            std::fs::canonicalize(p).with_context(|| format!("resolving '{}'", p.display()))
        };
        Ok(canon(a)? == canon(b)?)
    }
}

/// One reserved byte identifying which mate of a template a record belongs to.
/// The two mates of a pair share a QNAME, so keying on the name alone collides
/// them. Valid SAM QNAMEs never contain bytes 0x00–0x03, so appending this suffix
/// keeps first/second-mate keys distinct and unambiguous.
fn mate_suffix(record: &bam::record::Record) -> u8 {
    match (record.is_first_in_template(), record.is_last_in_template()) {
        (false, false) => 0, // unpaired / single-end
        (true, false) => 1,  // first in pair
        (false, true) => 2,  // second in pair
        (true, true) => 3,   // both bits set (non-standard)
    }
}

/// Key-value store key for a record: its QNAME followed by the mate suffix.
fn record_key(record: &bam::record::Record) -> Vec<u8> {
    let qname = record.qname();
    let mut key = Vec::with_capacity(qname.len() + 1);
    key.extend_from_slice(qname);
    key.push(mate_suffix(record));
    key
}

/// The value of an integer-typed aux tag, or `None` for any other type.
fn aux_as_i64(value: &SerializableAux) -> Option<i64> {
    match *value {
        SerializableAux::I8(v) => Some(v.into()),
        SerializableAux::U8(v) => Some(v.into()),
        SerializableAux::I16(v) => Some(v.into()),
        SerializableAux::U16(v) => Some(v.into()),
        SerializableAux::I32(v) => Some(v.into()),
        SerializableAux::U32(v) => Some(v.into()),
        _ => None,
    }
}

fn convert_aux_to_serializable(value: Aux) -> SerializableAux {
    match value {
        Aux::String(s) => SerializableAux::String(s.to_owned()),
        Aux::Char(c) => SerializableAux::Char(c),
        Aux::I8(v) => SerializableAux::I8(v),
        Aux::U8(v) => SerializableAux::U8(v),
        Aux::I16(v) => SerializableAux::I16(v),
        Aux::U16(v) => SerializableAux::U16(v),
        Aux::I32(v) => SerializableAux::I32(v),
        Aux::U32(v) => SerializableAux::U32(v),
        Aux::Float(v) => SerializableAux::Float(v),
        Aux::Double(v) => SerializableAux::Double(v),
        Aux::ArrayU8(arr) => SerializableAux::ArrayU8(arr.iter().collect()),
        Aux::ArrayU16(arr) => SerializableAux::ArrayU16(arr.iter().collect()),
        Aux::ArrayU32(arr) => SerializableAux::ArrayU32(arr.iter().collect()),
        Aux::ArrayI8(arr) => SerializableAux::ArrayI8(arr.iter().collect()),
        Aux::ArrayI16(arr) => SerializableAux::ArrayI16(arr.iter().collect()),
        Aux::ArrayI32(arr) => SerializableAux::ArrayI32(arr.iter().collect()),
        Aux::ArrayFloat(arr) => SerializableAux::ArrayFloat(arr.iter().collect()),
        Aux::HexByteArray(s) => {
            let bytes: Vec<u8> = (0..s.len())
                .step_by(2)
                .filter_map(|i| u8::from_str_radix(&s[i..i + 2], 16).ok())
                .collect();
            SerializableAux::HexByteArray(bytes)
        }
    }
}
