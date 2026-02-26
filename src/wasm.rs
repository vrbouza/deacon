use console_error_panic_hook::set_once as set_panic_hook;
use wasm_bindgen::prelude::*;

/// Initialize panic hook for better error messages in browser console
#[wasm_bindgen(start)]
pub fn init() {
    set_panic_hook();
}

/// WASM-compatible sequence data structure (JSON-in/JSON-out API)
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct FxSequenceData {
    pub name: String,
    pub sequence: String,        // ASCII DNA string
    pub quality: Option<String>, // Optional quality string
}

/// Result of filtering operation (JSON-in/JSON-out API)
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct FilterResult {
    pub filtered_sequences: Vec<FxSequenceData>,
    pub removed_sequences: Vec<FxSequenceData>,
}

/// Configuration for WASM filtering (held on the WASM heap between calls)
#[wasm_bindgen]
pub struct WasmFilterConfig {
    minimizers: Vec<u8>, // Serialized minimizer index bytes
    abs_threshold: usize,
    rel_threshold: f64,
    prefix_length: usize,
    deplete: bool,
}

#[wasm_bindgen]
impl WasmFilterConfig {
    /// Create a new WASM filter configuration
    #[wasm_bindgen(constructor)]
    pub fn new(
        minimizers: Vec<u8>,
        abs_threshold: usize,
        rel_threshold: f64,
        prefix_length: usize,
        deplete: bool,
    ) -> Self {
        Self {
            minimizers,
            abs_threshold,
            rel_threshold,
            prefix_length,
            deplete,
        }
    }
}

/// Local header struct for decoding the index binary format
/// (mirrors IndexHeader in index.rs without importing the native-only module)
#[derive(serde::Serialize, serde::Deserialize)]
struct WasmIndexHeader {
    format_version: u8,
    kmer_length: u8,
    window_size: u8,
}

/// Load minimizers from serialized index bytes.
/// Replicates the binary format from index.rs using std::io::Cursor + bincode.
fn load_minimizers_from_bytes(
    bytes: &[u8],
) -> Result<(crate::MinimizerSet, u8, u8), String> {
    use bincode::serde::decode_from_std_read;
    use std::io::Cursor;

    if bytes.is_empty() {
        return Err("Empty minimizer index".to_string());
    }

    let mut cursor = Cursor::new(bytes);
    let config = bincode::config::standard().with_fixed_int_encoding();

    let header: WasmIndexHeader = decode_from_std_read(&mut cursor, config)
        .map_err(|e| format!("Failed to decode header: {}", e))?;

    const INDEX_FORMAT_VERSION: u8 = 3;
    if header.format_version != INDEX_FORMAT_VERSION {
        return Err(format!("Unsupported index version: {}", header.format_version));
    }

    let count: usize = decode_from_std_read(&mut cursor, config)
        .map_err(|e| format!("Failed to decode count: {}", e))?;

    let k = header.kmer_length as usize;
    let bytes_per_minimizer = k.div_ceil(4);
    let remaining = &bytes[cursor.position() as usize..];

    let minimizers = if header.kmer_length <= 32 {
        let mut set = crate::RapidHashSet::<u64>::with_capacity_and_hasher(
            count,
            crate::FixedRapidHasher,
        );
        for i in 0..count {
            let start = i * bytes_per_minimizer;
            let end = start + bytes_per_minimizer;
            if end > remaining.len() {
                return Err(format!("Index truncated at minimizer {}", i));
            }
            let mut buf = [0u8; 8];
            buf[..bytes_per_minimizer].copy_from_slice(&remaining[start..end]);
            set.insert(u64::from_le_bytes(buf));
        }
        crate::MinimizerSet::U64(set)
    } else {
        let mut set = crate::RapidHashSet::<u128>::with_capacity_and_hasher(
            count,
            crate::FixedRapidHasher,
        );
        for i in 0..count {
            let start = i * bytes_per_minimizer;
            let end = start + bytes_per_minimizer;
            if end > remaining.len() {
                return Err(format!("Index truncated at minimizer {}", i));
            }
            let mut buf = [0u8; 16];
            buf[..bytes_per_minimizer].copy_from_slice(&remaining[start..end]);
            set.insert(u128::from_le_bytes(buf));
        }
        crate::MinimizerSet::U128(set)
    };

    Ok((minimizers, header.kmer_length, header.window_size))
}

// ---------------------------------------------------------------------------
// Scalar NtHash<true,1> canonical minimizer implementation
//
// The index is built natively using simd_minimizers::seq_hash::NtHasher<true, 1>.
// This scalar implementation produces identical minimizer VALUES so WASM can
// correctly look up sequences against natively-built indexes.
// ---------------------------------------------------------------------------

/// NtHash seeds for NtHasher<true, 1> (from the original NtHash paper)
const NH_A: u64 = 0x3c8bfbb395c60474;
const NH_C: u64 = 0x3193c18562a02b4c;
const NH_G: u64 = 0xd9c3b53c5be20742;
const NH_T: u64 = 0x3f9ee68bf12a5b23;

fn base_to_2bit(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

fn base_to_fwd_seed(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(NH_A),
        b'C' | b'c' => Some(NH_C),
        b'G' | b'g' => Some(NH_G),
        b'T' | b't' => Some(NH_T),
        _ => None,
    }
}

fn base_to_rc_seed(b: u8) -> Option<u64> {
    // RC seed: complement base then use fwd seed (A<->T, C<->G)
    match b {
        b'A' | b'a' => Some(NH_T),
        b'C' | b'c' => Some(NH_G),
        b'G' | b'g' => Some(NH_C),
        b'T' | b't' => Some(NH_A),
        _ => None,
    }
}

/// Compute the NtHash<true,1> of a k-mer for window ordering.
/// Returns None if k-mer contains ambiguous bases.
fn kmer_nthash(kmer: &[u8]) -> Option<u64> {
    let k = kmer.len();
    let (mut h_fwd, mut h_rc) = (0u64, 0u64);
    for (i, &b) in kmer.iter().enumerate() {
        h_fwd ^= base_to_fwd_seed(b)?.rotate_left((k - 1 - i) as u32 & 63);
        h_rc ^= base_to_rc_seed(b)?.rotate_left(i as u32 & 63);
    }
    Some(h_fwd.min(h_rc))
}

/// Compute canonical 2-bit packed value for a k-mer (u64, k <= 32).
/// Returns None if k-mer contains ambiguous bases.
fn kmer_canonical_u64(kmer: &[u8]) -> Option<u64> {
    let k = kmer.len();
    let mut fwd = 0u64;
    for (i, &b) in kmer.iter().enumerate() {
        fwd |= base_to_2bit(b)? << (2 * i);
    }
    // RC: complement each pair (XOR 0b11) then reverse order of k pairs
    let mask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let comp = fwd ^ mask;
    let mut rc = 0u64;
    for i in 0..k {
        rc |= ((comp >> (2 * i)) & 3) << (2 * (k - 1 - i));
    }
    Some(fwd.min(rc))
}

/// Compute canonical 2-bit packed value for a k-mer (u128, k <= 64).
fn kmer_canonical_u128(kmer: &[u8]) -> Option<u128> {
    let k = kmer.len();
    let mut fwd = 0u128;
    for (i, &b) in kmer.iter().enumerate() {
        fwd |= (base_to_2bit(b)? as u128) << (2 * i);
    }
    let mask = if k == 64 { u128::MAX } else { (1u128 << (2 * k)) - 1 };
    let comp = fwd ^ mask;
    let mut rc = 0u128;
    for i in 0..k {
        rc |= ((comp >> (2 * i)) & 3) << (2 * (k - 1 - i));
    }
    Some(fwd.min(rc))
}

/// Compute canonical minimizers for a sequence (k <= 32, returns u64 values).
fn compute_minimizers_u64(seq: &[u8], k: usize, w: usize) -> Vec<u64> {
    let n = seq.len();
    if n < k + w - 1 {
        return vec![];
    }
    let mut result = Vec::new();
    let mut prev = u64::MAX;
    for ws in 0..=(n - (k + w - 1)) {
        let (mut min_hash, mut min_val) = (u64::MAX, u64::MAX);
        for j in 0..w {
            let p = ws + j;
            if let (Some(h), Some(v)) =
                (kmer_nthash(&seq[p..p + k]), kmer_canonical_u64(&seq[p..p + k]))
            {
                if h < min_hash {
                    min_hash = h;
                    min_val = v;
                }
            }
        }
        if min_val != u64::MAX && min_val != prev {
            result.push(min_val);
            prev = min_val;
        }
    }
    result
}

/// Compute canonical minimizers for a sequence (k > 32, returns u128 values).
fn compute_minimizers_u128(seq: &[u8], k: usize, w: usize) -> Vec<u128> {
    let n = seq.len();
    if n < k + w - 1 {
        return vec![];
    }
    let mut result = Vec::new();
    let mut prev = u128::MAX;
    for ws in 0..=(n - (k + w - 1)) {
        let (mut min_hash, mut min_val) = (u64::MAX, u128::MAX);
        for j in 0..w {
            let p = ws + j;
            if let (Some(h), Some(v)) =
                (kmer_nthash(&seq[p..p + k]), kmer_canonical_u128(&seq[p..p + k]))
            {
                if h < min_hash {
                    min_hash = h;
                    min_val = v;
                }
            }
        }
        if min_val != u128::MAX && min_val != prev {
            result.push(min_val);
            prev = min_val;
        }
    }
    result
}

/// Filter sequences using minimizer index.
/// Takes a JSON array of FxSequenceData and returns a JSON FilterResult.
#[wasm_bindgen]
pub fn filter_sequences(
    config: &WasmFilterConfig,
    sequences_json: String,
) -> Result<String, JsValue> {
    let sequences: Vec<FxSequenceData> = serde_json::from_str(&sequences_json)
        .map_err(|e| JsValue::from_str(&format!("Parse error: {}", e)))?;

    if sequences.is_empty() {
        let result = FilterResult {
            filtered_sequences: vec![],
            removed_sequences: vec![],
        };
        return serde_json::to_string(&result)
            .map_err(|e| JsValue::from_str(&format!("Serialize error: {}", e)));
    }

    if config.minimizers.is_empty() {
        // Empty index: deplete mode keeps all (nothing to deplete), search mode keeps none
        let (filtered_sequences, removed_sequences) = if config.deplete {
            (sequences, vec![])
        } else {
            (vec![], sequences)
        };
        let result = FilterResult {
            filtered_sequences,
            removed_sequences,
        };
        return serde_json::to_string(&result)
            .map_err(|e| JsValue::from_str(&format!("Serialize error: {}", e)));
    }

    let (minimizer_set, kmer_length, window_size) =
        load_minimizers_from_bytes(&config.minimizers)
            .map_err(|e| JsValue::from_str(&e))?;

    let k = kmer_length as usize;
    let w = window_size as usize;

    let mut filtered_sequences = Vec::new();
    let mut removed_sequences = Vec::new();

    for seq_data in sequences {
        let seq_bytes = seq_data.sequence.as_bytes();
        let seq_bytes = if config.prefix_length > 0 && seq_bytes.len() > config.prefix_length {
            &seq_bytes[..config.prefix_length]
        } else {
            seq_bytes
        };

        // Compute minimizers and count hits (scalar)
        let (num_minimizers, hit_count) = match &minimizer_set {
            crate::MinimizerSet::U64(set) => {
                let mins = compute_minimizers_u64(seq_bytes, k, w);
                let n = mins.len();
                let mut seen = crate::RapidHashSet::default();
                for m in &mins {
                    if set.contains(m) {
                        seen.insert(*m);
                    }
                }
                (n, seen.len())
            }
            crate::MinimizerSet::U128(set) => {
                let mins = compute_minimizers_u128(seq_bytes, k, w);
                let n = mins.len();
                let mut seen = crate::RapidHashSet::default();
                for m in &mins {
                    if set.contains(m) {
                        seen.insert(*m);
                    }
                }
                (n, seen.len())
            }
        };

        // Threshold: same formula as native filter.rs
        let rel_required = if num_minimizers == 0 {
            0
        } else {
            ((config.rel_threshold * num_minimizers as f64).round() as usize).max(1)
        };
        let required = config.abs_threshold.max(rel_required);

        let should_keep = if config.deplete {
            hit_count < required
        } else {
            hit_count >= required
        };

        if should_keep {
            filtered_sequences.push(seq_data);
        } else {
            removed_sequences.push(seq_data);
        }
    }

    let result = FilterResult {
        filtered_sequences,
        removed_sequences,
    };
    serde_json::to_string(&result)
        .map_err(|e| JsValue::from_str(&format!("Serialize error: {}", e)))
}

/// Get library version
#[wasm_bindgen]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

/// Check if current platform is browser
#[wasm_bindgen]
pub fn is_browser() -> bool {
    true
}
