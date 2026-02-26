//! WASM tests for deacon

#![cfg(target_arch = "wasm32")]

use deacon::wasm::*;
use wasm_bindgen::prelude::*;
use wasm_bindgen_test::*;

wasm_bindgen_test_configure!(run_in_browser);

#[wasm_bindgen_test]
pub fn test_version() {
    assert_eq!(&version(), env!("CARGO_PKG_VERSION"));
}

#[wasm_bindgen_test]
pub fn test_is_browser() {
    assert!(is_browser());
}

#[wasm_bindgen_test]
pub fn test_filter_config_creation() {
    let config = WasmFilterConfig::new(vec![], 2, 0.01, 0, false);
    // Just test that it was created without panicking
    let _ = config;
}

#[wasm_bindgen_test]
pub fn test_empty_filtering() {
    let config = WasmFilterConfig::new(vec![], 2, 0.01, 0, false);
    let result = filter_sequences(&config, "[]".to_string());
    assert!(result.is_ok());
    let parsed: serde_json::Value = serde_json::from_str(&result.unwrap()).unwrap();
    assert!(parsed["filtered_sequences"].as_array().unwrap().is_empty());
    assert!(parsed["removed_sequences"].as_array().unwrap().is_empty());
}

#[wasm_bindgen_test]
pub fn test_empty_index_search_mode() {
    // Empty index in search mode: nothing matches, so nothing is kept
    let config = WasmFilterConfig::new(vec![], 2, 0.01, 0, false);
    let seqs = r#"[{"name":"seq1","sequence":"ACGTACGT","quality":null}]"#;
    let result = filter_sequences(&config, seqs.to_string()).unwrap();
    let parsed: serde_json::Value = serde_json::from_str(&result).unwrap();
    assert_eq!(parsed["filtered_sequences"].as_array().unwrap().len(), 0);
    assert_eq!(parsed["removed_sequences"].as_array().unwrap().len(), 1);
}

#[wasm_bindgen_test]
pub fn test_empty_index_deplete_mode() {
    // Empty index in deplete mode: nothing to deplete, so everything is kept
    let config = WasmFilterConfig::new(vec![], 2, 0.01, 0, true);
    let seqs = r#"[{"name":"seq1","sequence":"ACGTACGT","quality":null}]"#;
    let result = filter_sequences(&config, seqs.to_string()).unwrap();
    let parsed: serde_json::Value = serde_json::from_str(&result).unwrap();
    assert_eq!(parsed["filtered_sequences"].as_array().unwrap().len(), 1);
}

#[wasm_bindgen_test]
pub fn test_sequence_filtering_structure() {
    let config = WasmFilterConfig::new(vec![], 2, 0.01, 0, false);
    let seqs = r#"[
        {"name":"seq1","sequence":"ACGTACGT","quality":null},
        {"name":"seq2","sequence":"TTTTAAAA","quality":"IIIIIIII"},
        {"name":"seq3","sequence":"GCGCGCGC","quality":null}
    ]"#;
    let result = filter_sequences(&config, seqs.to_string());
    assert!(result.is_ok());
    let parsed: serde_json::Value = serde_json::from_str(&result.unwrap()).unwrap();
    assert!(parsed.get("filtered_sequences").is_some());
    assert!(parsed.get("removed_sequences").is_some());
}

#[wasm_bindgen_test]
pub fn test_version_constancy() {
    let v = version();
    assert!(!v.is_empty());
    assert!(
        v.chars().all(|c| c.is_ascii_digit() || c == '.') || v.contains('-'),
        "Version should be in semantic version format"
    );
}

#[wasm_bindgen_test]
pub fn test_large_sequence() {
    // Test that we can handle a large sequence without panicking
    let large_seq = "A".repeat(10000);
    let seqs = format!(
        r#"[{{"name":"large","sequence":"{}","quality":null}}]"#,
        large_seq
    );
    let config = WasmFilterConfig::new(vec![], 2, 0.01, 0, true);
    let result = filter_sequences(&config, seqs);
    assert!(result.is_ok());
}
