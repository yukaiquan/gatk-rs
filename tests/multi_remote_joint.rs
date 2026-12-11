//! Independent Broad merged input is used only for this explicit synthetic oracle test.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod workflow;
#[test]
#[ignore = "requires actual synthetic Broad merged/final paths"]
fn actual_broad_multi_joint() {
    let merged = std::fs::read_to_string(std::env::var("MULTI_MERGED").unwrap()).unwrap();
    assert!(merged.len() <= 1 << 20);
    let computed = workflow::native_multi_remote_reference_joint(&merged).unwrap();
    // Oracle is opened only after the Rust computation has completed.
    let oracle = std::fs::read_to_string(std::env::var("MULTI_FINAL").unwrap()).unwrap();
    let rows = |text: &str| {
        text.lines()
            .filter(|l| !l.starts_with('#'))
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    assert_eq!(rows(&computed), rows(&oracle));
}
