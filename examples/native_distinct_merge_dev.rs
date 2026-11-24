//! Explicit bounded different-ALT merge only; native joint remains closed.
#[allow(dead_code, unused_imports)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
fn main() {
    if let Err(e) = native::run_mode(true) {
        eprintln!("native_distinct_merge_dev: {e}");
        std::process::exit(2);
    }
}
