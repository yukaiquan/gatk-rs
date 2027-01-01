//! The error every tool returns: a message and the exit status that goes with it.

/// Built from a plain message, it means valid input that is not supported: exit status 2.
#[derive(Debug, PartialEq)]
pub(crate) struct Failure {
    pub(crate) code: i32,
    pub(crate) message: String,
}
impl Failure {
    /// A command line that cannot be run: exit status 1.
    pub(crate) fn cli(message: impl Into<String>) -> Self {
        Self {
            code: 1,
            message: message.into(),
        }
    }
    /// Input that breaks its own format: exit status 3.
    pub(crate) fn malformed(message: impl Into<String>) -> Self {
        Self {
            code: 3,
            message: message.into(),
        }
    }
}
impl Failure {
    /// Say which file it is about, unless it does.
    pub(crate) fn about(mut self, path: &std::path::Path) -> Self {
        let path = path.to_string_lossy();
        let clear = self.message.starts_with("cannot write");
        if !clear && !self.message.contains(path.as_ref()) {
            self.message = format!("{path}: {}", self.message);
        }
        self
    }
}
/// From the calling code.
impl From<gatk_rust::calling::io::Error> for Failure {
    fn from(error: gatk_rust::calling::io::Error) -> Self {
        error.to_string().into()
    }
}
impl From<String> for Failure {
    fn from(message: String) -> Self {
        Self { code: 2, message }
    }
}
impl From<&str> for Failure {
    fn from(message: &str) -> Self {
        message.to_owned().into()
    }
}
