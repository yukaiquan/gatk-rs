#[derive(Debug, PartialEq)]
pub(crate) struct Failure {
    #[allow(dead_code)]
    pub(crate) code: i32,
    pub(crate) message: String,
}
impl Failure {
    pub(crate) fn cli(s: impl Into<String>) -> Self {
        Self {
            code: 1,
            message: s.into(),
        }
    }
    pub(crate) fn malformed(s: impl Into<String>) -> Self {
        Self {
            code: 3,
            message: s.into(),
        }
    }
}
impl From<String> for Failure {
    fn from(message: String) -> Self {
        Self { code: 2, message }
    }
}
impl From<&str> for Failure {
    fn from(s: &str) -> Self {
        s.to_owned().into()
    }
}
impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.message)
    }
}
impl std::error::Error for Failure {}
