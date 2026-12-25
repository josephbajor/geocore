//! Deterministic expression evaluation.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use super::{BinOp, Func, Node};

/// Largest accepted integer exponent for `^`.
pub const MAX_EXPONENT: u32 = 1024;

/// Typed evaluation failure.
#[derive(Debug, Clone, PartialEq)]
pub enum EvalError {
    /// A referenced name is not a parameter.
    UnknownName(String),
    /// A referenced parameter exists but failed to evaluate.
    BrokenParameter(String),
    /// Division by exactly zero.
    DivisionByZero,
    /// A function argument outside its domain.
    Domain {
        /// Function whose domain was violated.
        func: Func,
        /// Offending argument.
        argument: f64,
    },
    /// `^` with an exponent that is not a non-negative integer, or exceeds
    /// [`MAX_EXPONENT`].
    InvalidExponent(f64),
    /// An intermediate or final value overflowed or became NaN.
    NonFinite,
}

impl fmt::Display for EvalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for EvalError {}

/// Values available to expressions: evaluated parameters plus the names of
/// parameters that exist but failed.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Scope {
    values: BTreeMap<String, f64>,
    broken: BTreeSet<String>,
}

impl Scope {
    /// Empty scope.
    pub fn new() -> Scope {
        Scope::default()
    }

    /// Set one parameter value.
    pub fn set(&mut self, name: &str, value: f64) {
        self.broken.remove(name);
        self.values.insert(name.to_owned(), value);
    }

    /// Mark one parameter as present but failed.
    pub fn mark_broken(&mut self, name: &str) {
        self.values.remove(name);
        self.broken.insert(name.to_owned());
    }

    /// Value of one parameter.
    pub fn get(&self, name: &str) -> Option<f64> {
        self.values.get(name).copied()
    }

    /// All evaluated values in name order.
    pub fn values(&self) -> &BTreeMap<String, f64> {
        &self.values
    }

    fn lookup(&self, name: &str) -> Result<f64, EvalError> {
        if let Some(&value) = self.values.get(name) {
            Ok(value)
        } else if self.broken.contains(name) {
            Err(EvalError::BrokenParameter(name.to_owned()))
        } else {
            Err(EvalError::UnknownName(name.to_owned()))
        }
    }
}

fn finite(value: f64) -> Result<f64, EvalError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(EvalError::NonFinite)
    }
}

/// Evaluate a postfix program with an explicit value stack.
pub(super) fn eval(program: &[Node], scope: &Scope) -> Result<f64, EvalError> {
    /// The parser emits every operand before its operator, so the stack
    /// never runs dry; an ill-formed program fails closed.
    const ILL_FORMED: EvalError = EvalError::NonFinite;
    let mut stack: Vec<f64> = Vec::new();
    for node in program {
        let value = match node {
            Node::Number(value) => finite(*value)?,
            Node::Pi => core::f64::consts::PI,
            Node::Param { name, .. } => finite(scope.lookup(name)?)?,
            Node::Neg => -stack.pop().ok_or(ILL_FORMED)?,
            Node::Binary(op) => {
                let b = stack.pop().ok_or(ILL_FORMED)?;
                let a = stack.pop().ok_or(ILL_FORMED)?;
                binary(*op, a, b)?
            }
            Node::Call { func, args } => {
                let first = stack.len().checked_sub(*args).ok_or(ILL_FORMED)?;
                let value = call(*func, stack.get(first..).unwrap_or_default())?;
                stack.truncate(first);
                value
            }
        };
        stack.push(value);
    }
    stack.pop().ok_or(ILL_FORMED)
}

fn binary(op: BinOp, a: f64, b: f64) -> Result<f64, EvalError> {
    match op {
        BinOp::Add => finite(a + b),
        BinOp::Sub => finite(a - b),
        BinOp::Mul => finite(a * b),
        BinOp::Div => {
            if b == 0.0 {
                Err(EvalError::DivisionByZero)
            } else {
                finite(a / b)
            }
        }
        BinOp::Pow => power(a, b),
    }
}

/// `a ^ n` by repeated multiplication for integer `0 <= n <= MAX_EXPONENT`.
fn power(base: f64, exponent: f64) -> Result<f64, EvalError> {
    if exponent < 0.0 || exponent.floor() != exponent || exponent > f64::from(MAX_EXPONENT) {
        return Err(EvalError::InvalidExponent(exponent));
    }
    // The checks above make the conversion exact.
    let count = exponent as u32;
    let mut result = 1.0;
    for _ in 0..count {
        result *= base;
        if !result.is_finite() {
            return Err(EvalError::NonFinite);
        }
    }
    Ok(result)
}

fn call(func: Func, args: &[f64]) -> Result<f64, EvalError> {
    let first = args.first().copied().unwrap_or(0.0);
    let value = match func {
        Func::Sqrt => {
            if first < 0.0 {
                return Err(EvalError::Domain {
                    func,
                    argument: first,
                });
            }
            first.sqrt()
        }
        Func::Abs => first.abs(),
        Func::Min => args.iter().copied().fold(first, f64::min),
        Func::Max => args.iter().copied().fold(first, f64::max),
        Func::Sin => kcore::math::sin(first),
        Func::Cos => kcore::math::cos(first),
        Func::Tan => {
            let (sin, cos) = kcore::math::sincos(first);
            if cos == 0.0 {
                return Err(EvalError::Domain {
                    func,
                    argument: first,
                });
            }
            sin / cos
        }
        Func::Atan => kcore::math::atan(first),
        Func::Atan2 => kcore::math::atan2(first, args.get(1).copied().unwrap_or(0.0)),
        Func::Floor => first.floor(),
        Func::Ceil => first.ceil(),
        Func::Round => first.round(),
    };
    finite(value)
}
