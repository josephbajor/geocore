//! Expression language for parametric inputs.
//!
//! Grammar (lowest to highest precedence):
//!
//! ```text
//! expr    := term (('+' | '-') term)*
//! term    := unary (('*' | '/') unary)*
//! unary   := ('-' | '+') unary | power
//! power   := primary ('^' unary)?          (right associative)
//! primary := number unit? | name | name '(' expr (',' expr)* ')' | '(' expr ')'
//! ```
//!
//! Numeric literals accept decimal and scientific notation. A unit suffix
//! (`mm`, `cm`, `m`, `in`, `deg`, `rad`) directly after a literal converts it
//! to the kernel's SI base (meters, radians). Units are not tracked
//! dimensionally. `pi` is the only constant; the functions are `sqrt`, `abs`,
//! `min`, `max`, `sin`, `cos`, `tan`, `atan`, `atan2`, `floor`, `ceil`, and
//! `round`. All transcendental functions use `kcore::math`, so evaluation is
//! bit-identical on every platform.

mod eval;
mod lex;
mod parse;
#[cfg(test)]
mod tests;

use std::collections::BTreeSet;
use std::fmt;

pub use eval::{EvalError, Scope};

/// Built-in function of the expression language.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Func {
    /// Square root; negative arguments are a domain error.
    Sqrt,
    /// Absolute value.
    Abs,
    /// Minimum of one or more arguments.
    Min,
    /// Maximum of one or more arguments.
    Max,
    /// Sine of an angle in radians.
    Sin,
    /// Cosine of an angle in radians.
    Cos,
    /// Tangent, evaluated as `sin / cos`.
    Tan,
    /// Arctangent.
    Atan,
    /// Two-argument arctangent `atan2(y, x)`.
    Atan2,
    /// Round toward negative infinity.
    Floor,
    /// Round toward positive infinity.
    Ceil,
    /// Round half away from zero.
    Round,
}

impl Func {
    /// All functions in a fixed order.
    pub const ALL: [Func; 12] = [
        Func::Sqrt,
        Func::Abs,
        Func::Min,
        Func::Max,
        Func::Sin,
        Func::Cos,
        Func::Tan,
        Func::Atan,
        Func::Atan2,
        Func::Floor,
        Func::Ceil,
        Func::Round,
    ];

    /// Source spelling of the function.
    pub const fn name(self) -> &'static str {
        match self {
            Func::Sqrt => "sqrt",
            Func::Abs => "abs",
            Func::Min => "min",
            Func::Max => "max",
            Func::Sin => "sin",
            Func::Cos => "cos",
            Func::Tan => "tan",
            Func::Atan => "atan",
            Func::Atan2 => "atan2",
            Func::Floor => "floor",
            Func::Ceil => "ceil",
            Func::Round => "round",
        }
    }

    /// Look a function up by its source spelling.
    pub fn from_name(name: &str) -> Option<Func> {
        Func::ALL.into_iter().find(|func| func.name() == name)
    }

    /// Accepted argument count range `(min, max)`; `None` means unbounded.
    pub const fn arity(self) -> (usize, Option<usize>) {
        match self {
            Func::Min | Func::Max => (1, None),
            Func::Atan2 => (2, Some(2)),
            _ => (1, Some(1)),
        }
    }
}

/// Unit suffix accepted after a numeric literal.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Unit {
    /// Millimeters (`/ 1000`).
    Millimeter,
    /// Centimeters (`/ 100`).
    Centimeter,
    /// Meters (identity).
    Meter,
    /// Inches (`* 254 / 10000`).
    Inch,
    /// Degrees (`* pi / 180`).
    Degree,
    /// Radians (identity).
    Radian,
}

impl Unit {
    /// All units in a fixed order.
    pub const ALL: [Unit; 6] = [
        Unit::Millimeter,
        Unit::Centimeter,
        Unit::Meter,
        Unit::Inch,
        Unit::Degree,
        Unit::Radian,
    ];

    /// Source spelling of the unit.
    pub const fn name(self) -> &'static str {
        match self {
            Unit::Millimeter => "mm",
            Unit::Centimeter => "cm",
            Unit::Meter => "m",
            Unit::Inch => "in",
            Unit::Degree => "deg",
            Unit::Radian => "rad",
        }
    }

    /// Look a unit up by its source spelling.
    pub fn from_name(name: &str) -> Option<Unit> {
        Unit::ALL.into_iter().find(|unit| unit.name() == name)
    }

    /// Convert a literal value in this unit to the SI base unit.
    ///
    /// Conversions are written as one correctly rounded division where
    /// possible so that e.g. `25 mm` is exactly the double nearest `0.025`.
    pub fn to_base(self, value: f64) -> f64 {
        match self {
            Unit::Millimeter => value / 1000.0,
            Unit::Centimeter => value / 100.0,
            Unit::Meter | Unit::Radian => value,
            Unit::Inch => value * 254.0 / 10000.0,
            Unit::Degree => value * core::f64::consts::PI / 180.0,
        }
    }
}

/// Binary operator.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BinOp {
    /// Addition.
    Add,
    /// Subtraction.
    Sub,
    /// Multiplication.
    Mul,
    /// Division.
    Div,
    /// Power with a non-negative integer exponent.
    Pow,
}

/// One instruction of a parsed expression in postfix order: operands come
/// before their operator, left to right.
///
/// The flat form is what keeps every operation on an expression (evaluate,
/// copy, compare, drop) free of recursion: `1+1+...` has as many levels as
/// terms, whatever nesting limit the parser applies.
#[derive(Debug, Clone, PartialEq)]
pub enum Node {
    /// Push a literal, already converted to SI by its unit suffix.
    Number(f64),
    /// Push the constant `pi`.
    Pi,
    /// Push a named parameter, with its byte span in the source.
    Param {
        /// Parameter name.
        name: String,
        /// Byte offset of the first character.
        start: usize,
        /// Byte offset one past the last character.
        end: usize,
    },
    /// Negate the top value.
    Neg,
    /// Replace the top two values (left operand below) by the result.
    Binary(BinOp),
    /// Replace the top `args` values by the function's result.
    Call {
        /// Built-in function.
        func: Func,
        /// Number of arguments, within the function's arity.
        args: usize,
    },
}

/// Kind of an expression syntax error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ExprErrorKind {
    /// The source is empty or only whitespace.
    Empty,
    /// A character that starts no token.
    UnexpectedChar(char),
    /// A numeric literal that is malformed or overflows to infinity.
    InvalidNumber(String),
    /// A token that does not fit the grammar here.
    UnexpectedToken(String),
    /// The source ended where more input was required.
    UnexpectedEnd,
    /// Input remained after a complete expression.
    TrailingInput(String),
    /// Unknown function name in call position.
    UnknownFunction(String),
    /// Wrong number of arguments for a built-in function.
    Arity {
        /// Called function.
        func: Func,
        /// Number of supplied arguments.
        found: usize,
    },
    /// A unit or function name used as a value.
    ReservedName(String),
    /// Nesting deeper than [`MAX_DEPTH`].
    TooDeep,
    /// Source longer than [`MAX_SOURCE_LEN`] bytes.
    TooLong,
}

/// Syntax error with a 1-based character column.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExprError {
    /// What went wrong.
    pub kind: ExprErrorKind,
    /// 1-based character column of the offending input.
    pub column: usize,
}

impl fmt::Display for ExprError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:?} at column {}", self.kind, self.column)
    }
}

impl std::error::Error for ExprError {}

/// Maximum nesting depth accepted by the parser. A parenthesis or call
/// level counts three, a sign two, and the right side of an operator one.
pub const MAX_DEPTH: usize = 128;

/// Maximum expression source length in bytes.
pub const MAX_SOURCE_LEN: usize = 4096;

/// Whether `name` is reserved (a unit, function, or `pi`).
pub fn is_reserved(name: &str) -> bool {
    name == "pi" || Unit::from_name(name).is_some() || Func::from_name(name).is_some()
}

/// Whether `name` is a valid parameter identifier: ASCII letter or `_`
/// followed by ASCII alphanumerics or `_`, and not reserved.
pub fn is_valid_identifier(name: &str) -> bool {
    let mut chars = name.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    (first.is_ascii_alphabetic() || first == '_')
        && chars.all(|c| c.is_ascii_alphanumeric() || c == '_')
        && !is_reserved(name)
}

/// One expression: verbatim source text plus its parsed postfix program.
///
/// Equality compares the source text only; the program is a pure function of
/// it.
#[derive(Debug, Clone)]
pub struct Expr {
    source: String,
    program: Vec<Node>,
}

impl PartialEq for Expr {
    fn eq(&self, other: &Self) -> bool {
        self.source == other.source
    }
}

impl Eq for Expr {}

impl Expr {
    /// Parse an expression, keeping `source` verbatim.
    pub fn parse(source: &str) -> Result<Expr, ExprError> {
        let program = parse::parse(source)?;
        Ok(Expr {
            source: source.to_owned(),
            program,
        })
    }

    /// Expression for a plain number, formatted with Rust's shortest
    /// round-trip `{}` formatting.
    ///
    /// A non-finite value yields the expression `0/0`, which fails closed
    /// with a division-by-zero error when evaluated.
    pub fn number(value: f64) -> Expr {
        if !value.is_finite() {
            return Expr {
                source: "0/0".to_owned(),
                program: vec![
                    Node::Number(0.0),
                    Node::Number(0.0),
                    Node::Binary(BinOp::Div),
                ],
            };
        }
        let mut program = vec![Node::Number(value.abs())];
        if value.is_sign_negative() {
            program.push(Node::Neg);
        }
        Expr {
            source: format!("{value}"),
            program,
        }
    }

    /// The expression with the opposite value.
    pub fn negated(&self) -> Result<Expr, ExprError> {
        Expr::parse(&format!("-({})", self.source))
    }

    /// Reference to one parameter by name.
    ///
    /// Returns a syntax error when `name` is not a valid identifier.
    pub fn param(name: &str) -> Result<Expr, ExprError> {
        Expr::parse(name)
    }

    /// Verbatim source text.
    pub fn source(&self) -> &str {
        &self.source
    }

    /// Parsed postfix program.
    pub fn program(&self) -> &[Node] {
        &self.program
    }

    /// Referenced parameters with their byte spans, in source order.
    fn params(&self) -> impl Iterator<Item = (&str, usize, usize)> {
        self.program.iter().filter_map(|node| match node {
            Node::Param { name, start, end } => Some((name.as_str(), *start, *end)),
            _ => None,
        })
    }

    /// Sorted set of referenced parameter names.
    pub fn references(&self) -> BTreeSet<String> {
        self.params().map(|(name, _, _)| name.to_owned()).collect()
    }

    /// Whether the expression references parameter `name`.
    pub fn references_name(&self, name: &str) -> bool {
        self.params().any(|(found, _, _)| found == name)
    }

    /// Copy with every reference to `old` rewritten to `new`, preserving all
    /// other source text verbatim.
    pub fn rename(&self, old: &str, new: &str) -> Result<Expr, ExprError> {
        let mut spans: Vec<(usize, usize)> = self
            .params()
            .filter(|(name, _, _)| *name == old)
            .map(|(_, start, end)| (start, end))
            .collect();
        if spans.is_empty() {
            return Ok(self.clone());
        }
        spans.sort_unstable();
        let mut out = String::with_capacity(self.source.len());
        let mut cursor = 0;
        for (start, end) in spans {
            out.push_str(self.source.get(cursor..start).unwrap_or_default());
            out.push_str(new);
            cursor = end;
        }
        out.push_str(self.source.get(cursor..).unwrap_or_default());
        Expr::parse(&out)
    }

    /// Evaluate against parameter values.
    pub fn eval(&self, scope: &Scope) -> Result<f64, EvalError> {
        eval::eval(&self.program, scope)
    }
}

impl fmt::Display for Expr {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.source)
    }
}
