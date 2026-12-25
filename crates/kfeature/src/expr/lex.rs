//! Hand-written expression tokenizer.

use super::{ExprError, ExprErrorKind};

/// Token kind.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum Tok {
    Number(f64),
    Ident(String),
    Plus,
    Minus,
    Star,
    Slash,
    Caret,
    LParen,
    RParen,
    Comma,
}

impl Tok {
    pub(super) fn describe(&self) -> String {
        match self {
            Tok::Number(value) => format!("{value}"),
            Tok::Ident(name) => name.clone(),
            Tok::Plus => "+".into(),
            Tok::Minus => "-".into(),
            Tok::Star => "*".into(),
            Tok::Slash => "/".into(),
            Tok::Caret => "^".into(),
            Tok::LParen => "(".into(),
            Tok::RParen => ")".into(),
            Tok::Comma => ",".into(),
        }
    }
}

/// Token with byte span and 1-based character column.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Token {
    pub tok: Tok,
    pub start: usize,
    pub end: usize,
    pub column: usize,
}

/// Tokenize `source`.
pub(super) fn tokenize(source: &str) -> Result<Vec<Token>, ExprError> {
    let chars: Vec<(usize, char)> = source.char_indices().collect();
    let byte_at = |index: usize| chars.get(index).map_or(source.len(), |&(byte, _)| byte);
    let mut tokens = Vec::new();
    let mut i = 0;
    while let Some(&(start, c)) = chars.get(i) {
        let column = i + 1;
        if c.is_whitespace() {
            i += 1;
            continue;
        }
        let single = match c {
            '+' => Some(Tok::Plus),
            '-' => Some(Tok::Minus),
            '*' => Some(Tok::Star),
            '/' => Some(Tok::Slash),
            '^' => Some(Tok::Caret),
            '(' => Some(Tok::LParen),
            ')' => Some(Tok::RParen),
            ',' => Some(Tok::Comma),
            _ => None,
        };
        if let Some(tok) = single {
            tokens.push(Token {
                tok,
                start,
                end: start + c.len_utf8(),
                column,
            });
            i += 1;
            continue;
        }
        if c.is_ascii_digit() || c == '.' {
            let begin = i;
            i = scan_number(&chars, i);
            let end = byte_at(i);
            let text = source.get(start..end).unwrap_or_default();
            let value: f64 = text.parse().map_err(|_| ExprError {
                kind: ExprErrorKind::InvalidNumber(text.to_owned()),
                column: begin + 1,
            })?;
            if !value.is_finite() {
                return Err(ExprError {
                    kind: ExprErrorKind::InvalidNumber(text.to_owned()),
                    column: begin + 1,
                });
            }
            tokens.push(Token {
                tok: Tok::Number(value),
                start,
                end,
                column,
            });
            continue;
        }
        if c.is_ascii_alphabetic() || c == '_' {
            while chars
                .get(i)
                .is_some_and(|&(_, c)| c.is_ascii_alphanumeric() || c == '_')
            {
                i += 1;
            }
            let end = byte_at(i);
            tokens.push(Token {
                tok: Tok::Ident(source.get(start..end).unwrap_or_default().to_owned()),
                start,
                end,
                column,
            });
            continue;
        }
        return Err(ExprError {
            kind: ExprErrorKind::UnexpectedChar(c),
            column,
        });
    }
    Ok(tokens)
}

/// Scan `digits [. digits] [(e|E) [+|-] digits]` starting at `i`; returns the
/// index after the literal. The exponent is consumed only when digits follow,
/// so `2em` lexes as `2` followed by the identifier `em`.
fn scan_number(chars: &[(usize, char)], mut i: usize) -> usize {
    let is_digit = |index: usize| chars.get(index).is_some_and(|&(_, c)| c.is_ascii_digit());
    while is_digit(i) {
        i += 1;
    }
    if chars.get(i).is_some_and(|&(_, c)| c == '.') {
        i += 1;
        while is_digit(i) {
            i += 1;
        }
    }
    if chars.get(i).is_some_and(|&(_, c)| c == 'e' || c == 'E') {
        let mut j = i + 1;
        if chars.get(j).is_some_and(|&(_, c)| c == '+' || c == '-') {
            j += 1;
        }
        if is_digit(j) {
            while is_digit(j) {
                j += 1;
            }
            i = j;
        }
    }
    i
}
