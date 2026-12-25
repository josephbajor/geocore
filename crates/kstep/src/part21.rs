//! ISO 10303-21 (Part 21) exchange-structure lexer and parser.
//!
//! The parser produces a schema-agnostic [`Exchange`]: header records and the
//! data-section instance table keyed by instance name. It accepts simple and
//! complex (external mapping) instances, typed parameters, nested lists,
//! comments, strings with `''` and `\X\`, `\X2\`, `\X4\`, `\S\` directives,
//! enumerations, `$` and `*`, and binary literals. Nesting depth is bounded;
//! every failure is a typed [`StepReadError`] carrying the line number.

use std::collections::BTreeMap;

use crate::error::StepReadError;

/// One parameter value of a record.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Param {
    /// Integer literal.
    Int(i64),
    /// Real literal.
    Real(f64),
    /// Decoded string literal.
    Str(String),
    /// Enumeration literal without the dots (`T`, `F`, `METRE`, ...).
    Enum(String),
    /// Entity instance reference `#n`.
    Ref(u64),
    /// Unset value `$`.
    Unset,
    /// Derived value `*`.
    Derived,
    /// Aggregate `( ... )`.
    List(Vec<Param>),
    /// Typed parameter `NAME(value)`.
    Typed(String, Box<Param>),
    /// Binary literal (hex digits as written).
    Binary(String),
}

/// An entity name with its parameters.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Record {
    /// Upper-case entity name.
    pub name: String,
    /// Parameters in order.
    pub params: Vec<Param>,
}

/// A data-section instance body.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Body {
    /// `NAME(...)`.
    Simple(Record),
    /// `( A(...) B(...) ... )` external mapping.
    Complex(Vec<Record>),
}

/// A data-section instance.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Instance {
    /// 1-based line where the instance starts.
    pub line: usize,
    /// The instance body.
    pub body: Body,
}

impl Instance {
    /// Display name: the entity name, or the partial names joined by `+`.
    pub fn type_name(&self) -> String {
        match &self.body {
            Body::Simple(r) => r.name.clone(),
            Body::Complex(parts) => parts
                .iter()
                .map(|r| r.name.as_str())
                .collect::<Vec<_>>()
                .join("+"),
        }
    }

    /// The record named `name` (the simple record, or a complex part).
    pub fn part(&self, name: &str) -> Option<&Record> {
        match &self.body {
            Body::Simple(r) => (r.name == name).then_some(r),
            Body::Complex(parts) => parts.iter().find(|r| r.name == name),
        }
    }

    /// The records of this instance (one for a simple instance).
    pub fn records(&self) -> &[Record] {
        match &self.body {
            Body::Simple(r) => core::slice::from_ref(r),
            Body::Complex(parts) => parts,
        }
    }
}

/// A parsed exchange structure.
#[derive(Debug, Clone, Default)]
pub(crate) struct Exchange {
    /// Header-section records in order.
    pub header: Vec<Record>,
    /// Data-section instances by instance name.
    pub data: BTreeMap<u64, Instance>,
}

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Keyword(String),
    Id(u64),
    Eq,
    Open,
    Close,
    Comma,
    Semi,
    Str(String),
    Enum(String),
    Int(i64),
    Real(f64),
    Dollar,
    Star,
    Binary(String),
    Eof,
}

struct Lexer<'a> {
    src: &'a [u8],
    text: &'a str,
    pos: usize,
    line: usize,
}

fn is_keyword_byte(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b == b'_' || b == b'-'
}

impl<'a> Lexer<'a> {
    fn new(text: &'a str) -> Self {
        Lexer {
            src: text.as_bytes(),
            text,
            pos: 0,
            line: 1,
        }
    }

    fn syntax(&self, expected: &'static str) -> StepReadError {
        StepReadError::Syntax {
            line: self.line,
            expected,
        }
    }

    fn peek_byte(&self, off: usize) -> Option<u8> {
        self.src.get(self.pos + off).copied()
    }

    fn skip_space(&mut self) -> Result<(), StepReadError> {
        loop {
            match self.peek_byte(0) {
                Some(b'\n') => {
                    self.line += 1;
                    self.pos += 1;
                }
                Some(b' ' | b'\t' | b'\r' | 0x0c) => self.pos += 1,
                Some(b'/') if self.peek_byte(1) == Some(b'*') => {
                    self.pos += 2;
                    loop {
                        match self.peek_byte(0) {
                            None => return Err(StepReadError::UnexpectedEnd { line: self.line }),
                            Some(b'*') if self.peek_byte(1) == Some(b'/') => {
                                self.pos += 2;
                                break;
                            }
                            Some(b'\n') => {
                                self.line += 1;
                                self.pos += 1;
                            }
                            Some(_) => self.pos += 1,
                        }
                    }
                }
                _ => return Ok(()),
            }
        }
    }

    fn take_while(&mut self, start: usize, pred: impl Fn(u8) -> bool) -> &'a str {
        let mut end = start;
        while self.src.get(end).is_some_and(|&b| pred(b)) {
            end += 1;
        }
        self.pos = end;
        // Every byte accepted by the callers' predicates is ASCII, so the
        // slice boundaries are character boundaries.
        self.text.get(start..end).unwrap_or("")
    }

    fn next(&mut self) -> Result<(Tok, usize), StepReadError> {
        self.skip_space()?;
        let line = self.line;
        let Some(b) = self.peek_byte(0) else {
            return Ok((Tok::Eof, line));
        };
        let tok = match b {
            b'=' => self.single(Tok::Eq),
            b'(' => self.single(Tok::Open),
            b')' => self.single(Tok::Close),
            b',' => self.single(Tok::Comma),
            b';' => self.single(Tok::Semi),
            b'$' => self.single(Tok::Dollar),
            b'*' => self.single(Tok::Star),
            b'#' => {
                let digits = self.take_while(self.pos + 1, |b| b.is_ascii_digit());
                if digits.is_empty() {
                    return Err(self.syntax("instance name digits"));
                }
                Tok::Id(
                    digits
                        .parse()
                        .map_err(|_| StepReadError::NumberOutOfRange { line: self.line })?,
                )
            }
            b'\'' => Tok::Str(self.string()?),
            b'"' => {
                let hex = self
                    .take_while(self.pos + 1, |b| b.is_ascii_hexdigit())
                    .to_owned();
                if self.peek_byte(0) != Some(b'"') {
                    return Err(self.syntax("closing '\"' of binary literal"));
                }
                self.pos += 1;
                Tok::Binary(hex)
            }
            b'.' if self.peek_byte(1).is_some_and(|b| b.is_ascii_alphabetic()) => {
                let name = self
                    .take_while(self.pos + 1, |b| b.is_ascii_alphanumeric() || b == b'_')
                    .to_ascii_uppercase();
                if self.peek_byte(0) != Some(b'.') {
                    return Err(self.syntax("closing '.' of enumeration"));
                }
                self.pos += 1;
                Tok::Enum(name)
            }
            b'0'..=b'9' | b'+' | b'-' => self.number()?,
            b'!' | b'A'..=b'Z' | b'a'..=b'z' => {
                let start = self.pos;
                self.take_while(start + 1, is_keyword_byte);
                let word = self.text.get(start..self.pos).unwrap_or("");
                Tok::Keyword(word.to_ascii_uppercase())
            }
            _ => return Err(self.syntax("a token")),
        };
        Ok((tok, line))
    }

    fn single(&mut self, tok: Tok) -> Tok {
        self.pos += 1;
        tok
    }

    fn number(&mut self) -> Result<Tok, StepReadError> {
        let start = self.pos;
        let mut end = start;
        if matches!(self.src.get(end), Some(b'+' | b'-')) {
            end += 1;
        }
        let digits_start = end;
        while self.src.get(end).is_some_and(u8::is_ascii_digit) {
            end += 1;
        }
        if end == digits_start {
            return Err(self.syntax("digits"));
        }
        let mut real = false;
        if self.src.get(end) == Some(&b'.') {
            real = true;
            end += 1;
            while self.src.get(end).is_some_and(u8::is_ascii_digit) {
                end += 1;
            }
        }
        if matches!(self.src.get(end), Some(b'E' | b'e')) {
            real = true;
            end += 1;
            if matches!(self.src.get(end), Some(b'+' | b'-')) {
                end += 1;
            }
            let exp_start = end;
            while self.src.get(end).is_some_and(u8::is_ascii_digit) {
                end += 1;
            }
            if end == exp_start {
                return Err(self.syntax("exponent digits"));
            }
        }
        self.pos = end;
        let s = self.text.get(start..end).unwrap_or("");
        if real {
            let v: f64 = s.parse().map_err(|_| self.syntax("a real literal"))?;
            if !v.is_finite() {
                return Err(StepReadError::NumberOutOfRange { line: self.line });
            }
            Ok(Tok::Real(v))
        } else {
            s.parse()
                .map(Tok::Int)
                .map_err(|_| StepReadError::NumberOutOfRange { line: self.line })
        }
    }

    /// A string literal starting at the opening quote.
    fn string(&mut self) -> Result<String, StepReadError> {
        self.string_tail(String::new(), self.pos + 1)
    }

    /// Scan a string literal body from `start`; `''` is a quote.
    fn string_tail(&mut self, mut raw: String, mut start: usize) -> Result<String, StepReadError> {
        let mut end = start;
        loop {
            match self.src.get(end) {
                None => return Err(StepReadError::UnexpectedEnd { line: self.line }),
                Some(b'\'') if self.src.get(end + 1) == Some(&b'\'') => {
                    raw.push_str(self.text.get(start..end + 1).unwrap_or(""));
                    start = end + 2;
                    end = start;
                }
                Some(b'\'') => {
                    raw.push_str(self.text.get(start..end).unwrap_or(""));
                    self.pos = end + 1;
                    return Ok(decode_directives(&raw));
                }
                Some(b'\n') => {
                    self.line += 1;
                    end += 1;
                }
                Some(_) => end += 1,
            }
        }
    }
}

fn hex_value(s: &str) -> Option<u32> {
    u32::from_str_radix(s, 16).ok()
}

/// Decode Part 21 string directives; malformed directives are kept verbatim.
fn decode_directives(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    let mut rest = raw;
    while let Some(i) = rest.find('\\') {
        out.push_str(&rest[..i]);
        rest = &rest[i..];
        if let Some(tail) = rest.strip_prefix("\\\\") {
            out.push('\\');
            rest = tail;
        } else if let Some((ch, tail)) = decode_one(rest) {
            out.push_str(&ch);
            rest = tail;
        } else {
            out.push('\\');
            rest = &rest[1..];
        }
    }
    out.push_str(rest);
    out
}

/// Decode one directive at the start of `s` (which begins with `\`).
fn decode_one(s: &str) -> Option<(String, &str)> {
    if let Some(t) = s.strip_prefix("\\X\\") {
        let ch = char::from_u32(hex_value(t.get(..2)?)?)?;
        return Some((ch.to_string(), t.get(2..)?));
    }
    if let Some(t) = s.strip_prefix("\\S\\") {
        let c = t.chars().next()?;
        let ch = char::from_u32(u32::from(c as u8 & 0x7f) + 0x80).filter(|_| c.is_ascii())?;
        return Some((ch.to_string(), &t[c.len_utf8()..]));
    }
    if let Some(t) = s.strip_prefix("\\P") {
        // Code-page switch `\PA\`: no effect on the decoded text.
        let t = t.get(1..)?.strip_prefix('\\')?;
        return Some((String::new(), t));
    }
    for (prefix, width) in [("\\X2\\", 4usize), ("\\X4\\", 8usize)] {
        if let Some(t) = s.strip_prefix(prefix) {
            let end = t.find("\\X0\\")?;
            let hex = &t[..end];
            if hex.is_empty() || hex.len() % width != 0 {
                return None;
            }
            let mut units = Vec::new();
            for k in (0..hex.len()).step_by(width) {
                units.push(hex_value(hex.get(k..k + width)?)?);
            }
            let text = if width == 4 {
                let u16s: Vec<u16> = units.iter().map(|&u| u as u16).collect();
                String::from_utf16(&u16s).ok()?
            } else {
                units
                    .iter()
                    .map(|&u| char::from_u32(u))
                    .collect::<Option<String>>()?
            };
            return Some((text, &t[end + 4..]));
        }
    }
    None
}

struct Parser<'a> {
    lex: Lexer<'a>,
    tok: Tok,
    line: usize,
    max_depth: usize,
}

impl<'a> Parser<'a> {
    fn new(text: &'a str, max_depth: usize) -> Result<Self, StepReadError> {
        let mut lex = Lexer::new(text);
        let (tok, line) = lex.next()?;
        Ok(Parser {
            lex,
            tok,
            line,
            max_depth,
        })
    }

    fn bump(&mut self) -> Result<Tok, StepReadError> {
        let (tok, line) = self.lex.next()?;
        self.line = line;
        Ok(core::mem::replace(&mut self.tok, tok))
    }

    fn fail(&self, expected: &'static str) -> StepReadError {
        if self.tok == Tok::Eof {
            StepReadError::UnexpectedEnd { line: self.line }
        } else {
            StepReadError::Syntax {
                line: self.line,
                expected,
            }
        }
    }

    fn expect(&mut self, tok: Tok, expected: &'static str) -> Result<(), StepReadError> {
        if self.tok == tok {
            self.bump()?;
            Ok(())
        } else {
            Err(self.fail(expected))
        }
    }

    fn expect_keyword(&mut self, word: &str, expected: &'static str) -> Result<(), StepReadError> {
        match &self.tok {
            Tok::Keyword(w) if w == word => {
                self.bump()?;
                Ok(())
            }
            _ => Err(self.fail(expected)),
        }
    }

    fn at_keyword(&self, word: &str) -> bool {
        matches!(&self.tok, Tok::Keyword(w) if w == word)
    }

    fn file(&mut self, out: &mut Exchange) -> Result<(), StepReadError> {
        self.expect_keyword("ISO-10303-21", "ISO-10303-21")?;
        self.expect(Tok::Semi, "';'")?;
        self.expect_keyword("HEADER", "HEADER")?;
        self.expect(Tok::Semi, "';'")?;
        while !self.at_keyword("ENDSEC") {
            let rec = self.record(0)?;
            self.expect(Tok::Semi, "';' after header entity")?;
            out.header.push(rec);
        }
        self.bump()?;
        self.expect(Tok::Semi, "';'")?;
        let mut sections = 0;
        while self.at_keyword("DATA") {
            sections += 1;
            self.bump()?;
            if self.tok == Tok::Open {
                self.list(0)?;
            }
            self.expect(Tok::Semi, "';' after DATA")?;
            while !self.at_keyword("ENDSEC") {
                self.instance(out)?;
            }
            self.bump()?;
            self.expect(Tok::Semi, "';'")?;
        }
        if sections == 0 {
            return Err(self.fail("DATA section"));
        }
        self.expect_keyword("END-ISO-10303-21", "END-ISO-10303-21")?;
        self.expect(Tok::Semi, "';'")?;
        Ok(())
    }

    fn instance(&mut self, out: &mut Exchange) -> Result<(), StepReadError> {
        let line = self.line;
        let Tok::Id(id) = self.tok else {
            return Err(self.fail("instance name '#n' or ENDSEC"));
        };
        self.bump()?;
        self.expect(Tok::Eq, "'='")?;
        let body = if self.tok == Tok::Open {
            self.bump()?;
            let mut parts = Vec::new();
            while self.tok != Tok::Close {
                parts.push(self.record(1)?);
            }
            self.bump()?;
            if parts.is_empty() {
                return Err(self.fail("partial entity in complex instance"));
            }
            Body::Complex(parts)
        } else {
            Body::Simple(self.record(0)?)
        };
        self.expect(Tok::Semi, "';' after instance")?;
        if out.data.insert(id, Instance { line, body }).is_some() {
            return Err(StepReadError::DuplicateInstance { id, line });
        }
        Ok(())
    }

    fn record(&mut self, depth: usize) -> Result<Record, StepReadError> {
        if self.tok == Tok::Eof {
            return Err(StepReadError::UnexpectedEnd { line: self.line });
        }
        let Tok::Keyword(name) = self.bump()? else {
            return Err(StepReadError::Syntax {
                line: self.line,
                expected: "entity name",
            });
        };
        let params = self.list(depth)?;
        Ok(Record { name, params })
    }

    /// A parenthesized parameter list at the current token.
    ///
    /// Read without recursion: the aggregates and typed parameters that are
    /// still open wait on an explicit stack, so the thread's stack use does
    /// not depend on the input and `max_depth` bounds only memory.
    fn list(&mut self, depth: usize) -> Result<Vec<Param>, StepReadError> {
        let mut open: Vec<OpenList> = Vec::new();
        self.open_list(depth, None, &mut open)?;
        // True while the innermost open list has not read anything yet.
        let mut fresh = true;
        loop {
            if fresh && self.tok == Tok::Close {
                self.bump()?;
                if let Some(items) = self.close_list(&mut open)? {
                    return Ok(items);
                }
            } else {
                let inner = open.last().map_or(depth, |list| list.depth) + 1;
                let scalar = match &self.tok {
                    Tok::Open => {
                        self.open_list(inner, None, &mut open)?;
                        fresh = true;
                        continue;
                    }
                    Tok::Keyword(_) => {
                        let Tok::Keyword(name) = self.bump()? else {
                            return Err(self.fail("a parameter"));
                        };
                        self.open_list(inner, Some(name), &mut open)?;
                        fresh = true;
                        continue;
                    }
                    Tok::Int(v) => Param::Int(*v),
                    Tok::Real(v) => Param::Real(*v),
                    Tok::Str(s) => Param::Str(s.clone()),
                    Tok::Enum(s) => Param::Enum(s.clone()),
                    Tok::Id(id) => Param::Ref(*id),
                    Tok::Dollar => Param::Unset,
                    Tok::Star => Param::Derived,
                    Tok::Binary(s) => Param::Binary(s.clone()),
                    _ => return Err(self.fail("a parameter")),
                };
                self.bump()?;
                if let Some(list) = open.last_mut() {
                    list.items.push(scalar);
                }
            }
            // The innermost open list has just received an item: read what
            // follows it, closing lists for as long as they end.
            loop {
                match self.bump()? {
                    Tok::Comma => {
                        fresh = false;
                        break;
                    }
                    Tok::Close => {
                        if let Some(items) = self.close_list(&mut open)? {
                            return Ok(items);
                        }
                    }
                    Tok::Eof => return Err(StepReadError::UnexpectedEnd { line: self.line }),
                    _ => {
                        return Err(StepReadError::Syntax {
                            line: self.line,
                            expected: "',' or ')'",
                        });
                    }
                }
            }
        }
    }

    /// Consume `(` and push a list at `depth`; `typed` names the typed
    /// parameter it is the argument list of.
    fn open_list(
        &mut self,
        depth: usize,
        typed: Option<String>,
        open: &mut Vec<OpenList>,
    ) -> Result<(), StepReadError> {
        if depth >= self.max_depth {
            return Err(StepReadError::NestingTooDeep {
                line: self.line,
                limit: self.max_depth,
            });
        }
        self.expect(Tok::Open, "'('")?;
        open.push(OpenList {
            typed,
            items: Vec::new(),
            depth,
        });
        Ok(())
    }

    /// Pop the innermost list after its `)`. The outermost list's items are
    /// returned; any other becomes one item of the list around it.
    fn close_list(
        &mut self,
        open: &mut Vec<OpenList>,
    ) -> Result<Option<Vec<Param>>, StepReadError> {
        let Some(mut done) = open.pop() else {
            return Err(self.fail("a parameter"));
        };
        let Some(parent) = open.last_mut() else {
            return Ok(Some(done.items));
        };
        let value = match done.typed {
            None => Param::List(done.items),
            Some(name) => {
                if done.items.len() != 1 {
                    return Err(StepReadError::Syntax {
                        line: self.line,
                        expected: "one value in typed parameter",
                    });
                }
                Param::Typed(name, Box::new(done.items.remove(0)))
            }
        };
        parent.items.push(value);
        Ok(None)
    }
}

/// A parameter list whose `)` has not been read yet.
struct OpenList {
    /// Name of the typed parameter this list is the argument of.
    typed: Option<String>,
    /// Items read so far.
    items: Vec<Param>,
    /// Nesting depth, counted as the limit counts it.
    depth: usize,
}

/// Parse a complete exchange structure.
pub(crate) fn parse(text: &str, max_depth: usize) -> Result<Exchange, StepReadError> {
    let mut out = Exchange::default();
    let mut parser = Parser::new(text, max_depth)?;
    parser.file(&mut out)?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wrap(data: &str) -> String {
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_SCHEMA(('X'));\nENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
        )
    }

    #[test]
    fn parses_simple_complex_typed_and_lists() {
        let text = wrap(
            "#1 = CARTESIAN_POINT('a''b',(1.,-2.5E-3,3));\n/* note */\n#2=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n#3 = X(LENGTH_MEASURE(1.E-07),#2,$,\"0F\",((1,2),()));",
        );
        let ex = parse(&text, 16).expect("parse");
        assert_eq!(ex.header.len(), 1);
        let Body::Simple(r) = &ex.data[&1].body else {
            panic!("simple");
        };
        assert_eq!(r.params[0], Param::Str("a'b".into()));
        assert_eq!(
            r.params[1],
            Param::List(vec![Param::Real(1.0), Param::Real(-2.5e-3), Param::Int(3)])
        );
        assert_eq!(ex.data[&2].type_name(), "LENGTH_UNIT+NAMED_UNIT+SI_UNIT");
        assert_eq!(
            ex.data[&2].part("SI_UNIT").expect("si").params[0],
            Param::Enum("MILLI".into())
        );
        let Body::Simple(r) = &ex.data[&3].body else {
            panic!("simple");
        };
        assert_eq!(
            r.params[0],
            Param::Typed("LENGTH_MEASURE".into(), Box::new(Param::Real(1e-7)))
        );
        assert_eq!(r.params[2], Param::Unset);
        assert_eq!(r.params[3], Param::Binary("0F".into()));
        assert_eq!(ex.data[&3].line, 9);
    }

    #[test]
    fn decodes_string_directives() {
        assert_eq!(decode_directives("a\\X2\\00E9\\X0\\b"), "a\u{e9}b");
        assert_eq!(decode_directives("\\X\\E9"), "\u{e9}");
        assert_eq!(decode_directives("\\S\\i"), "\u{e9}");
        assert_eq!(decode_directives("x\\\\y"), "x\\y");
        assert_eq!(decode_directives("\\X2\\zz\\X0\\"), "\\X2\\zz\\X0\\");
        assert_eq!(decode_directives("\\X4\\0001F600\\X0\\"), "\u{1F600}");
    }

    /// Lists and typed parameters nested to the limit parse on a thread
    /// with a 128 KiB stack (the recursive reader needed about 3 KiB a
    /// level in an unoptimized build), the value at the bottom survives,
    /// and one level more is refused by depth, not by the stack.
    #[test]
    fn nesting_to_the_limit_does_not_use_the_stack() {
        const LIMIT: usize = 256;
        fn nested(levels: usize) -> String {
            let mut text = String::from("#1 = A(");
            for level in 0..levels {
                text.push_str(if level % 2 == 0 { "(" } else { "T(" });
            }
            text.push('7');
            text.push_str(&")".repeat(levels));
            text.push_str(");");
            wrap(&text)
        }
        let reader = std::thread::Builder::new()
            .stack_size(128 * 1024)
            .spawn(|| {
                let ex = parse(&nested(LIMIT - 1), LIMIT).expect("nesting at the limit");
                let Body::Simple(record) = &ex.data[&1].body else {
                    panic!("simple");
                };
                let mut value = &record.params[0];
                let mut levels = 0;
                loop {
                    value = match value {
                        Param::List(items) => {
                            assert_eq!(items.len(), 1);
                            &items[0]
                        }
                        Param::Typed(name, inner) => {
                            assert_eq!(name, "T");
                            inner
                        }
                        other => {
                            assert_eq!(*other, Param::Int(7));
                            break;
                        }
                    };
                    levels += 1;
                }
                assert_eq!(levels, LIMIT - 1);
                assert!(matches!(
                    parse(&nested(LIMIT), LIMIT),
                    Err(StepReadError::NestingTooDeep { limit: LIMIT, .. })
                ));
                // A typed parameter takes exactly one value at any depth.
                let two = nested(10).replacen('7', "7,8", 1);
                assert!(matches!(
                    parse(&two, LIMIT),
                    Err(StepReadError::Syntax {
                        expected: "one value in typed parameter",
                        ..
                    })
                ));
            })
            .expect("thread starts");
        reader.join().expect("parsed on a small stack");
    }

    #[test]
    fn rejects_malformed_input() {
        assert!(matches!(
            parse("ISO-10303-21;\nHEADER;\n", 8),
            Err(StepReadError::UnexpectedEnd { .. })
        ));
        assert!(matches!(
            parse(&wrap("#1 = A(1);\n#1 = B(2);"), 8),
            Err(StepReadError::DuplicateInstance { id: 1, line: 7 })
        ));
        let deep = format!("#1 = A({}{});", "(".repeat(40), ")".repeat(40));
        assert!(matches!(
            parse(&wrap(&deep), 16),
            Err(StepReadError::NestingTooDeep { limit: 16, .. })
        ));
        assert!(matches!(
            parse(&wrap("#1 = A(1 2);"), 8),
            Err(StepReadError::Syntax { line: 6, .. })
        ));
        assert!(matches!(
            parse(&wrap("#1 = A(99999999999999999999);"), 8),
            Err(StepReadError::NumberOutOfRange { .. })
        ));
        assert!(matches!(
            parse(&wrap("#1 = A(1.E999);"), 8),
            Err(StepReadError::NumberOutOfRange { .. })
        ));
        assert!(matches!(
            parse(&wrap("#1 = A('x);"), 8),
            Err(StepReadError::UnexpectedEnd { .. })
        ));
        assert!(matches!(
            parse(&wrap("#1 = A(\u{e9});"), 8),
            Err(StepReadError::Syntax { .. })
        ));
    }
}
