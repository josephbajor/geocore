//! Minimal s-expression reader and canonical printer.

use super::{ParseError, ParseErrorKind};

/// Maximum list nesting accepted by the reader.
pub const MAX_NESTING: usize = 64;

/// Source position (1-based line and character column).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Pos {
    /// Line.
    pub line: usize,
    /// Column.
    pub column: usize,
}

/// One s-expression node.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SExpr {
    /// Bare word (symbols and integers).
    Symbol(String, Pos),
    /// Quoted string.
    Str(String, Pos),
    /// Parenthesized list.
    List(Vec<SExpr>, Pos),
}

impl SExpr {
    /// Position of the node's first character.
    pub const fn pos(&self) -> Pos {
        match self {
            SExpr::Symbol(_, pos) | SExpr::Str(_, pos) | SExpr::List(_, pos) => *pos,
        }
    }

    /// Short description for error messages.
    pub fn describe(&self) -> String {
        match self {
            SExpr::Symbol(text, _) => text.clone(),
            SExpr::Str(text, _) => format!("{text:?}"),
            SExpr::List(items, _) => match items.first() {
                Some(SExpr::Symbol(head, _)) => format!("({head} ...)"),
                _ => "(...)".to_owned(),
            },
        }
    }
}

/// Symbol node (writer side; position unused).
pub fn sym(text: &str) -> SExpr {
    SExpr::Symbol(text.to_owned(), Pos { line: 0, column: 0 })
}

/// String node (writer side).
pub fn string(text: &str) -> SExpr {
    SExpr::Str(text.to_owned(), Pos { line: 0, column: 0 })
}

/// List node (writer side).
pub fn list(items: Vec<SExpr>) -> SExpr {
    SExpr::List(items, Pos { line: 0, column: 0 })
}

fn is_symbol_char(c: char) -> bool {
    c.is_ascii_alphanumeric() || matches!(c, '-' | '+' | '_' | '.')
}

struct Reader<'a> {
    chars: core::iter::Peekable<core::str::Chars<'a>>,
    pos: Pos,
}

impl Reader<'_> {
    fn bump(&mut self) -> Option<char> {
        let c = self.chars.next()?;
        if c == '\n' {
            self.pos.line += 1;
            self.pos.column = 1;
        } else {
            self.pos.column += 1;
        }
        Some(c)
    }

    fn error(&self, kind: ParseErrorKind, at: Pos) -> ParseError {
        ParseError {
            kind,
            line: at.line,
            column: at.column,
        }
    }

    fn skip_space(&mut self) {
        while let Some(&c) = self.chars.peek() {
            if c == ';' {
                while self.chars.peek().is_some_and(|&c| c != '\n') {
                    self.bump();
                }
            } else if c.is_whitespace() {
                self.bump();
            } else {
                break;
            }
        }
    }

    /// Read one node; iterative over list nesting with an explicit stack.
    fn node(&mut self) -> Result<Option<SExpr>, ParseError> {
        let mut stack: Vec<(Vec<SExpr>, Pos)> = Vec::new();
        loop {
            self.skip_space();
            let start = self.pos;
            let Some(&c) = self.chars.peek() else {
                return match stack.last() {
                    Some((_, open)) => Err(self.error(ParseErrorKind::UnclosedList, *open)),
                    None => Ok(None),
                };
            };
            let item = match c {
                '(' => {
                    self.bump();
                    if stack.len() >= MAX_NESTING {
                        return Err(self.error(ParseErrorKind::TooDeep, start));
                    }
                    stack.push((Vec::new(), start));
                    continue;
                }
                ')' => {
                    self.bump();
                    let Some((items, open)) = stack.pop() else {
                        return Err(self.error(ParseErrorKind::UnbalancedClose, start));
                    };
                    SExpr::List(items, open)
                }
                '"' => self.string(start)?,
                c if is_symbol_char(c) => {
                    let mut text = String::new();
                    while let Some(&c) = self.chars.peek() {
                        if !is_symbol_char(c) {
                            break;
                        }
                        text.push(c);
                        self.bump();
                    }
                    SExpr::Symbol(text, start)
                }
                other => return Err(self.error(ParseErrorKind::UnexpectedChar(other), start)),
            };
            match stack.last_mut() {
                Some((items, _)) => items.push(item),
                None => return Ok(Some(item)),
            }
        }
    }

    fn string(&mut self, start: Pos) -> Result<SExpr, ParseError> {
        self.bump();
        let mut text = String::new();
        loop {
            let at = self.pos;
            match self.bump() {
                None => return Err(self.error(ParseErrorKind::UnterminatedString, start)),
                Some('"') => return Ok(SExpr::Str(text, start)),
                Some('\\') => match self.bump() {
                    Some('"') => text.push('"'),
                    Some('\\') => text.push('\\'),
                    Some('n') => text.push('\n'),
                    Some('t') => text.push('\t'),
                    Some('r') => text.push('\r'),
                    Some('u') => text.push(self.unicode_escape(at)?),
                    _ => return Err(self.error(ParseErrorKind::BadEscape, at)),
                },
                Some(c) => text.push(c),
            }
        }
    }

    fn unicode_escape(&mut self, at: Pos) -> Result<char, ParseError> {
        if self.bump() != Some('{') {
            return Err(self.error(ParseErrorKind::BadEscape, at));
        }
        let mut hex = String::new();
        loop {
            match self.bump() {
                Some('}') => break,
                Some(c) if c.is_ascii_hexdigit() && hex.len() < 6 => hex.push(c),
                _ => return Err(self.error(ParseErrorKind::BadEscape, at)),
            }
        }
        u32::from_str_radix(&hex, 16)
            .ok()
            .and_then(char::from_u32)
            .ok_or_else(|| self.error(ParseErrorKind::BadEscape, at))
    }
}

/// Read every top-level node of `text`.
pub fn read_all(text: &str) -> Result<Vec<SExpr>, ParseError> {
    let mut reader = Reader {
        chars: text.chars().peekable(),
        pos: Pos { line: 1, column: 1 },
    };
    let mut out = Vec::new();
    while let Some(node) = reader.node()? {
        out.push(node);
    }
    Ok(out)
}

fn escape(text: &str, out: &mut String) {
    out.push('"');
    for c in text.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\t' => out.push_str("\\t"),
            '\r' => out.push_str("\\r"),
            c if (c as u32) < 0x20 || c == '\u{7f}' => {
                out.push_str(&format!("\\u{{{:x}}}", c as u32));
            }
            c => out.push(c),
        }
    }
    out.push('"');
}

fn inline(node: &SExpr, out: &mut String) {
    match node {
        SExpr::Symbol(text, _) => out.push_str(text),
        SExpr::Str(text, _) => escape(text, out),
        SExpr::List(items, _) => {
            out.push('(');
            for (i, item) in items.iter().enumerate() {
                if i > 0 {
                    out.push(' ');
                }
                inline(item, out);
            }
            out.push(')');
        }
    }
}

/// Line width up to which a list is printed on one line.
const WIDTH: usize = 88;

/// Canonical print: a list fits on one line when its inline form (plus
/// indentation) is at most `WIDTH` characters; otherwise its head and
/// leading atoms stay on the first line and each list child goes on its own
/// indented line.
pub fn print(node: &SExpr, indent: usize, out: &mut String) {
    let mut flat = String::new();
    inline(node, &mut flat);
    let SExpr::List(items, _) = node else {
        out.push_str(&flat);
        return;
    };
    if indent + flat.chars().count() <= WIDTH {
        out.push_str(&flat);
        return;
    }
    out.push('(');
    let mut first_list = items.len();
    for (i, item) in items.iter().enumerate() {
        if matches!(item, SExpr::List(..)) {
            first_list = i;
            break;
        }
        if i > 0 {
            out.push(' ');
        }
        inline(item, out);
    }
    for item in items.iter().skip(first_list) {
        out.push('\n');
        out.push_str(&" ".repeat(indent + 2));
        print(item, indent + 2, out);
    }
    out.push(')');
}
