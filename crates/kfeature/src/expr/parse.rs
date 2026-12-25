//! Precedence-climbing expression parser with an explicit stack.

use super::lex::{Tok, Token, tokenize};
use super::{BinOp, ExprError, ExprErrorKind, Func, MAX_DEPTH, MAX_SOURCE_LEN, Node, Unit};

/// Parse a complete expression to its postfix program.
pub(super) fn parse(source: &str) -> Result<Vec<Node>, ExprError> {
    if source.len() > MAX_SOURCE_LEN {
        return Err(ExprError {
            kind: ExprErrorKind::TooLong,
            column: 1,
        });
    }
    let tokens = tokenize(source)?;
    if tokens.is_empty() {
        return Err(ExprError {
            kind: ExprErrorKind::Empty,
            column: 1,
        });
    }
    let end_column = source.chars().count() + 1;
    let mut parser = Parser {
        tokens,
        pos: 0,
        end_column,
        frames: Vec::new(),
        out: Vec::new(),
    };
    parser.run()?;
    if let Some(token) = parser.peek() {
        return Err(ExprError {
            kind: ExprErrorKind::TrailingInput(token.tok.describe()),
            column: token.column,
        });
    }
    Ok(parser.out)
}

/// A construct whose operand is being read.
enum Frame {
    /// Operators of precedence at least `min_prec`; `pending` waits for its
    /// right operand.
    Binary {
        min_prec: u8,
        depth: usize,
        pending: Option<BinOp>,
    },
    /// A minus sign.
    Neg,
    /// A parenthesis.
    Paren,
    /// The arguments of a call.
    Call {
        func: Func,
        args: usize,
        depth: usize,
        column: usize,
    },
}

struct Parser {
    tokens: Vec<Token>,
    pos: usize,
    end_column: usize,
    frames: Vec<Frame>,
    out: Vec<Node>,
}

const PREC_ADD: u8 = 1;
const PREC_MUL: u8 = 2;
const PREC_POW: u8 = 3;

fn binop(tok: &Tok) -> Option<(BinOp, u8, bool)> {
    match tok {
        Tok::Plus => Some((BinOp::Add, PREC_ADD, false)),
        Tok::Minus => Some((BinOp::Sub, PREC_ADD, false)),
        Tok::Star => Some((BinOp::Mul, PREC_MUL, false)),
        Tok::Slash => Some((BinOp::Div, PREC_MUL, false)),
        Tok::Caret => Some((BinOp::Pow, PREC_POW, true)),
        _ => None,
    }
}

impl Parser {
    fn peek(&self) -> Option<&Token> {
        self.tokens.get(self.pos)
    }

    fn peek_tok(&self, offset: usize) -> Option<&Tok> {
        self.tokens.get(self.pos + offset).map(|token| &token.tok)
    }

    fn next(&mut self) -> Result<Token, ExprError> {
        let token = self.tokens.get(self.pos).cloned().ok_or(ExprError {
            kind: ExprErrorKind::UnexpectedEnd,
            column: self.end_column,
        })?;
        self.pos += 1;
        Ok(token)
    }

    fn check_depth(&self, depth: usize, column: usize) -> Result<(), ExprError> {
        if depth > MAX_DEPTH {
            Err(ExprError {
                kind: ExprErrorKind::TooDeep,
                column,
            })
        } else {
            Ok(())
        }
    }

    fn run(&mut self) -> Result<(), ExprError> {
        self.operand(0, 0)?;
        while let Some(frame) = self.frames.pop() {
            self.resume(frame)?;
        }
        Ok(())
    }

    /// Open an operator context at `depth` and read its first operand down
    /// to a literal, name, or the next context. A sign binds looser than `^`
    /// (`-2^2 == -4`) and tighter than `*`.
    fn operand(&mut self, mut min_prec: u8, mut depth: usize) -> Result<(), ExprError> {
        loop {
            let column = self.peek().map_or(self.end_column, |token| token.column);
            self.check_depth(depth + 1, column)?;
            self.frames.push(Frame::Binary {
                min_prec,
                depth,
                pending: None,
            });
            (min_prec, depth) = match self.peek_tok(0) {
                Some(sign @ (Tok::Minus | Tok::Plus)) => {
                    if *sign == Tok::Minus {
                        self.frames.push(Frame::Neg);
                    }
                    self.pos += 1;
                    (PREC_POW, depth + 2)
                }
                _ => match self.primary(depth + 2)? {
                    Some(inner) => (0, inner),
                    None => return Ok(()),
                },
            };
        }
    }

    /// Continue `frame` after its operand was written out.
    fn resume(&mut self, frame: Frame) -> Result<(), ExprError> {
        match frame {
            Frame::Neg => self.out.push(Node::Neg),
            Frame::Paren => self.expect_rparen()?,
            Frame::Binary {
                min_prec,
                depth,
                pending,
            } => {
                self.out.extend(pending.map(Node::Binary));
                if let Some((op, prec, right_assoc)) = self.peek_tok(0).and_then(binop)
                    && prec >= min_prec
                {
                    self.pos += 1;
                    self.frames.push(Frame::Binary {
                        min_prec,
                        depth,
                        pending: Some(op),
                    });
                    self.operand(if right_assoc { prec } else { prec + 1 }, depth + 1)?;
                }
            }
            Frame::Call {
                func,
                args,
                depth,
                column,
            } => {
                if self.peek_tok(0) == Some(&Tok::Comma) {
                    self.pos += 1;
                    self.frames.push(Frame::Call {
                        func,
                        args: args + 1,
                        depth,
                        column,
                    });
                    return self.operand(0, depth);
                }
                self.expect_rparen()?;
                let (min, max) = func.arity();
                if args < min || max.is_some_and(|max| args > max) {
                    return Err(ExprError {
                        kind: ExprErrorKind::Arity { func, found: args },
                        column,
                    });
                }
                self.out.push(Node::Call { func, args });
            }
        }
        Ok(())
    }

    /// Read a literal or name, or open a parenthesis or call and return the
    /// depth of its content.
    fn primary(&mut self, depth: usize) -> Result<Option<usize>, ExprError> {
        let token = self.next()?;
        let node = match token.tok.clone() {
            Tok::Number(value) => {
                if let (Some(Tok::Ident(name)), next) = (self.peek_tok(0), self.peek_tok(1))
                    && let Some(unit) = Unit::from_name(name)
                    && next != Some(&Tok::LParen)
                {
                    self.pos += 1;
                    Node::Number(unit.to_base(value))
                } else {
                    Node::Number(value)
                }
            }
            Tok::Ident(name) if self.peek_tok(0) == Some(&Tok::LParen) => {
                let func = Func::from_name(&name).ok_or(ExprError {
                    kind: ExprErrorKind::UnknownFunction(name),
                    column: token.column,
                })?;
                self.pos += 1;
                self.frames.push(Frame::Call {
                    func,
                    args: 1,
                    depth: depth + 1,
                    column: token.column,
                });
                return Ok(Some(depth + 1));
            }
            Tok::Ident(name) if name == "pi" => Node::Pi,
            Tok::Ident(name) if super::is_reserved(&name) => {
                return Err(ExprError {
                    kind: ExprErrorKind::ReservedName(name),
                    column: token.column,
                });
            }
            Tok::Ident(name) => Node::Param {
                name,
                start: token.start,
                end: token.end,
            },
            Tok::LParen => {
                self.frames.push(Frame::Paren);
                return Ok(Some(depth + 1));
            }
            other => {
                return Err(ExprError {
                    kind: ExprErrorKind::UnexpectedToken(other.describe()),
                    column: token.column,
                });
            }
        };
        self.out.push(node);
        Ok(None)
    }

    fn expect_rparen(&mut self) -> Result<(), ExprError> {
        let token = self.next()?;
        if token.tok == Tok::RParen {
            Ok(())
        } else {
            Err(ExprError {
                kind: ExprErrorKind::UnexpectedToken(token.tok.describe()),
                column: token.column,
            })
        }
    }
}
