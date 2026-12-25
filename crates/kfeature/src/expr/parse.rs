//! Precedence-climbing expression parser.

use super::lex::{Tok, Token, tokenize};
use super::{Ast, BinOp, ExprError, ExprErrorKind, Func, MAX_DEPTH, MAX_SOURCE_LEN, Unit};

/// Parse a complete expression.
pub(super) fn parse(source: &str) -> Result<Ast, ExprError> {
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
    };
    let ast = parser.binary(0, 0)?;
    if let Some(token) = parser.peek() {
        return Err(ExprError {
            kind: ExprErrorKind::TrailingInput(token.tok.describe()),
            column: token.column,
        });
    }
    Ok(ast)
}

struct Parser {
    tokens: Vec<Token>,
    pos: usize,
    end_column: usize,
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

    /// Precedence climbing over binary operators with precedence at least
    /// `min_prec`.
    fn binary(&mut self, min_prec: u8, depth: usize) -> Result<Ast, ExprError> {
        let column = self.peek().map_or(self.end_column, |token| token.column);
        self.check_depth(depth, column)?;
        let mut lhs = self.unary(depth + 1)?;
        while let Some((op, prec, right_assoc)) = self.peek_tok(0).and_then(binop) {
            if prec < min_prec {
                break;
            }
            self.pos += 1;
            let next_min = if right_assoc { prec } else { prec + 1 };
            let rhs = self.binary(next_min, depth + 1)?;
            lhs = Ast::Binary(op, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    /// Unary sign binds looser than `^` (`-2^2 == -4`) and tighter than `*`.
    fn unary(&mut self, depth: usize) -> Result<Ast, ExprError> {
        let column = self.peek().map_or(self.end_column, |token| token.column);
        self.check_depth(depth, column)?;
        match self.peek_tok(0) {
            Some(Tok::Minus) => {
                self.pos += 1;
                let operand = self.binary(PREC_POW, depth + 1)?;
                Ok(Ast::Neg(Box::new(operand)))
            }
            Some(Tok::Plus) => {
                self.pos += 1;
                self.binary(PREC_POW, depth + 1)
            }
            _ => self.primary(depth + 1),
        }
    }

    fn primary(&mut self, depth: usize) -> Result<Ast, ExprError> {
        let token = self.next()?;
        match token.tok.clone() {
            Tok::Number(value) => {
                if let (Some(Tok::Ident(name)), next) = (self.peek_tok(0), self.peek_tok(1))
                    && let Some(unit) = Unit::from_name(name)
                    && next != Some(&Tok::LParen)
                {
                    self.pos += 1;
                    return Ok(Ast::Number(unit.to_base(value)));
                }
                Ok(Ast::Number(value))
            }
            Tok::Ident(name) => self.identifier(name, &token, depth),
            Tok::LParen => {
                let inner = self.binary(0, depth + 1)?;
                self.expect_rparen()?;
                Ok(inner)
            }
            other => Err(ExprError {
                kind: ExprErrorKind::UnexpectedToken(other.describe()),
                column: token.column,
            }),
        }
    }

    fn identifier(&mut self, name: String, token: &Token, depth: usize) -> Result<Ast, ExprError> {
        if self.peek_tok(0) == Some(&Tok::LParen) {
            let func = Func::from_name(&name).ok_or(ExprError {
                kind: ExprErrorKind::UnknownFunction(name.clone()),
                column: token.column,
            })?;
            self.pos += 1;
            let mut args = vec![self.binary(0, depth + 1)?];
            while self.peek_tok(0) == Some(&Tok::Comma) {
                self.pos += 1;
                args.push(self.binary(0, depth + 1)?);
            }
            self.expect_rparen()?;
            let (min, max) = func.arity();
            if args.len() < min || max.is_some_and(|max| args.len() > max) {
                return Err(ExprError {
                    kind: ExprErrorKind::Arity {
                        func,
                        found: args.len(),
                    },
                    column: token.column,
                });
            }
            return Ok(Ast::Call(func, args));
        }
        if name == "pi" {
            return Ok(Ast::Pi);
        }
        if super::is_reserved(&name) {
            return Err(ExprError {
                kind: ExprErrorKind::ReservedName(name),
                column: token.column,
            });
        }
        Ok(Ast::Param {
            name,
            start: token.start,
            end: token.end,
        })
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
