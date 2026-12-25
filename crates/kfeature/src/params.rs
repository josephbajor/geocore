//! Ordered named parameters with dependency-ordered evaluation.

use std::collections::BTreeMap;
use std::fmt;

use crate::expr::{EvalError, Expr, ExprError, Scope, is_valid_identifier};

/// One named parameter.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Parameter {
    name: String,
    expr: Expr,
}

impl Parameter {
    /// Parameter name.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Defining expression, source kept verbatim.
    pub const fn expr(&self) -> &Expr {
        &self.expr
    }
}

/// Typed parameter-table failure.
#[derive(Debug, Clone, PartialEq)]
pub enum ParamError {
    /// The name is not a valid, non-reserved identifier.
    InvalidName(String),
    /// A parameter with this name already exists.
    Duplicate(String),
    /// No parameter with this name exists.
    NotFound(String),
    /// The expression does not parse.
    Syntax {
        /// Parameter whose expression failed.
        name: String,
        /// Syntax error.
        error: ExprError,
    },
    /// The parameter participates in a reference cycle. The cycle lists
    /// names in reference order, starting and ending with the same name.
    Cycle(Vec<String>),
    /// Evaluation of the parameter's own expression failed.
    Eval {
        /// Failing parameter.
        name: String,
        /// Evaluation error (unknown name, division by zero, ...).
        error: EvalError,
    },
    /// The table already holds [`MAX_PARAMETERS`] parameters.
    TooMany,
    /// Removal refused because other parameters or features reference it.
    Referenced {
        /// Parameter that was to be removed.
        name: String,
        /// Referencing parameter names and feature descriptions, sorted.
        by: Vec<String>,
    },
}

impl fmt::Display for ParamError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for ParamError {}

/// Maximum number of parameters in one table.
pub const MAX_PARAMETERS: usize = 1000;

/// Result of evaluating every parameter.
#[derive(Debug, Clone, PartialEq)]
pub struct Evaluation {
    /// Values of the parameters that evaluated, plus broken-parameter marks.
    pub scope: Scope,
    /// Failure per parameter that did not evaluate, keyed by name.
    pub errors: BTreeMap<String, ParamError>,
}

/// Ordered table of named parameters.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ParameterTable {
    params: Vec<Parameter>,
}

impl ParameterTable {
    /// Empty table.
    pub fn new() -> ParameterTable {
        ParameterTable::default()
    }

    /// Parameters in declaration order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &Parameter> {
        self.params.iter()
    }

    /// Number of parameters.
    pub fn len(&self) -> usize {
        self.params.len()
    }

    /// Whether the table is empty.
    pub fn is_empty(&self) -> bool {
        self.params.is_empty()
    }

    /// Look one parameter up.
    pub fn get(&self, name: &str) -> Option<&Parameter> {
        self.params.iter().find(|param| param.name == name)
    }

    /// Append a new parameter. References may name parameters declared
    /// later; cycles are reported at evaluation.
    pub fn insert(&mut self, name: &str, source: &str) -> Result<(), ParamError> {
        if !is_valid_identifier(name) {
            return Err(ParamError::InvalidName(name.to_owned()));
        }
        if self.get(name).is_some() {
            return Err(ParamError::Duplicate(name.to_owned()));
        }
        if self.params.len() >= MAX_PARAMETERS {
            return Err(ParamError::TooMany);
        }
        let expr = parse_for(name, source)?;
        self.params.push(Parameter {
            name: name.to_owned(),
            expr,
        });
        Ok(())
    }

    /// Replace the expression of an existing parameter.
    pub fn set(&mut self, name: &str, source: &str) -> Result<(), ParamError> {
        let expr = parse_for(name, source)?;
        let param = self
            .params
            .iter_mut()
            .find(|param| param.name == name)
            .ok_or_else(|| ParamError::NotFound(name.to_owned()))?;
        param.expr = expr;
        Ok(())
    }

    /// Names of parameters whose expressions reference `name`, sorted.
    pub fn referrers(&self, name: &str) -> Vec<String> {
        let mut by: Vec<String> = self
            .params
            .iter()
            .filter(|param| param.expr.references_name(name))
            .map(|param| param.name.clone())
            .collect();
        by.sort();
        by
    }

    /// Remove a parameter; refused while other parameters reference it.
    pub fn remove(&mut self, name: &str) -> Result<(), ParamError> {
        let index = self
            .params
            .iter()
            .position(|param| param.name == name)
            .ok_or_else(|| ParamError::NotFound(name.to_owned()))?;
        let by = self.referrers(name);
        if !by.is_empty() {
            return Err(ParamError::Referenced {
                name: name.to_owned(),
                by,
            });
        }
        self.params.remove(index);
        Ok(())
    }

    /// Rename a parameter and rewrite every reference in this table.
    pub fn rename(&mut self, old: &str, new: &str) -> Result<(), ParamError> {
        if !is_valid_identifier(new) {
            return Err(ParamError::InvalidName(new.to_owned()));
        }
        if old != new && self.get(new).is_some() {
            return Err(ParamError::Duplicate(new.to_owned()));
        }
        if self.get(old).is_none() {
            return Err(ParamError::NotFound(old.to_owned()));
        }
        let mut rewritten = Vec::with_capacity(self.params.len());
        for param in &self.params {
            let expr = param
                .expr
                .rename(old, new)
                .map_err(|error| ParamError::Syntax {
                    name: param.name.clone(),
                    error,
                })?;
            let name = if param.name == old {
                new.to_owned()
            } else {
                param.name.clone()
            };
            rewritten.push(Parameter { name, expr });
        }
        self.params = rewritten;
        Ok(())
    }

    /// Evaluate every parameter in dependency order.
    ///
    /// Parameters on a reference cycle fail with [`ParamError::Cycle`];
    /// parameters depending on failed ones fail with a
    /// [`EvalError::BrokenParameter`] evaluation error. Independent
    /// parameters still evaluate.
    pub fn evaluate(&self) -> Evaluation {
        let mut state = EvalState {
            params: self.params.iter().map(|p| (p.name(), p)).collect(),
            marks: BTreeMap::new(),
            path: Vec::new(),
            acyclic: Vec::new(),
            scope: Scope::new(),
            errors: BTreeMap::new(),
        };
        for param in &self.params {
            state.visit(param);
        }
        Evaluation {
            scope: state.scope,
            errors: state.errors,
        }
    }

    /// Evaluate every parameter, failing with the first error in name order.
    pub fn evaluate_strict(&self) -> Result<Scope, ParamError> {
        let evaluation = self.evaluate();
        match evaluation.errors.into_values().next() {
            Some(error) => Err(error),
            None => Ok(evaluation.scope),
        }
    }
}

fn parse_for(name: &str, source: &str) -> Result<Expr, ParamError> {
    Expr::parse(source).map_err(|error| ParamError::Syntax {
        name: name.to_owned(),
        error,
    })
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mark {
    /// On the path, at this position.
    Active(usize),
    Done,
}

/// One parameter on the path of the depth-first walk, with the references
/// still to be followed.
struct Visit<'a> {
    param: &'a Parameter,
    references: std::collections::btree_set::IntoIter<String>,
}

struct EvalState<'a> {
    params: BTreeMap<&'a str, &'a Parameter>,
    marks: BTreeMap<&'a str, Mark>,
    path: Vec<Visit<'a>>,
    /// Ascending path positions of the parameters on no recorded cycle.
    acyclic: Vec<usize>,
    scope: Scope,
    errors: BTreeMap<String, ParamError>,
}

impl<'a> EvalState<'a> {
    fn enter(&mut self, param: &'a Parameter) {
        let position = self.path.len();
        self.marks.insert(&param.name, Mark::Active(position));
        self.acyclic.push(position);
        self.path.push(Visit {
            param,
            references: param.expr.references().into_iter(),
        });
    }

    /// Depth-first post-order evaluation with an explicit path, so a chain
    /// of dependent parameters costs heap and not stack.
    fn visit(&mut self, param: &'a Parameter) {
        if self.marks.contains_key(param.name.as_str()) {
            return;
        }
        self.enter(param);
        while let Some(top) = self.path.last_mut() {
            let Some(reference) = top.references.next() else {
                let param = top.param;
                self.path.pop();
                self.acyclic.pop_if(|position| *position == self.path.len());
                self.finish(param);
                continue;
            };
            match self.marks.get(reference.as_str()) {
                Some(Mark::Active(start)) => self.record_cycle(*start),
                Some(Mark::Done) => {}
                None => {
                    if let Some(&next) = self.params.get(reference.as_str()) {
                        self.enter(next);
                    }
                }
            }
        }
    }

    /// Evaluate a parameter whose references are all settled.
    fn finish(&mut self, param: &'a Parameter) {
        let name = param.name.as_str();
        self.marks.insert(name, Mark::Done);
        if self.errors.contains_key(name) {
            self.scope.mark_broken(name);
            return;
        }
        match param.expr.eval(&self.scope) {
            Ok(value) => self.scope.set(name, value),
            Err(error) => {
                self.scope.mark_broken(name);
                self.errors.insert(
                    name.to_owned(),
                    ParamError::Eval {
                        name: name.to_owned(),
                        error,
                    },
                );
            }
        }
    }

    /// Record the cycle from path position `start` to the top for each
    /// member that is on no earlier one. Without such a member nothing is
    /// done, which bounds the work on densely cyclic tables.
    fn record_cycle(&mut self, start: usize) {
        let first = self.acyclic.partition_point(|position| *position < start);
        let members = self.acyclic.split_off(first);
        if members.is_empty() {
            return;
        }
        let names = |visit: &Visit<'a>| visit.param.name.clone();
        let mut cycle: Vec<String> = self.path.iter().skip(start).map(names).collect();
        cycle.extend(cycle.first().cloned());
        for visit in members.into_iter().filter_map(|i| self.path.get(i)) {
            self.errors
                .insert(names(visit), ParamError::Cycle(cycle.clone()));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dependency_order_is_independent_of_declaration_order() {
        let mut table = ParameterTable::new();
        table.insert("area", "w * h").unwrap();
        table.insert("w", "2 * h").unwrap();
        table.insert("h", "30 mm").unwrap();
        let scope = table.evaluate_strict().unwrap();
        assert_eq!(scope.get("h"), Some(0.03));
        assert_eq!(scope.get("w"), Some(0.06));
        assert_eq!(scope.get("area"), Some(0.06 * 0.03));
    }

    #[test]
    fn cycles_are_reported_and_independent_parameters_survive() {
        let mut table = ParameterTable::new();
        table.insert("a", "b + 1").unwrap();
        table.insert("b", "c * 2").unwrap();
        table.insert("c", "a").unwrap();
        table.insert("d", "a + 1").unwrap();
        table.insert("e", "5").unwrap();
        table.insert("s", "s").unwrap();
        let evaluation = table.evaluate();
        let cycle = vec!["a".to_owned(), "b".into(), "c".into(), "a".into()];
        for name in ["a", "b", "c"] {
            assert_eq!(
                evaluation.errors.get(name),
                Some(&ParamError::Cycle(cycle.clone()))
            );
        }
        assert_eq!(
            evaluation.errors.get("s"),
            Some(&ParamError::Cycle(vec!["s".into(), "s".into()]))
        );
        assert_eq!(
            evaluation.errors.get("d"),
            Some(&ParamError::Eval {
                name: "d".into(),
                error: EvalError::BrokenParameter("a".into()),
            })
        );
        assert_eq!(evaluation.scope.get("e"), Some(5.0));
        assert!(table.evaluate_strict().is_err());
    }

    #[test]
    fn unknown_reference_is_typed() {
        let mut table = ParameterTable::new();
        table.insert("a", "missing * 2").unwrap();
        assert_eq!(
            table.evaluate_strict(),
            Err(ParamError::Eval {
                name: "a".into(),
                error: EvalError::UnknownName("missing".into()),
            })
        );
    }

    #[test]
    fn insert_validation() {
        let mut table = ParameterTable::new();
        assert_eq!(
            table.insert("mm", "1"),
            Err(ParamError::InvalidName("mm".into()))
        );
        table.insert("x", "1").unwrap();
        assert_eq!(
            table.insert("x", "2"),
            Err(ParamError::Duplicate("x".into()))
        );
        assert!(matches!(
            table.insert("y", "1 +"),
            Err(ParamError::Syntax { .. })
        ));
        assert_eq!(
            table.set("nope", "1"),
            Err(ParamError::NotFound("nope".into()))
        );
    }

    #[test]
    fn rename_rewrites_references_and_removal_is_guarded() {
        let mut table = ParameterTable::new();
        table.insert("len", "100 mm").unwrap();
        table.insert("half", "len / 2").unwrap();
        table.insert("lenx", "len + lenx0").unwrap();
        table.insert("lenx0", "1").unwrap();
        table.rename("len", "length").unwrap();
        assert_eq!(table.get("half").unwrap().expr().source(), "length / 2");
        assert_eq!(table.get("lenx").unwrap().expr().source(), "length + lenx0");
        assert_eq!(table.get("length").unwrap().expr().source(), "100 mm");
        assert_eq!(table.evaluate_strict().unwrap().get("half"), Some(0.05));
        assert_eq!(
            table.remove("length"),
            Err(ParamError::Referenced {
                name: "length".into(),
                by: vec!["half".into(), "lenx".into()],
            })
        );
        table.remove("half").unwrap();
        assert_eq!(
            table.rename("lenx", "length"),
            Err(ParamError::Duplicate("length".into()))
        );
    }
}
