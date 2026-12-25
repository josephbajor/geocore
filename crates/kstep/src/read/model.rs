//! Typed access to parsed instances: reference resolution with "visited"
//! bookkeeping and parameter accessors that turn shape mismatches into typed
//! errors naming the instance.

use std::cell::RefCell;
use std::collections::BTreeSet;

use crate::error::{At, StepReadError};
use crate::part21::{Body, Exchange, Instance, Param, Record};

/// The parsed file plus the set of instances the reader has consulted.
pub(crate) struct Model<'a> {
    pub ex: &'a Exchange,
    visited: RefCell<BTreeSet<u64>>,
}

/// One record of an instance together with where it is.
#[derive(Clone, Copy)]
pub(crate) struct Rec<'a> {
    pub at: At,
    pub rec: &'a Record,
}

impl<'a> Model<'a> {
    pub fn new(ex: &'a Exchange) -> Self {
        Model {
            ex,
            visited: RefCell::new(BTreeSet::new()),
        }
    }

    /// Location of an instance (line 0 when it does not exist).
    pub fn at(&self, id: u64) -> At {
        At {
            id,
            line: self.ex.data.get(&id).map_or(0, |i| i.line),
        }
    }

    /// The instance `id`, referenced from `from`.
    pub fn inst(&self, id: u64, from: At) -> Result<&'a Instance, StepReadError> {
        let inst = self
            .ex
            .data
            .get(&id)
            .ok_or(StepReadError::MissingInstance {
                id,
                referenced_by: from,
            })?;
        self.visited.borrow_mut().insert(id);
        Ok(inst)
    }

    /// The simple instance `id`; complex instances are unsupported here.
    pub fn simple(&self, id: u64, from: At) -> Result<Rec<'a>, StepReadError> {
        let inst = self.inst(id, from)?;
        let at = self.at(id);
        match &inst.body {
            Body::Simple(rec) => Ok(Rec { at, rec }),
            Body::Complex(_) => Err(StepReadError::Unsupported {
                at,
                entity: inst.type_name(),
            }),
        }
    }

    /// The simple instance `id`, without marking it as consulted.
    pub fn peek(&self, id: u64) -> Result<Rec<'a>, StepReadError> {
        let at = self.at(id);
        match self.ex.data.get(&id).map(|i| &i.body) {
            Some(Body::Simple(rec)) => Ok(Rec { at, rec }),
            Some(Body::Complex(_)) => Err(StepReadError::Unsupported {
                at,
                entity: self.type_name(id),
            }),
            None => Err(StepReadError::MissingInstance {
                id,
                referenced_by: at,
            }),
        }
    }

    /// Entity name of an instance (partial names of a complex one joined by
    /// `+`).
    pub fn type_name(&self, id: u64) -> String {
        self.ex
            .data
            .get(&id)
            .map_or(String::new(), |i| i.type_name())
    }

    /// Mark an instance as consulted without resolving it.
    pub fn touch(&self, id: u64) {
        self.visited.borrow_mut().insert(id);
    }

    /// Whether an instance has been consulted.
    pub fn is_visited(&self, id: u64) -> bool {
        self.visited.borrow().contains(&id)
    }

    /// Instances never consulted, counted by type name.
    pub fn unvisited(&self) -> Vec<(String, usize)> {
        let visited = self.visited.borrow();
        let mut counts: std::collections::BTreeMap<String, usize> = Default::default();
        for (id, inst) in &self.ex.data {
            if !visited.contains(id) {
                *counts.entry(inst.type_name()).or_default() += 1;
            }
        }
        counts.into_iter().collect()
    }
}

impl<'a> Rec<'a> {
    pub fn name(&self) -> &'a str {
        &self.rec.name
    }

    fn type_error(&self, index: usize, expected: &'static str) -> StepReadError {
        StepReadError::WrongParameterType {
            at: self.at,
            entity: self.rec.name.clone(),
            index,
            expected,
        }
    }

    /// Require exactly `n` parameters.
    pub fn arity(&self, n: usize) -> Result<(), StepReadError> {
        if self.rec.params.len() == n {
            Ok(())
        } else {
            Err(StepReadError::WrongParameterCount {
                at: self.at,
                entity: self.rec.name.clone(),
                expected: n,
                found: self.rec.params.len(),
            })
        }
    }

    pub fn get(&self, i: usize) -> Result<&'a Param, StepReadError> {
        self.rec
            .params
            .get(i)
            .ok_or(StepReadError::WrongParameterCount {
                at: self.at,
                entity: self.rec.name.clone(),
                expected: i + 1,
                found: self.rec.params.len(),
            })
    }

    pub fn reference(&self, i: usize) -> Result<u64, StepReadError> {
        match self.get(i)? {
            Param::Ref(id) => Ok(*id),
            _ => Err(self.type_error(i, "an instance reference")),
        }
    }

    /// A reference or `$`.
    pub fn opt_reference(&self, i: usize) -> Result<Option<u64>, StepReadError> {
        match self.get(i)? {
            Param::Ref(id) => Ok(Some(*id)),
            Param::Unset => Ok(None),
            _ => Err(self.type_error(i, "an instance reference or $")),
        }
    }

    pub fn real(&self, i: usize) -> Result<f64, StepReadError> {
        number(self.get(i)?).ok_or(self.type_error(i, "a number"))
    }

    pub fn string(&self, i: usize) -> Result<&'a str, StepReadError> {
        match self.get(i)? {
            Param::Str(s) => Ok(s),
            Param::Unset => Ok(""),
            _ => Err(self.type_error(i, "a string")),
        }
    }

    pub fn boolean(&self, i: usize) -> Result<bool, StepReadError> {
        match self.get(i)? {
            Param::Enum(e) if e == "T" => Ok(true),
            Param::Enum(e) if e == "F" => Ok(false),
            _ => Err(self.type_error(i, "a boolean .T./.F.")),
        }
    }

    pub fn enumeration(&self, i: usize) -> Result<Option<&'a str>, StepReadError> {
        match self.get(i)? {
            Param::Enum(e) => Ok(Some(e.as_str())),
            Param::Unset => Ok(None),
            _ => Err(self.type_error(i, "an enumeration or $")),
        }
    }

    pub fn list(&self, i: usize) -> Result<&'a [Param], StepReadError> {
        match self.get(i)? {
            Param::List(items) => Ok(items),
            _ => Err(self.type_error(i, "a list")),
        }
    }

    /// A list whose members are all instance references.
    pub fn refs(&self, i: usize) -> Result<Vec<u64>, StepReadError> {
        self.list(i)?
            .iter()
            .map(|p| match p {
                Param::Ref(id) => Ok(*id),
                _ => Err(self.type_error(i, "a list of instance references")),
            })
            .collect()
    }

    /// A list of numbers.
    pub fn reals(&self, i: usize) -> Result<Vec<f64>, StepReadError> {
        self.list(i)?
            .iter()
            .map(|p| number(p).ok_or(self.type_error(i, "a list of numbers")))
            .collect()
    }
}

/// A numeric value: a real, an integer, or a typed number such as
/// `LENGTH_MEASURE(1.E-07)`.
pub(crate) fn number(p: &Param) -> Option<f64> {
    match p {
        Param::Real(v) => Some(*v),
        Param::Int(v) => Some(*v as f64),
        Param::Typed(_, inner) => match inner.as_ref() {
            Param::Real(v) => Some(*v),
            Param::Int(v) => Some(*v as f64),
            _ => None,
        },
        _ => None,
    }
}
