//! Named configurations: sets of parameter overrides kept with a document.
//!
//! A configuration changes parameter expressions and nothing else, so the
//! members of a part family (`M6`, `M8`, ...) share one history and one set
//! of persistent names. [`Document::configured`] is the document a
//! configuration describes; regenerating those with one
//! [`crate::Regenerator`] rebuilds only what differs between them.

use crate::document::{DocError, Document};
use crate::expr::{Expr, ExprError};
use crate::params::ParamError;

/// Maximum number of configurations in one document.
pub const MAX_CONFIGURATIONS: usize = 1000;

/// One named set of parameter overrides.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Configuration {
    name: String,
    overrides: Vec<(String, Expr)>,
}

impl Configuration {
    /// Name, unique in the document.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Overridden parameters with their expressions, in the order they were
    /// first set.
    pub fn overrides(&self) -> &[(String, Expr)] {
        &self.overrides
    }

    /// Whether the configuration overrides `parameter` or refers to it.
    pub(crate) fn mentions(&self, parameter: &str) -> bool {
        self.overrides
            .iter()
            .any(|(name, expr)| name == parameter || expr.references_name(parameter))
    }

    /// Follow the renaming of a parameter.
    pub(crate) fn rename(&mut self, old: &str, new: &str) -> Result<(), ExprError> {
        for (name, expr) in &mut self.overrides {
            if name == old {
                new.clone_into(name);
            }
            *expr = expr.rename(old, new)?;
        }
        Ok(())
    }
}

impl Document {
    /// Configurations in declaration order.
    pub fn configurations(&self) -> &[Configuration] {
        &self.configurations
    }

    /// One configuration by name.
    pub fn configuration(&self, name: &str) -> Option<&Configuration> {
        self.configurations.iter().find(|c| c.name == name)
    }

    /// Add a configuration that overrides nothing yet.
    pub fn add_configuration(&mut self, name: &str) -> Result<(), DocError> {
        if self.configuration(name).is_some() {
            return Err(DocError::DuplicateConfiguration(name.to_owned()));
        }
        if self.configurations.len() >= MAX_CONFIGURATIONS {
            return Err(DocError::TooManyConfigurations);
        }
        self.configurations.push(Configuration {
            name: name.to_owned(),
            overrides: Vec::new(),
        });
        Ok(())
    }

    /// Remove a configuration and return it.
    pub fn remove_configuration(&mut self, name: &str) -> Result<Configuration, DocError> {
        let index = self.configurations.iter().position(|c| c.name == name);
        match index {
            Some(index) => Ok(self.configurations.remove(index)),
            None => Err(DocError::UnknownConfiguration(name.to_owned())),
        }
    }

    /// Set the expression an existing parameter has in a configuration.
    pub fn set_override(
        &mut self,
        configuration: &str,
        parameter: &str,
        source: &str,
    ) -> Result<(), DocError> {
        if self.parameters.get(parameter).is_none() {
            return Err(ParamError::NotFound(parameter.to_owned()).into());
        }
        let expr = Expr::parse(source).map_err(|error| ParamError::Syntax {
            name: parameter.to_owned(),
            error,
        })?;
        let found = self.find_configuration(configuration)?;
        match found.overrides.iter_mut().find(|(n, _)| n == parameter) {
            Some((_, slot)) => *slot = expr,
            None => found.overrides.push((parameter.to_owned(), expr)),
        }
        Ok(())
    }

    /// Drop a parameter's override from a configuration; the parameter has
    /// the document's own expression there again. Whether there was one.
    pub fn clear_override(
        &mut self,
        configuration: &str,
        parameter: &str,
    ) -> Result<bool, DocError> {
        let found = self.find_configuration(configuration)?;
        let before = found.overrides.len();
        found.overrides.retain(|(name, _)| name != parameter);
        Ok(found.overrides.len() < before)
    }

    /// The document with the overrides of `configuration` applied to its
    /// parameters.
    pub fn configured(&self, configuration: &str) -> Result<Document, DocError> {
        let overrides = &self
            .configuration(configuration)
            .ok_or_else(|| DocError::UnknownConfiguration(configuration.to_owned()))?
            .overrides;
        let mut document = self.clone();
        for (name, expr) in overrides {
            document.set_parameter(name, expr.source())?;
        }
        Ok(document)
    }

    fn find_configuration(&mut self, name: &str) -> Result<&mut Configuration, DocError> {
        self.configurations
            .iter_mut()
            .find(|c| c.name == name)
            .ok_or_else(|| DocError::UnknownConfiguration(name.to_owned()))
    }
}
