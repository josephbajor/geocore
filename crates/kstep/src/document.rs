//! Products, their solids and their instances: a plain-value assembly tree.

use core::fmt;
use std::collections::BTreeMap;

use kgeom::frame::Frame;
use kmodel::brep::Brep;

use crate::read::placement::{MAX_ASSEMBLY_DEPTH, Rigid};

/// A colour; components in `[0, 1]` as a STEP `COLOUR_RGB` states them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rgb(pub [f64; 3]);

/// Products referring to each other by index. A product used by several
/// components is held once.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct StepDocument {
    /// The products.
    pub products: Vec<StepProduct>,
}

/// A part, an assembly, or both.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct StepProduct {
    /// `PRODUCT.name`.
    pub name: String,
    /// Its own solids, in its own coordinates (metres).
    pub solids: Vec<StepSolid>,
    /// The products placed in it.
    pub components: Vec<StepComponent>,
}

/// A solid with its presentation.
#[derive(Debug, Clone, PartialEq)]
pub struct StepSolid {
    /// Name of the solid's own entity.
    pub name: String,
    /// The solid: a form with exactly one solid.
    pub brep: Brep,
    /// Colour of the whole solid.
    pub colour: Option<Rgb>,
    /// Colours of single faces, by index in `brep.faces`; they go before the
    /// solid's.
    pub face_colours: BTreeMap<usize, Rgb>,
}

/// One occurrence of a product in another.
#[derive(Debug, Clone, PartialEq)]
pub struct StepComponent {
    /// Name of the occurrence.
    pub name: String,
    /// Index of the product placed.
    pub product: usize,
    /// Where the product's world frame goes in the assembly's coordinates.
    pub placement: Frame,
}

/// A product as it occurs in a whole document.
#[derive(Debug, Clone, PartialEq)]
pub struct StepInstance {
    /// The product.
    pub product: usize,
    /// The root product it hangs from.
    pub root: usize,
    /// Component indices followed from the root.
    pub path: Vec<usize>,
    /// Where the product's world frame goes in the root's coordinates.
    pub placement: Frame,
}

/// Why a document's product structure is unusable.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum DocumentError {
    /// A component names a product that does not exist.
    MissingProduct {
        /// The assembly.
        product: usize,
        /// The component in it.
        component: usize,
    },
    /// A product contains itself.
    Cycle {
        /// A product on the cycle.
        product: usize,
    },
    /// Assemblies nest deeper than the bound.
    TooDeep {
        /// The bound.
        limit: usize,
    },
    /// There are more instances than asked for.
    TooManyInstances {
        /// The bound.
        limit: usize,
    },
    /// A placement is not a usable frame.
    Placement {
        /// The assembly.
        product: usize,
        /// The component in it.
        component: usize,
    },
}

impl fmt::Display for DocumentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingProduct { product, component } => write!(
                f,
                "component {component} of product {product} names no product"
            ),
            Self::Cycle { product } => write!(f, "product {product} contains itself"),
            Self::TooDeep { limit } => write!(f, "assemblies nest deeper than {limit}"),
            Self::TooManyInstances { limit } => write!(f, "more than {limit} instances"),
            Self::Placement { product, component } => write!(
                f,
                "component {component} of product {product} has no usable placement"
            ),
        }
    }
}

impl std::error::Error for DocumentError {}

impl StepDocument {
    /// Products that are not a component of another, ascending.
    pub fn roots(&self) -> Vec<usize> {
        let mut used = vec![false; self.products.len()];
        for c in self.products.iter().flat_map(|p| &p.components) {
            if let Some(u) = used.get_mut(c.product) {
                *u = true;
            }
        }
        (0..used.len()).filter(|&i| !used[i]).collect()
    }

    /// Check indices, cycles and depth, in time linear in the document.
    pub fn check(&self) -> Result<(), DocumentError> {
        let mut parents = vec![0usize; self.products.len()];
        for (product, p) in self.products.iter().enumerate() {
            for (component, c) in p.components.iter().enumerate() {
                *parents
                    .get_mut(c.product)
                    .ok_or(DocumentError::MissingProduct { product, component })? += 1;
            }
        }
        // Take products whose assemblies are all taken.
        let mut ready: Vec<usize> = self.roots();
        let mut depth = vec![1usize; self.products.len()];
        while let Some(product) = ready.pop() {
            if depth[product] > MAX_ASSEMBLY_DEPTH {
                return Err(DocumentError::TooDeep {
                    limit: MAX_ASSEMBLY_DEPTH,
                });
            }
            for c in &self.products[product].components {
                depth[c.product] = depth[c.product].max(depth[product] + 1);
                parents[c.product] -= 1;
                if parents[c.product] == 0 {
                    ready.push(c.product);
                }
            }
        }
        match parents.iter().position(|&n| n > 0) {
            Some(product) => Err(DocumentError::Cycle { product }),
            None => Ok(()),
        }
    }

    /// Every occurrence of every product, roots included, depth first in
    /// component order; at most `limit`.
    pub fn instances(&self, limit: usize) -> Result<Vec<StepInstance>, DocumentError> {
        self.check()?;
        let mut out = Vec::new();
        for root in self.roots() {
            let mut stack = vec![(root, Vec::new(), Rigid::IDENTITY)];
            while let Some((product, path, motion)) = stack.pop() {
                if out.len() >= limit {
                    return Err(DocumentError::TooManyInstances { limit });
                }
                let placement = motion.to_frame().map_err(|_| DocumentError::Placement {
                    product: root,
                    component: path.first().copied().unwrap_or(0),
                })?;
                for (k, c) in self.products[product].components.iter().enumerate().rev() {
                    let mut path = path.clone();
                    path.push(k);
                    let motion = motion.then_after(&Rigid::from_frame(&c.placement));
                    stack.push((c.product, path, motion));
                }
                out.push(StepInstance {
                    product,
                    root,
                    path,
                    placement,
                });
            }
        }
        Ok(out)
    }
}

impl StepInstance {
    /// A solid of the instance's product, moved to where the instance is.
    /// `None` when the motion leaves the usable range.
    pub fn place(&self, brep: &Brep) -> Option<Brep> {
        Rigid::from_frame(&self.placement).apply(brep).ok()
    }
}
