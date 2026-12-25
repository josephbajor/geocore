//! The products of a STEP document as plain data over opaque body IDs.

use std::collections::{BTreeMap, HashMap};

use kgeom::frame::Frame;
use kstep::DocumentError;

use crate::{BodyId, FaceId, PartId};

/// A colour as red, green and blue in `[0, 1]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepColour {
    rgb: [f64; 3],
}

impl StepColour {
    /// Construct a colour; components outside `[0, 1]` are refused on export.
    pub const fn new(red: f64, green: f64, blue: f64) -> Self {
        Self {
            rgb: [red, green, blue],
        }
    }

    /// Red, green and blue.
    pub const fn rgb(&self) -> [f64; 3] {
        self.rgb
    }
}

/// A body of a product with its name and colours.
#[derive(Debug, Clone, PartialEq)]
pub struct StepBody {
    /// The body.
    pub body: BodyId,
    /// Name of the solid; often empty.
    pub name: String,
    /// Colour of the whole body.
    pub colour: Option<StepColour>,
    /// Colours of single faces of the body; they go before the body's.
    pub face_colours: Vec<(FaceId, StepColour)>,
}

impl StepBody {
    /// A body without a name or colours.
    pub fn new(body: BodyId) -> Self {
        Self {
            body,
            name: String::new(),
            colour: None,
            face_colours: Vec::new(),
        }
    }
}

/// One occurrence of a product in another.
#[derive(Debug, Clone, PartialEq)]
pub struct StepComponent {
    /// Name of the occurrence.
    pub name: String,
    /// Index of the placed product in [`StepAssembly::products`].
    pub product: usize,
    /// Where the product's world frame goes in the coordinates of the product
    /// it is placed in.
    pub placement: Frame,
}

/// A part, an assembly, or both.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct StepProduct {
    /// Name of the product.
    pub name: String,
    /// Its own bodies, in its own coordinates.
    pub bodies: Vec<StepBody>,
    /// The products placed in it.
    pub components: Vec<StepComponent>,
}

impl StepProduct {
    /// The part holding the product's bodies; `None` for a pure assembly.
    ///
    /// Import gives every product with solids a part of its own.
    pub fn part(&self) -> Option<PartId> {
        self.bodies.first().map(|b| b.body.part().clone())
    }
}

/// Products referring to each other by index. A product used by several
/// components is held once.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct StepAssembly {
    /// The products.
    pub products: Vec<StepProduct>,
}

/// A product as it occurs in a whole assembly.
#[derive(Debug, Clone, PartialEq)]
pub struct StepInstance {
    /// Index of the product.
    pub product: usize,
    /// Index of the root product it hangs from.
    pub root: usize,
    /// Component indices followed from the root; empty for the root itself.
    pub path: Vec<usize>,
    /// Where the product's world frame goes in the root's coordinates.
    pub placement: Frame,
}

/// Why the products of a [`StepAssembly`] do not form a tree of instances.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StepAssemblyFault {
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
    /// The placements on the way to a component do not compose to a frame.
    Placement {
        /// The assembly.
        product: usize,
        /// The component in it.
        component: usize,
    },
}

impl StepAssemblyFault {
    pub(super) fn of(error: &DocumentError) -> Option<Self> {
        Some(match *error {
            DocumentError::MissingProduct { product, component } => {
                Self::MissingProduct { product, component }
            }
            DocumentError::Cycle { product } => Self::Cycle { product },
            DocumentError::TooDeep { limit } => Self::TooDeep { limit },
            DocumentError::TooManyInstances { limit } => Self::TooManyInstances { limit },
            DocumentError::Placement { product, component } => {
                Self::Placement { product, component }
            }
            _ => return None,
        })
    }
}

impl core::fmt::Display for StepAssemblyFault {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match *self {
            Self::MissingProduct { product, component } => {
                write!(
                    f,
                    "component {component} of product {product} names no product"
                )
            }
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

impl std::error::Error for StepAssemblyFault {}

impl StepAssembly {
    /// Products that are not a component of another, ascending.
    pub fn roots(&self) -> Vec<usize> {
        self.structure().roots()
    }

    /// Every occurrence of every product, roots included, depth first in
    /// component order; at most `limit`.
    pub fn instances(&self, limit: usize) -> Result<Vec<StepInstance>, StepAssemblyFault> {
        let instances = self.structure().instances(limit).map_err(|error| {
            StepAssemblyFault::of(&error).unwrap_or(StepAssemblyFault::TooManyInstances { limit })
        })?;
        let of = |i: kstep::StepInstance| StepInstance {
            product: i.product,
            root: i.root,
            path: i.path,
            placement: i.placement,
        };
        Ok(instances.into_iter().map(of).collect())
    }

    /// The products and components without bodies.
    pub(super) fn structure(&self) -> kstep::StepDocument {
        let component = |c: &StepComponent| kstep::StepComponent {
            name: c.name.clone(),
            product: c.product,
            placement: c.placement,
        };
        let product = |p: &StepProduct| kstep::StepProduct {
            name: p.name.clone(),
            solids: Vec::new(),
            components: p.components.iter().map(component).collect(),
        };
        kstep::StepDocument {
            products: self.products.iter().map(product).collect(),
        }
    }
}

pub(super) const fn rgb(colour: StepColour) -> kstep::Rgb {
    kstep::Rgb(colour.rgb)
}

pub(super) const fn colour(rgb: kstep::Rgb) -> StepColour {
    StepColour { rgb: rgb.0 }
}

/// Face colours by place in the neutral form, `faces` being its faces in the
/// store; `Err` with a face that is not among them.
pub(super) fn by_index(
    body: &StepBody,
    faces: &[ktopo::entity::FaceId],
) -> Result<BTreeMap<usize, kstep::Rgb>, FaceId> {
    // Lookup only.
    let place: HashMap<_, usize> = faces.iter().enumerate().map(|(k, f)| (*f, k)).collect();
    let mut out = BTreeMap::new();
    for (face, colour) in &body.face_colours {
        match place.get(&face.raw()) {
            Some(k) if face.part() == body.body.part() => {
                out.insert(*k, rgb(*colour));
            }
            _ => return Err(face.clone()),
        }
    }
    Ok(out)
}
