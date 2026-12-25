//! Borrowing accessors of the certificates that embed a complete family.
//!
//! A family certificate is 6.5 KiB. The by-value accessors copy it into the
//! caller's frame; these do not.

use super::{
    PersistentSkewCylinderFiniteWindowFamilyCertificate,
    PersistentSkewCylinderFiniteWindowFamilyMembershipCertificate,
    PersistentSkewCylinderFiniteWindowIsolatedPointCertificate,
    PersistentSkewCylinderFiniteWindowRootEventCertificate,
    PersistentSkewCylinderFiniteWindowThroughContactCertificate,
};

impl PersistentSkewCylinderFiniteWindowRootEventCertificate {
    /// [`Self::family`] without copying the certificate.
    pub const fn family_ref(&self) -> &PersistentSkewCylinderFiniteWindowFamilyCertificate {
        &self.family
    }
}

impl PersistentSkewCylinderFiniteWindowIsolatedPointCertificate {
    /// [`Self::family`] without copying the certificate.
    pub const fn family_ref(&self) -> &PersistentSkewCylinderFiniteWindowFamilyCertificate {
        &self.event.family
    }

    /// [`Self::event_certificate`] without copying the certificate.
    pub const fn event_certificate_ref(
        &self,
    ) -> &PersistentSkewCylinderFiniteWindowRootEventCertificate {
        &self.event
    }
}

impl PersistentSkewCylinderFiniteWindowThroughContactCertificate {
    /// [`Self::family`] without copying the certificate.
    pub const fn family_ref(&self) -> &PersistentSkewCylinderFiniteWindowFamilyCertificate {
        &self.event.family
    }

    /// [`Self::event_certificate`] without copying the certificate.
    pub const fn event_certificate_ref(
        &self,
    ) -> &PersistentSkewCylinderFiniteWindowRootEventCertificate {
        &self.event
    }
}

impl PersistentSkewCylinderFiniteWindowFamilyMembershipCertificate {
    /// [`Self::family`] without copying the certificate.
    pub const fn family_ref(&self) -> &PersistentSkewCylinderFiniteWindowFamilyCertificate {
        &self.family
    }
}
