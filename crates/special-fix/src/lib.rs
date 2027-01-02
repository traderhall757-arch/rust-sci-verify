//! `Beta`, `Gamma` and `LambertW` of special 0.14.2 with the fixes in `fixes/special/` applied.
#![no_std]

mod beta;
mod gamma;
#[allow(unstable_name_collisions)]
mod internal;
mod lambert_w;

/// What the copied files use of the release.
mod primitive {
    pub(crate) use special::Primitive;
}

pub use crate::beta::Beta;
pub use crate::gamma::Gamma;
pub use crate::lambert_w::LambertW;
