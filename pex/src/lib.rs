//! Analytic benchmarks and network checks for layout parasitic RC extraction.

pub mod benchmarks;
pub mod bias;
pub mod capacitance;
pub mod def;
pub mod gds;
pub mod layout;
pub mod oasis;
pub mod pipeline;
pub mod rc;
pub mod reduce;
pub mod resistance;
pub mod spef;
pub mod spice;
pub mod stackup;
pub mod verify;

mod fraction;
mod groups;

/// Whether `limit` can bound a mesh cell or panel edge: positive, which
/// infinity is and NaN is not.
pub(crate) fn valid_mesh_limit(limit: f64) -> bool {
    limit > 0.0
}
