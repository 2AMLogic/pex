//! `pex` — from-scratch mit rust 2.5d and 3d layout parasitic rc extraction engine.
//! Seed crate skeleton; implementation follows the workspace plan.

pub mod resistance;
pub mod spice;
pub mod stackup;

#[cfg(test)]
mod tests {
    #[test]
    fn skeleton_builds() {
        assert_eq!(2 + 2, 4);
    }
}
