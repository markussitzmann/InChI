//! Static element data, generated from the C `ElData` table (`eldata.c`).

mod elements;
pub use elements::ELEMENTS;

/// `METAL` / `METAL2` element-type flags from `incomdef.h`.
pub const METAL: u8 = 1;
pub const METAL2: u8 = 3;

/// One row of the C `ElData` table.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Element {
    pub symbol: &'static str,
    /// Average atomic mass (rounded), `nAtMass`.
    pub avg_mass: i32,
    /// Mass of the most abundant isotope, `nNormAtMass`.
    pub norm_mass: i32,
    pub exact_mass: f64,
    pub el_type: u8,
    /// Pauling electronegativity x 10.
    pub electroneg10: i32,
    pub skip_adding_h: bool,
    /// `cValence[charge + 2][0..5]`, zero-terminated list of standard valences for charge -2..=2.
    pub c_valence: [[i8; 5]; 5],
}

/// `el_number_in_internal_ref_table`: index into [`ELEMENTS`] (which includes D and T).
pub fn el_number_in_internal_ref_table(symbol: &str) -> Option<usize> {
    ELEMENTS.iter().position(|e| e.symbol == symbol)
}

/// `get_atomic_mass`: average atomic mass for an element symbol, 0 if unknown.
pub fn atomic_mass(symbol: &str) -> i32 {
    el_number_in_internal_ref_table(symbol).map_or(0, |i| ELEMENTS[i].avg_mass)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basics() {
        assert_eq!(ELEMENTS[0].symbol, "H");
        assert_eq!(ELEMENTS[1].symbol, "D");
        assert_eq!(atomic_mass("C"), 12);
        assert_eq!(atomic_mass("Cl"), 35);
        assert_eq!(atomic_mass("Xx"), 0);
        assert!(el_number_in_internal_ref_table("Zz").is_some());
    }
}
