//! InChI generation pipeline (work in progress): currently single-component, uncharged,
//! non-stereo, non-isotopic structures with the formula, `/c` and `/h` layers.

pub mod canon;
pub mod layers;

use inchi_data::ELEMENTS;
use inchi_mol::InpAtom;
use std::collections::BTreeMap;

#[derive(Debug, PartialEq, Eq)]
pub enum Unsupported {
    Empty,
    Charge,
    Radical,
    Isotopes,
    Stereo,
    Metal,
    OddBond,
    ExplicitH,
    MultiComponent,
    TooSymmetric,
}

/// Generate `InChI=1S/...` for the supported subset.
pub fn inchi_simple(atoms_in: &[InpAtom]) -> Result<String, Unsupported> {
    if atoms_in.is_empty() {
        return Err(Unsupported::Empty);
    }
    for a in atoms_in {
        if a.charge != 0 {
            return Err(Unsupported::Charge);
        }
        if a.radical != 0 {
            return Err(Unsupported::Radical);
        }
        if a.iso_atw_diff != 0 || a.num_iso_h.iter().any(|&x| x != 0) {
            return Err(Unsupported::Isotopes);
        }
        let v = a.valence as usize;
        if a.bond_stereo[..v].iter().any(|&s| s != 0) {
            return Err(Unsupported::Stereo);
        }
        if a.bond_type[..v].iter().any(|&b| b == 4 || b == 9) {
            return Err(Unsupported::OddBond);
        }
        if ELEMENTS.get(a.el_number as usize + 1).map_or(false, |e| e.el_type != 0) {
            return Err(Unsupported::Metal);
        }
    }
    // remove terminal explicit hydrogens
    let n0 = atoms_in.len();
    let is_h = |i: usize| atoms_in[i].el_number == 1;
    let mut keep = vec![true; n0];
    let mut num_h: Vec<i32> = atoms_in.iter().map(|a| a.num_h as i32).collect();
    for i in 0..n0 {
        if is_h(i) {
            if atoms_in[i].valence != 1 || is_h(atoms_in[i].neighbor[0] as usize) {
                return Err(Unsupported::ExplicitH);
            }
            keep[i] = false;
            num_h[atoms_in[i].neighbor[0] as usize] += 1;
        }
    }
    let mut newidx = vec![usize::MAX; n0];
    let mut idx = Vec::new();
    for i in 0..n0 {
        if keep[i] {
            newidx[i] = idx.len();
            idx.push(i);
        }
    }
    let n = idx.len();
    if n == 0 {
        return Err(Unsupported::Empty);
    }
    let adj: Vec<Vec<usize>> = idx
        .iter()
        .map(|&i| {
            let a = &atoms_in[i];
            (0..a.valence as usize).map(|k| a.neighbor[k] as usize).filter(|&x| keep[x]).map(|x| newidx[x]).collect()
        })
        .collect();
    // connectivity
    let mut seen = vec![false; n];
    let mut stack = vec![0];
    seen[0] = true;
    while let Some(u) = stack.pop() {
        for &v in &adj[u] {
            if !seen[v] {
                seen[v] = true;
                stack.push(v);
            }
        }
    }
    if seen.iter().any(|&s| !s) {
        return Err(Unsupported::MultiComponent);
    }
    // Hill order index of the element (C first, then alphabetical; H would come last)
    let sym = |k: usize| String::from_utf8_lossy(&atoms_in[idx[k]].elname).into_owned();
    let mut others: Vec<String> = (0..n).map(sym).filter(|s| s != "C").collect();
    others.sort();
    others.dedup();
    let has_c = (0..n).any(|k| sym(k) == "C");
    let mut order_names: Vec<String> = Vec::new();
    if has_c {
        order_names.push("C".into());
    }
    order_names.extend(others);
    let inv: Vec<Vec<u32>> = (0..n)
        .map(|k| {
            let s = sym(k);
            let hill = order_names.iter().position(|x| *x == s).unwrap() as u32 + 1;
            vec![hill, adj[k].len() as u32]
        })
        .collect();
    let numh: Vec<u16> = (0..n)
        .map(|k| {
            let h = num_h[idx[k]];
            if h > 0 { canon::BASE_H_NUMBER + h as u16 } else { canon::EMPTY_H_NUMBER }
        })
        .collect();
    let c = canon::canonicalize(&adj, &inv, &numh).map_err(|_| Unsupported::TooSymmetric)?;

    let mut counts: BTreeMap<String, u32> = BTreeMap::new();
    for k in 0..n {
        *counts.entry(sym(k)).or_default() += 1;
    }
    let total_h: i32 = (0..n).map(|k| num_h[idx[k]]).sum();
    if total_h > 0 {
        *counts.entry("H".into()).or_default() += total_h as u32;
    }
    let mut s = format!("InChI=1S/{}", layers::hill_formula(&counts));
    let ct = layers::ct_string(&c.ct, n);
    if !ct.is_empty() {
        s.push_str("/c");
        s.push_str(&ct);
    }
    let h: Vec<i32> = c.order.iter().map(|&a| num_h[idx[a]]).collect();
    let hs = layers::h_string(&h);
    if !hs.is_empty() {
        s.push_str("/h");
        s.push_str(&hs);
    }
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use inchi_mol::{read_inp_atoms, AtomOptions, Options, SdfReader};

    fn inchi(sdf: &str) -> Result<String, Unsupported> {
        let mut r = SdfReader::new(sdf.as_bytes());
        let rec = r.next_record(Options::default());
        let a = read_inp_atoms(&rec.molecule.unwrap(), rec.err, AtomOptions::default());
        inchi_simple(&a.atoms[..a.num_atoms as usize])
    }

    fn mol(atoms: &[&str], bonds: &[(usize, usize, u8)]) -> String {
        let mut s = format!("t\n\n\n{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n", atoms.len(), bonds.len());
        for (i, a) in atoms.iter().enumerate() {
            s += &format!("{:10.4}{:10.4}{:10.4} {:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n", i as f64, (i % 2) as f64, 0.0, a);
        }
        for (a, b, t) in bonds {
            s += &format!("{:3}{:3}{:3}  0\n", a, b, t);
        }
        s + "M  END\n$$$$\n"
    }

    #[test]
    fn ethanol_and_benzene() {
        assert_eq!(inchi(&mol(&["C", "C", "O"], &[(1, 2, 1), (2, 3, 1)])).unwrap(), "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3");
        let ring: Vec<(usize, usize, u8)> = (1..=6).map(|i| (i, i % 6 + 1, if i % 2 == 1 { 2 } else { 1 })).collect();
        assert_eq!(inchi(&mol(&["C"; 6], &ring)).unwrap(), "InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H");
    }

    #[test]
    fn single_atom_and_unsupported() {
        assert_eq!(inchi(&mol(&["Ar"], &[])).unwrap(), "InChI=1S/Ar");
        assert_eq!(inchi(&mol(&["C", "C"], &[(1, 2, 9)])), Err(Unsupported::OddBond));
    }
}
