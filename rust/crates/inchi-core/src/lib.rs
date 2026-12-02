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
    TooSymmetric,
}

/// Generate `InChI=1S/...` for the supported subset.
pub fn inchi_simple(atoms_in: &[InpAtom]) -> Result<String, Unsupported> {
    inchi_with(atoms_in, false)
}

/// Like [`inchi_simple`]; with `ignore_stereo` wedge bonds are accepted and produce no stereo layers
/// (the result is then only correct for structures without real stereochemistry; used for measuring).
pub fn inchi_with(atoms_in: &[InpAtom], ignore_stereo: bool) -> Result<String, Unsupported> {
    if atoms_in.is_empty() {
        return Err(Unsupported::Empty);
    }
    for a in atoms_in {
        if a.iso_atw_diff != 0 || a.num_iso_h.iter().any(|&x| x != 0) {
            return Err(Unsupported::Isotopes);
        }
        let v = a.valence as usize;
        if !ignore_stereo && a.bond_stereo[..v].iter().any(|&s| s != 0) {
            return Err(Unsupported::Stereo);
        }
        if a.bond_type[..v].iter().any(|&b| b == 9) {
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
    // connected components
    let mut comp_of = vec![usize::MAX; n];
    let mut comps: Vec<Vec<usize>> = Vec::new();
    for s0 in 0..n {
        if comp_of[s0] != usize::MAX {
            continue;
        }
        let id = comps.len();
        let mut members = vec![s0];
        comp_of[s0] = id;
        let mut k = 0;
        while k < members.len() {
            let u = members[k];
            k += 1;
            for &v in &adj[u] {
                if comp_of[v] == usize::MAX {
                    comp_of[v] = id;
                    members.push(v);
                }
            }
        }
        members.sort_unstable();
        comps.push(members);
    }
    let sym = |k: usize| String::from_utf8_lossy(&atoms_in[idx[k]].elname).into_owned();
    let mut built: Vec<Component> = Vec::new();
    for members in &comps {
        let m = members.len();
        let local: std::collections::HashMap<usize, usize> = members.iter().enumerate().map(|(i, &g)| (g, i)).collect();
        let cadj: Vec<Vec<usize>> = members.iter().map(|&g| adj[g].iter().map(|x| local[x]).collect()).collect();
        let mut others: Vec<String> = members.iter().map(|&g| sym(g)).filter(|s| s != "C").collect();
        others.sort();
        others.dedup();
        let mut order_names: Vec<String> = Vec::new();
        if members.iter().any(|&g| sym(g) == "C") {
            order_names.push("C".into());
        }
        order_names.extend(others);
        let inv: Vec<Vec<u32>> = members
            .iter()
            .enumerate()
            .map(|(i, &g)| {
                let hill = order_names.iter().position(|x| *x == sym(g)).unwrap() as u32 + 1;
                vec![hill, cadj[i].len() as u32]
            })
            .collect();
        let numh: Vec<u16> = members
            .iter()
            .map(|&g| {
                let h = num_h[idx[g]];
                if h > 0 { canon::BASE_H_NUMBER + h as u16 } else { canon::EMPTY_H_NUMBER }
            })
            .collect();
        let c = canon::canonicalize(&cadj, &inv, &numh).map_err(|_| Unsupported::TooSymmetric)?;
        let mut counts: BTreeMap<String, u32> = BTreeMap::new();
        for &g in members {
            *counts.entry(sym(g)).or_default() += 1;
        }
        let total_h: i32 = members.iter().map(|&g| num_h[idx[g]]).sum();
        if total_h > 0 {
            *counts.entry("H".into()).or_default() += total_h as u32;
        }
        built.push(Component {
            formula: layers::hill_formula(&counts),
            natoms: m,
            nat: c.order.iter().map(|&a| atoms_in[idx[members[a]]].el_number).collect(),
            h: c.order.iter().map(|&a| num_h[idx[members[a]]]).collect(),
            h_total: total_h,
            charge: members.iter().map(|&g| atoms_in[idx[g]].charge as i32).sum(),
            ct: c.ct,
        });
    }
    built.sort_by(compare_components);

    let mut s = String::from("InChI=1S/");
    // formula
    let mut groups: Vec<(usize, &Component)> = Vec::new();
    for c in &built {
        match groups.last_mut() {
            Some((k, p)) if p.formula == c.formula => *k += 1,
            _ => groups.push((1, c)),
        }
    }
    let f: Vec<String> = groups.iter().map(|(k, c)| if *k > 1 { format!("{k}{}", c.formula) } else { c.formula.clone() }).collect();
    s.push_str(&f.join("."));
    // connections
    let mut parts: Vec<String> = Vec::new();
    let mut empty = 0;
    let mut i = 0;
    while i < built.len() {
        let c = &built[i];
        let mut k = 1;
        if c.ct.len() > 1 {
            while i + k < built.len() && built[i + k].ct == c.ct {
                k += 1;
            }
        }
        if c.ct.len() > 1 {
            let t = layers::ct_string(&c.ct, c.natoms);
            parts.push(if k > 1 { format!("{k}*{t}") } else { t });
        } else {
            parts.push(String::new());
            empty += 1;
        }
        i += k;
    }
    if empty != built.len() && !parts.is_empty() {
        s.push_str("/c");
        s.push_str(&parts.join(";"));
    }
    // hydrogens
    let mut parts: Vec<String> = Vec::new();
    let mut empty = 0;
    let mut i = 0;
    while i < built.len() {
        let c = &built[i];
        let hs = layers::h_string(&c.h);
        let mut k = 1;
        if !hs.is_empty() {
            while i + k < built.len() && built[i + k].h == c.h {
                k += 1;
            }
            parts.push(if k > 1 { format!("{k}*{hs}") } else { hs });
        } else {
            parts.push(String::new());
            empty += 1;
        }
        i += k;
    }
    if empty != parts.len() || (empty == 0 && !parts.is_empty()) {
        if parts.iter().any(|p| !p.is_empty()) {
            s.push_str("/h");
            s.push_str(&parts.join(";"));
        }
    }
    Ok(s)
}

struct Component {
    formula: String,
    natoms: usize,
    nat: Vec<u8>,
    ct: Vec<u16>,
    h: Vec<i32>,
    h_total: i32,
    charge: i32,
}

/// `GetElementAndCount` over a Hill formula without H: (element key, count); the end marker sorts last.
fn formula_items(f: &str) -> Vec<(String, i64)> {
    let b = f.as_bytes();
    let mut i = 0;
    let mut out = Vec::new();
    while i < b.len() {
        let mut el = String::new();
        el.push(b[i] as char);
        i += 1;
        while i < b.len() && b[i].is_ascii_lowercase() {
            el.push(b[i] as char);
            i += 1;
        }
        let st = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        let cnt: i64 = if st < i { f[st..i].parse().unwrap() } else { 1 };
        if el == "H" {
            continue;
        }
        if el == "C" {
            el = "A".into();
        }
        out.push((el, cnt));
    }
    out.push(("Zzz".into(), 99999));
    out
}

/// `CompINChI2` restricted to what this subset can differ in.
fn compare_components(a: &Component, b: &Component) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    let (fa, fb) = (formula_items(&a.formula), formula_items(&b.formula));
    for (x, y) in fa.iter().zip(&fb) {
        let o = x.0.cmp(&y.0).then(y.1.cmp(&x.1));
        if o != Equal {
            return o;
        }
    }
    let o = b.natoms.cmp(&a.natoms);
    if o != Equal {
        return o;
    }
    let o = b.nat.cmp(&a.nat);
    if o != Equal {
        return o;
    }
    let o = b.ct.len().cmp(&a.ct.len());
    if o != Equal {
        return o;
    }
    let o = b.ct.cmp(&a.ct);
    if o != Equal {
        return o;
    }
    let o = b.h_total.cmp(&a.h_total);
    if o != Equal {
        return o;
    }
    for (x, y) in a.h.iter().zip(&b.h) {
        if x != y {
            return if *y == 0 {
                Greater
            } else if *x == 0 {
                Less
            } else {
                y.cmp(x)
            };
        }
    }
    if a.charge != 0 && b.charge != 0 {
        return a.charge.cmp(&b.charge);
    }
    (a.charge != 0).cmp(&(b.charge != 0))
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
