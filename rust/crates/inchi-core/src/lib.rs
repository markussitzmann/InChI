//! InChI generation pipeline (work in progress): currently single-component, uncharged,
//! non-stereo, non-isotopic structures with the formula, `/c` and `/h` layers.

pub mod canon;
pub mod layers;
pub mod stereo;
pub mod taut;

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
    Tautomer,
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
        // charges need the normalization stage (neutralisation, /q /p layers)
        // only a saturated onium centre without any negative charge around keeps its charge
        // unchanged (`/q` layer); everything else is neutralised/moved by normalization
        if a.charge != 0 {
            let onium = a.charge == 1 && matches!(a.el_number, 7 | 15) && a.num_h == 0 && a.chem_bonds_valence == 4;
            if !onium || atoms_in.iter().any(|b| b.charge < 0) {
                return Err(Unsupported::Charge);
            }
        }
        let v = a.valence as usize;
        if !ignore_stereo && (a.z != 0.0 || a.bond_stereo[..v].iter().any(|&s| s != 0 && s != 1 && s != 6 && s != -1 && s != -6)) {
            return Err(Unsupported::Stereo);
        }
        if a.bond_type[..v].iter().any(|&b| b == 9) {
            return Err(Unsupported::OddBond);
        }
        if ELEMENTS.get(a.el_number as usize + 1).map_or(false, |e| e.el_type != 0) {
            return Err(Unsupported::Metal);
        }
    }
    // valence-abnormal atoms get proton-transfer/other normalisation that is not implemented
    for (i, a) in atoms_in.iter().enumerate() {
        let v = a.valence as usize;
        let hv: i32 = a.num_h as i32 + a.chem_bonds_valence as i32;
        let max = match a.el_number {
            9 | 17 | 35 | 53 => 1,
            8 => 2,
            7 => 5,
            6 => 4,
            _ => i32::MAX,
        };
        let n_oxo = (0..v).filter(|&k| a.bond_type[k] == 2 && atoms_in[a.neighbor[k] as usize].el_number == 8).count();
        if (a.el_number == 7 && a.charge == 0 && hv > 3 && n_oxo == 0) || hv > max || (matches!(a.el_number, 9 | 17 | 35 | 53) && v > 1) {
            let _ = i;
            return Err(Unsupported::OddBond);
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
        let tat: Vec<taut::TAtom> = members
            .iter()
            .map(|&g| {
                let a = &atoms_in[idx[g]];
                taut::TAtom {
                    z: a.el_number,
                    num_h: num_h[idx[g]],
                    charge: a.charge,
                    radical: a.radical,
                    bonds: (0..a.valence as usize)
                        .filter(|&k| keep[a.neighbor[k] as usize])
                        .map(|k| (local[&newidx[a.neighbor[k] as usize]], a.bond_type[k] as u8))
                        .collect(),
                }
            })
            .collect();
        let tgroups = taut::find_groups(&tat).map_err(|_| Unsupported::Tautomer)?;
        let mut is_ep = vec![false; m];
        for g in &tgroups {
            for &e in &g.endpoints {
                is_ep[e] = true;
            }
        }
        let numh: Vec<u16> = members
            .iter()
            .enumerate()
            .map(|(i, &g)| {
                let h = num_h[idx[g]];
                if h > 0 && !is_ep[i] { canon::BASE_H_NUMBER + h as u16 } else { canon::EMPTY_H_NUMBER }
            })
            .collect();
        let (c, tvec) = if tgroups.is_empty() {
            (canon::canonicalize(&cadj, &inv, &numh).map_err(|_| Unsupported::TooSymmetric)?, Vec::new())
        } else {
            let gi: Vec<(Vec<usize>, u16)> = tgroups.iter().map(|g| (g.endpoints.clone(), g.num_h as u16)).collect();
            let (c, gord) = canon::canonicalize_taut(&cadj, &inv, &numh, &gi).map_err(|_| Unsupported::TooSymmetric)?;
            let mut tv: Vec<u16> = vec![gord.len() as u16];
            for &g in &gord {
                let mut eps: Vec<u16> = tgroups[g].endpoints.iter().map(|&e| c.canon_rank[e]).collect();
                eps.sort_unstable();
                tv.push(2 + eps.len() as u16);
                tv.push(tgroups[g].num_h as u16);
                tv.push(0);
                tv.extend(eps);
            }
            (c, tv)
        };
        let mut counts: BTreeMap<String, u32> = BTreeMap::new();
        for &g in members {
            *counts.entry(sym(g)).or_default() += 1;
        }
        let total_h: i32 = members.iter().map(|&g| num_h[idx[g]]).sum();
        if total_h > 0 {
            *counts.entry("H".into()).or_default() += total_h as u32;
        }
        let mut stereo: Vec<(u16, i8)> = Vec::new();
        let mut undefined_centre = false;
        if !ignore_stereo {
            for (li, &g) in members.iter().enumerate() {
                let a = &atoms_in[idx[g]];
                let v = a.valence as usize;
                let wedged = (0..v).any(|k| a.bond_stereo[k] > 0);
                if !wedged {
                    // an unmarked but stereogenic centre would be reported as `?` by C
                    if matches!(a.el_number, 15 | 33 | 16 | 34) && a.charge == 0 && c.symm.len() == m && v == 3 && num_h[idx[g]] == 0 {
                        // phosphines and similar pyramidal centres are also reported as `?` by C
                        let mut sy: Vec<u16> = (0..v).map(|k| c.symm[local[&newidx[a.neighbor[k] as usize]]]).collect();
                        sy.sort_unstable();
                        if sy.windows(2).all(|w| w[0] != w[1]) {
                            undefined_centre = true;
                        }
                    }
                    if a.el_number == 6 && a.charge == 0 && c.symm.len() == m && (0..v).all(|k| a.bond_type[k] == 1 && keep[a.neighbor[k] as usize]) && (v == 4 || (v == 3 && num_h[idx[g]] == 1)) {
                        let mut sy: Vec<u16> = (0..v).map(|k| c.symm[local[&newidx[a.neighbor[k] as usize]]]).collect();
                        sy.sort_unstable();
                        if sy.windows(2).all(|w| w[0] != w[1]) {
                            undefined_centre = true;
                        }
                    }
                    continue;
                }
                // only wedges starting at this atom define its parity

                let ok = a.el_number == 6
                    && a.charge == 0
                    && a.radical == 0
                    && tgroups.is_empty()
                    && c.symm.len() == m
                    && (0..v).all(|k| a.bond_type[k] == 1 && a.bond_stereo[k] >= 0 && keep[a.neighbor[k] as usize])
                    && (v == 4 || (v == 3 && num_h[idx[g]] == 1));
                if !ok {
                    return Err(Unsupported::Stereo);
                }
                // neighbours with canonical numbers; symmetric neighbours make the centre non-stereogenic
                let mut nb: Vec<(u16, usize)> = (0..v).map(|k| {
                    let l = local[&newidx[a.neighbor[k] as usize]];
                    (c.canon_rank[l], k)
                }).collect();
                let mut syms: Vec<u16> = (0..v).map(|k| c.symm[local[&newidx[a.neighbor[k] as usize]]]).collect();
                syms.sort_unstable();
                if syms.windows(2).any(|w| w[0] == w[1]) {
                    return Err(Unsupported::Stereo);
                }
                nb.sort_unstable();
                let pos = |k: usize| {
                    let b = &atoms_in[a.neighbor[k] as usize];
                    let (dx, dy) = (b.x - a.x, b.y - a.y);
                    let len = (dx * dx + dy * dy).sqrt();
                    let dz = match a.bond_stereo[k] { 1 => len, 6 => -len, _ => 0.0 };
                    [dx, dy, dz]
                };
                let mut p: Vec<[f64; 3]> = nb.iter().map(|&(_, k)| pos(k)).collect();
                if v == 3 {
                    let sum = [p[0][0] + p[1][0] + p[2][0], p[0][1] + p[1][1] + p[2][1], p[0][2] + p[1][2] + p[2][2]];
                    p.insert(0, [-sum[0], -sum[1], -sum[2]]); // implicit H is the lowest
                }
                if v == 4 {
                    // empirical (InChI Technical Manual table 9): exactly two wedges of one kind that
                    // are neighbours in angular order give no parity
                    let mut dirs: Vec<(f64, i8)> = (0..4).map(|k| { let q = pos(k); (q[1].atan2(q[0]), a.bond_stereo[k]) }).collect();
                    dirs.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
                    let w: Vec<usize> = (0..4).filter(|&j| dirs[j].1 != 0).collect();
                    let same = w.iter().all(|&j| dirs[j].1 == dirs[w[0]].1);
                    let opposite = w.len() == 2 && (w[1] - w[0]) == 2;
                    let alternating = w.len() == 4 && (0..4).all(|j| dirs[j].1 != dirs[(j + 1) % 4].1);
                    if !(w.len() == 1 || (w.len() == 3 && same) || (opposite && same) || alternating) {
                        return Err(Unsupported::Stereo);
                    }
                }
                if v == 3 && (0..3).any(|k| a.bond_stereo[k] == 1) && (0..3).any(|k| a.bond_stereo[k] == 6) {
                    return Err(Unsupported::Stereo);
                }
                if v == 3 && std::env::var_os("NOHALF").is_none() {
                    let mut ang: Vec<f64> = (0..3).map(|k| { let q = pos(k); q[1].atan2(q[0]) }).collect();
                    ang.sort_by(|a, b| a.partial_cmp(b).unwrap());
                    let gaps = [ang[1] - ang[0], ang[2] - ang[1], ang[0] + std::f64::consts::TAU - ang[2]];
                    if gaps.iter().any(|&g| g > std::f64::consts::PI - 0.01) {
                        return Err(Unsupported::Stereo);
                    }
                }
                let sg = stereo::volume_sign([p[0], p[1], p[2], p[3]]);
                if sg == 0 {
                    return Err(Unsupported::Stereo);
                }
                stereo.push((c.canon_rank[li], if sg > 0 { 1 } else { 2 }));
            }
            stereo.sort_unstable();
            if undefined_centre && !stereo.is_empty() {
                return Err(Unsupported::Stereo);
            }
        }
        built.push(Component {
            stereo,
            formula: layers::hill_formula(&counts),
            natoms: m,
            nat: c.order.iter().take(m).map(|&a| atoms_in[idx[members[a]]].el_number).collect(),
            h: c.order.iter().take(m).map(|&a| if is_ep[a] { 0 } else { num_h[idx[members[a]]] }).collect(),
            tvec,
            h_total: total_h,
            charge: members.iter().map(|&g| atoms_in[idx[g]].charge as i32).sum(),
            ct: c.ct[..{ let mut p = 0; for r in 1..=m { p += 1; while p < c.ct.len() && (c.ct[p] as usize) < r + 1 { p += 1; } } p }].to_vec(),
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
        let hs = {
            let h = layers::h_string(&c.h);
            let t = taut_string(&c.tvec);
            if h.is_empty() || t.is_empty() { h + &t } else { format!("{h},{t}") }
        };
        let mut k = 1;
        if !hs.is_empty() {
            while i + k < built.len() && built[i + k].h == c.h && built[i + k].tvec == c.tvec {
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
    // charge layer
    if built.iter().any(|c| c.charge != 0) {
        let mut parts: Vec<String> = Vec::new();
        let mut i = 0;
        while i < built.len() {
            let c = &built[i];
            let mut k = 1;
            if c.charge != 0 {
                while i + k < built.len() && built[i + k].charge == c.charge {
                    k += 1;
                }
            }
            let t = if c.charge == 0 { String::new() } else { format!("{:+}", c.charge) };
            parts.push(if k > 1 { format!("{k}*{t}") } else { t });
            i += k;
        }
        s.push_str("/q");
        s.push_str(&parts.join(";"));
    }
    // tetrahedral stereo (single stereo component only)
    let sc: Vec<usize> = (0..built.len()).filter(|&i| !built[i].stereo.is_empty()).collect();
    if sc.len() > 1 || (sc.len() == 1 && built.len() > 1) {
        return Err(Unsupported::Stereo);
    }
    if let Some(&i) = sc.first() {
        let st = &built[i].stereo;
        let inverted = st[0].1 == 2;
        let txt: Vec<String> = st
            .iter()
            .map(|&(n, p)| {
                let p = if inverted { 3 - p } else { p };
                format!("{n}{}", if p == 1 { '-' } else { '+' })
            })
            .collect();
        let parts: Vec<String> = (0..built.len()).map(|j| if j == i { txt.join(",") } else { String::new() }).collect();
        s.push_str("/t");
        s.push_str(&parts.join(";"));
        s.push_str(if inverted { "/m1" } else { "/m0" });
        s.push_str("/s1");
    }
    Ok(s)
}

/// `MakeTautString`: `(H2,5,6)(H,7,8)` from `[ngroups, (len, H, -, endpoints..)..]`.
fn taut_string(tv: &[u16]) -> String {
    let mut out = String::new();
    let mut i = 1;
    while i < tv.len() {
        let len = tv[i] as usize;
        let (h, neg) = (tv[i + 1], tv[i + 2]);
        out.push('(');
        if h > 0 {
            out.push('H');
            if h > 1 {
                out.push_str(&h.to_string());
            }
        }
        if neg > 0 {
            out.push('-');
            if neg > 1 {
                out.push_str(&neg.to_string());
            }
        }
        for e in &tv[i + 3..i + 1 + len] {
            out.push(',');
            out.push_str(&e.to_string());
        }
        out.push(')');
        i += 1 + len;
    }
    out
}

struct Component {
    stereo: Vec<(u16, i8)>,
    formula: String,
    natoms: usize,
    nat: Vec<u8>,
    ct: Vec<u16>,
    tvec: Vec<u16>,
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
    let (la, lb) = (a.tvec.len(), b.tvec.len());
    let o = lb.cmp(&la);
    if o != Equal {
        return o;
    }
    let o = b.tvec.cmp(&a.tvec);
    if o != Equal {
        return o;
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

    #[test]
    fn mobile_h_groups() {
        // acetic acid, acetamide: 1,3 shift over a carbon centre
        assert_eq!(inchi(&mol(&["C", "C", "O", "O"], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)])).unwrap(), "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)");
        assert_eq!(inchi(&mol(&["C", "C", "O", "N"], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)])).unwrap(), "InChI=1S/C2H5NO/c1-2(3)4/h1H3,(H2,3,4)");
    }
}
