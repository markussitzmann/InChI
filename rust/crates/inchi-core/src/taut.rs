//! Mobile-H (tautomeric) groups: a restricted port of `MarkTautomerGroups` for 1,3 shifts over
//! explicit single/double bonds in uncharged structures.
//!
//! Anything that would need the balanced-network search (alternating bonds, charges, longer
//! paths) is reported as [`NeedsBns`] so the caller can mark the structure unsupported.

#[derive(Debug)]
pub struct NeedsBns;

/// One tautomeric group: endpoint atoms (local indices, ascending) and its mobile H count.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TGroup {
    pub endpoints: Vec<usize>,
    pub num_h: i32,
}

/// Atom data for one component.
pub struct TAtom {
    /// atomic number
    pub z: u8,
    pub num_h: i32,
    pub charge: i8,
    pub radical: i8,
    /// (neighbour, bond order 1/2; other values mark the structure as needing the BNS)
    pub bonds: Vec<(usize, u8)>,
}

fn endpoint_valence(z: u8) -> i32 {
    match z {
        8 | 16 | 34 | 52 => 2,
        7 => 3,
        _ => 0,
    }
}

fn is_centerpoint(z: u8) -> bool {
    matches!(z, 6 | 7 | 15 | 16 | 53 | 33 | 51 | 34 | 52 | 17 | 35)
}

struct Eif {
    donor: bool,
    mobile: i32,
    neutral_bonds_valence: i32,
}

fn endpoint_info(at: &[TAtom], i: usize) -> Option<Eif> {
    let a = &at[i];
    if a.radical != 0 && a.radical != 1 {
        return None;
    }
    let ev = endpoint_valence(a.z);
    if ev == 0 {
        return None;
    }
    let valence = a.bonds.len() as i32;
    if ev <= valence {
        return None;
    }
    if a.charge != 0 {
        return None; // charged endpoints need charge-group handling
    }
    let cbv: i32 = a.bonds.iter().map(|b| b.1 as i32).sum();
    if ev < cbv {
        return None;
    }
    let mobile = a.num_h;
    if mobile + cbv != ev {
        return None;
    }
    let donor = match cbv - valence {
        0 => true,
        1 => false,
        _ => return None,
    };
    Some(Eif { donor, mobile, neutral_bonds_valence: ev - mobile })
}

/// Find the tautomeric groups of one component.
pub fn find_groups(at: &[TAtom]) -> Result<Vec<TGroup>, NeedsBns> {
    let n = at.len();
    let mut group = vec![0usize; n]; // 0 = not an endpoint, else group id (1-based, merged via `merged`)
    let mut next_group = 0usize;
    let mut taut_bond: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();
    let is_taut = |s: &std::collections::HashSet<(usize, usize)>, a: usize, b: usize| s.contains(&(a.min(b), a.max(b)));
    let mut any_candidate = false;
    for i in 0..n {
        if endpoint_info(at, i).is_some() {
            any_candidate = true;
        }
    }
    if at.iter().any(|a| a.radical != 0 && endpoint_valence(a.z) > 0) || (any_candidate && at.iter().any(|a| a.radical != 0)) {
        return Err(NeedsBns);
    }
    let has_alt = at.iter().any(|a| a.bonds.iter().any(|b| b.1 > 3));
    if has_alt && at.iter().any(|a| endpoint_valence(a.z) > 0) {
        return Err(NeedsBns); // aromatic/alternating bonds: needs the BNS
    }
    if !any_candidate {
        return Ok(Vec::new());
    }
    for a in at {
        if a.charge != 0 || a.bonds.iter().any(|b| b.1 > 3) {
            return Err(NeedsBns);
        }
    }
    for i in 0..n {
        if endpoint_info(at, i).is_none() {
            continue;
        }
        for &(z, bt) in &at[i].bonds {
            let ti = is_taut(&taut_bond, i, z);
            if !(bt == 2 || ti) || !is_centerpoint(at[z].z) {
                continue;
            }
            // empirical: S(IV) (e.g. sulfinamide) is not a centerpoint, S(VI) is
            if at[z].z == 16 && at[z].bonds.iter().map(|b| b.1 as i32).sum::<i32>() - (at[z].bonds.len() as i32) < 2 {
                continue;
            }
            // S centerpoints: only primary N-H donors are mobile in C; others are not understood yet
            if at[z].z == 16 && at[z].bonds.iter().any(|&(e, _)| at[e].z == 7 && at[e].bonds.len() > 1) {
                return Err(NeedsBns);
            }
            // N(=O)=O is normalised to the charge-separated form first
            if at[z].z == 7 && at[z].bonds.iter().map(|b| b.1 as i32).sum::<i32>() > 3 {
                return Err(NeedsBns);
            }
            let mut n_poss_mobile = 0;
            let mut n_donor = 0;
            let mut n_acceptor = 0;
            let mut eps: Vec<usize> = Vec::new();
            let mut bondpos: Vec<usize> = Vec::new();
            let mut first = true;
            let mut diff = -1i32;
            let mut ngroup = n + 1;
            for &(e, bt2) in &at[z].bonds {
                let taut = is_taut(&taut_bond, z, e);
                let non_taut = !taut;
                if non_taut && bt2 != 1 && bt2 != 2 {
                    continue;
                }
                let Some(eif) = endpoint_info(at, e) else { continue };
                let nmobile = eif.mobile;
                let (mut possibly, d, a);
                if non_taut {
                    let dm = (bt2 == 1 && (nmobile > 0 || group[e] != 0)) as i32;
                    let am = (bt2 == 2) as i32;
                    d = dm;
                    a = am;
                    possibly = dm + am;
                } else {
                    let dm = (group[e] != 0 || eif.donor) as i32;
                    let am = (group[e] != 0 || eif.neutral_bonds_valence > at[e].bonds.len() as i32) as i32;
                    d = dm;
                    a = am;
                    possibly = dm + am;
                }
                n_donor += d;
                n_acceptor += a;
                if possibly == 0 {
                    continue;
                }
                possibly = 0;
                let _ = possibly;
                if first || ngroup != group[e] {
                    diff += 1;
                    ngroup = group[e];
                    first = false;
                }
                bondpos.push(e);
                n_poss_mobile += (nmobile > 0 || group[e] != 0) as i32;
                eps.push(e);
            }
            if eps.len() > 1 && n_poss_mobile > 0 && n_donor > 0 && n_acceptor > 0 {
                if diff > 0 && eps.iter().any(|&e| group[e] == 0) {
                    // new endpoints joining an existing group: needs the BNS to confirm
                    return Err(NeedsBns);
                }
                if ngroup == 0 || diff > 0 {
                    // merge all endpoints into one group
                    next_group += 1;
                    let id = next_group;
                    let mut old: Vec<usize> = eps.iter().map(|&e| group[e]).filter(|&g| g != 0).collect();
                    old.sort_unstable();
                    old.dedup();
                    for g in group.iter_mut() {
                        if old.contains(g) {
                            *g = id;
                        }
                    }
                    for &e in &eps {
                        group[e] = id;
                    }
                }
                for &e in &bondpos {
                    taut_bond.insert((z.min(e), z.max(e)));
                }
            }
        }
    }
    // guard: any donor/acceptor pair outside one group joined by a longer alternating path
    // would need the full BNS logic
    let capv = |i: usize| -> i32 {
        let a = &at[i];
        a.bonds.iter().map(|b| b.1 as i32).sum::<i32>() - a.bonds.len() as i32
    };
    for v1 in 0..n {
        let d = group[v1] != 0 || endpoint_info(at, v1).map_or(false, |e| e.donor);
        if !d {
            continue;
        }
        for v2 in 0..n {
            if v2 == v1 || (group[v1] != 0 && group[v1] == group[v2]) {
                continue;
            }
            let a = group[v2] != 0 || endpoint_info(at, v2).map_or(false, |e| !e.donor);
            if !a {
                continue;
            }
            let mut used: Vec<(usize, usize)> = Vec::new();
            let mut seen = vec![false; n];
            seen[v1] = true;
            if alt_path(at, &capv, v1, v2, v1, true, &mut used, &mut seen) {
                return Err(NeedsBns);
            }
        }
    }
    let mut ids: Vec<usize> = group.iter().copied().filter(|&g| g != 0).collect();
    ids.sort_unstable();
    ids.dedup();
    let mut out: Vec<TGroup> = ids
        .iter()
        .map(|&id| {
            let endpoints: Vec<usize> = (0..n).filter(|&k| group[k] == id).collect();
            let num_h = endpoints.iter().map(|&k| at[k].num_h).sum();
            TGroup { endpoints, num_h }
        })
        .collect();
    out.sort_by(|a, b| a.endpoints.cmp(&b.endpoints));
    Ok(out)
}

/// Alternating path search: from `v` take an edge that is increased (`up`) or decreased,
/// alternating, ending with a decrease arriving at `target`.
#[allow(clippy::too_many_arguments)]
fn alt_path(
    at: &[TAtom],
    capv: &dyn Fn(usize) -> i32,
    start: usize,
    target: usize,
    v: usize,
    up: bool,
    used: &mut Vec<(usize, usize)>,
    seen: &mut Vec<bool>,
) -> bool {
    for &(w, order) in &at[v].bonds {
        let key = (v.min(w), v.max(w));
        if used.contains(&key) {
            continue;
        }
        let flow = order as i32 - 1;
        let cap_of = |x: usize| capv(x) + (x == start) as i32;
        let ecap = cap_of(v).min(cap_of(w)).min(2);
        if up {
            if flow >= ecap || seen[w] {
                continue;
            }
            used.push(key);
            seen[w] = true;
            let r = alt_path(at, capv, start, target, w, false, used, seen);
            seen[w] = false;
            used.pop();
            if r {
                return true;
            }
        } else {
            if flow <= 0 {
                continue;
            }
            if w == target {
                return true;
            }
            if seen[w] {
                continue;
            }
            used.push(key);
            seen[w] = true;
            let r = alt_path(at, capv, start, target, w, true, used, seen);
            seen[w] = false;
            used.pop();
            if r {
                return true;
            }
        }
    }
    false
}
