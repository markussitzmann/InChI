//! Dumps SDF records in the same text format as `c-oracle/dump_mol.c`, for differential tests.
use inchi_mol::{to_bytes, Options, SdfReader};
use std::io::Write;

fn main() {
    let path = std::env::args().nth(1).expect("usage: dump_mol file.sdf");
    let data = std::fs::read(path).expect("read input");
    let mut rdr = SdfReader::new(&data);
    let mut n = 0;
    let mut out: Vec<u8> = Vec::new();
    loop {
        let rec = rdr.next_record(Options::default());
        n += 1;
        match rec.molecule {
            None => {
                let _ = writeln!(out, "REC {n} ERR {}", rec.err);
                if rec.err == 11 || rdr.at_eof() {
                    break;
                }
                continue;
            }
            Some(m) => {
                let _ = write!(out, "REC {n} OK err={} name=[", rec.err);
                out.extend_from_slice(&m.header.molname);
                out.extend_from_slice(b"]\n");
                let _ = write!(out, "COUNTS {} {} chiral={} ver=[", m.n_atoms, m.n_bonds, m.chiral_flag);
                out.extend_from_slice(&to_bytes(&m.version));
                out.extend_from_slice(b"]\n");
                for (i, a) in m.atoms.iter().take(m.n_atoms as usize).enumerate() {
                    let _ = write!(out, "A {} {:.5} {:.5} {:.5} ", i + 1, a.x, a.y, a.z);
                    out.extend_from_slice(&to_bytes(&a.symbol));
                    let _ = writeln!(out, " {} {} {} {} {}", a.mass_difference, a.charge, a.radical, a.stereo_parity, a.valence);
                }
                for (i, b) in m.bonds.iter().take(m.n_bonds as usize).enumerate() {
                    let _ = writeln!(out, "B {} {} {} {} {}", i + 1, b.atnum1, b.atnum2, b.bond_type, b.bond_stereo);
                }
            }
        }
        if rdr.at_eof() {
            break;
        }
    }
    std::io::stdout().write_all(&out).unwrap();
}
