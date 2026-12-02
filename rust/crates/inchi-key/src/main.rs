//! `inchikey`: reads InChI strings (one per line, other lines ignored) from stdin
//! and prints `<InChI>\t<InChIKey>` for each; used for differential tests vs the C `inchi-1`.
use std::io::{self, BufRead};

fn main() {
    for line in io::stdin().lock().lines() {
        let line = line.expect("read stdin");
        if let Some(rest) = line.strip_prefix("InChI=") {
            let inchi = format!("InChI={rest}");
            match inchi_key::inchi_key_from_inchi(&inchi) {
                Ok(k) => println!("{inchi}\t{}", k.key),
                Err(e) => println!("{inchi}\tERROR {e:?}"),
            }
        }
    }
}
